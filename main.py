import json
import os
import math
from bisect import bisect_left


def median(values):
    s = sorted(values)
    k = len(s)//2
    return s[k] if len(s)%2 else (s[k-1]+s[k])/2


class Prefix:
    """Frequency tree over the sorted distinct log-values."""
    def __init__(self, keys):
        self.keys = keys.copy()
        self.size = 1 << (len(self.keys)-1).bit_length()
        self.count = [0] * (2*self.size)
        self.keys.extend([self.keys[-1]] * (self.size-len(self.keys)))

    def add(self, rank):
        p = self.size + rank
        while p:
            self.count[p] += 1
            p >>= 1

    def select(self, k, p=1):
        while p < self.size:
            p *= 2
            if k >= self.count[p]:
                k -= self.count[p]
                p += 1
        return self.keys[p-self.size]

    def deviation(self, base, k):
        # Merge two virtual streams: base-v (descending v), v-base
        # (ascending v). Their upper half is exactly the sorted |v-base|.
        k += self.count[1]
        a = b = 1
        lo_a = lo_b = 0
        wa = wb = self.size
        c = self.count
        while wa > 1 and wb > 1:
            ha, hb = wa//2, wb//2
            ma, mb = lo_a+ha, lo_b+hb
            ca, cb = c[2*a+1], c[2*b]
            a_first = base-self.keys[ma] <= self.keys[mb-1]-base
            # Compare the maxima of the lower children. Either discard
            # the earlier lower child or discard the later upper child.
            if k >= ca+cb:
                if a_first:
                    a, wa, k = 2*a, ha, k-ca
                else:
                    b, lo_b, wb, k = 2*b+1, mb, hb, k-cb
            elif a_first:
                b, wb = 2*b, hb
            else:
                a, lo_a, wa = 2*a+1, ma, ha
        # Insert the remaining leaf's repeated value into the other stream.
        if wa == 1:
            pivot = base-self.keys[lo_a]
            if k < c[b]:
                pivot = min(pivot, self.select(k,b)-base)
            if k >= c[a]:
                pivot = max(pivot, self.select(k-c[a],b)-base)
        else:
            pivot = self.keys[lo_b]-base
            if k < c[a]:
                pivot = min(pivot, base-self.select(c[a]-1-k,a))
            if k >= c[b]:
                pivot = max(pivot, base-self.select(c[a]-1-k+c[b],a))
        return pivot


class RangeRanks:
    """Wavelet matrix: each level stably partitions ranks by one bit."""
    def __init__(self, ranks):
        self.levels = []
        for bit in reversed(range(max(ranks).bit_length())):
            mask = 1 << bit
            left, right, prefix = [], [], [0]
            for r in ranks:
                (right if r & mask else left).append(r)
                prefix.append(len(left))
            self.levels.append((mask, prefix, len(left)))
            ranks = left + right

    def select(self, l, r, k):
        rank = 0
        for mask, prefix, split in self.levels:
            a, b = prefix[l], prefix[r]
            if k < b-a:
                l, r = a, b
            else:
                k -= b-a
                rank |= mask
                l, r = split+l-a, split+r-b
        return rank


def prefix_medians(y):
    # Delete observations in reverse time from a sorted linked list. A
    # deletion moves the middle pointer by at most one surviving element.
    n = len(y)
    order = sorted(range(n), key=y.__getitem__)
    rank = [0]*n
    for p, idx in enumerate(order):
        rank[idx] = p
    prev = list(range(-1,n-1))
    after = list(range(1,n+1))
    mid = n//2
    bases = [0.]*(n+1)
    for i in range(n,5,-1):
        v = y[order[mid]]
        bases[i] = v if i%2 else (y[order[prev[mid]]]+v)/2
        p = rank[i-1]
        if i%2 and p <= mid:
            mid = after[mid]
        elif not i%2 and p >= mid:
            mid = prev[mid]
        a,b = prev[p],after[p]
        if a >= 0:
            after[a] = b
        if b < n:
            prev[b] = a
    return bases, rank, [y[idx] for idx in order]


def classify(times, values):
    insufficient = ('insufficient_data', None)
    quiet = ('no_change', None)
    # Look for a gap separating the floor from the operating distribution.
    ordered = sorted(values)
    cutoff, best = 0, 1.45
    for i in range(1, len(ordered)-1):
        if ordered[i-1] >= .5:
            break
        gap = ordered[i] / ordered[i-1]
        if gap > best and ordered[i//2]*3 < ordered[(len(ordered)+i)//2]:
            cutoff, best = ordered[i-1], gap
    active = [(x, math.log(v)) for x, v in zip(times, values) if v > cutoff]
    if len(active) < 15 or active[-1][0]-active[0][0] < 14:
        return insufficient
    # A glitch differs markedly from *both* its neighbours, which agree.
    active_times = [x for x, _ in active]
    t, y = [], []
    for i, (x, v) in enumerate(active):
        if 0 < i < len(active)-1:
            a, b = active[i-1][1], active[i+1][1]
            if abs(v-a) > .65 and (v-a)*(v-b)>0 and min(abs(v-a), abs(v-b)) > max(.65, 4*abs(a-b)):
                continue
        t.append(x)
        y.append(v)
    n = len(y)
    end = median(y[-min(9,max(3,n//8)):])
    bases, ranks, keys = prefix_medians(y)
    tree = ranges = None
    indexed = mad_queries = tail_queries = 0
    # A minimum tree on forward medians locates the first return in O(log n).
    size = 1 << (n-1).bit_length()
    mins = [math.inf]*(2*size)
    forward = [(b if a <= b <= c or c <= b <= a else
                a if b <= a <= c or c <= a <= b else c)
               for a,b,c in zip(y,y[1:],y[2:])] + [median(y[-2:]),y[-1]]
    mins[size:size+n] = forward
    for p in reversed(range(1,size)):
        mins[p] = min(mins[2*p], mins[2*p+1])
    for i in range(6, n-1):
        if t[i-1]-t[0] < 10:
            continue
        # Screen for an upward crossing before estimating the baseline.
        base = bases[i]
        if y[i] <= y[i-1] or min(y[i],forward[i]) < base+.105:
            continue
        # Both change labels require three consecutive passing windows.
        # Only the short-tail insufficient-data rule can bypass this test.
        if n-i > 5 and min(forward[i+1],forward[i+2]) < base+.105:
            continue
        if y[i] < median(y[max(0,i-8):i])+.015:
            continue
        # Amortize index construction only across repeated expensive queries.
        mad_queries += 1
        if mad_queries <= 2:
            mad = median(abs(v-base) for v in y[:i])
        else:
            if tree is None:
                tree = Prefix(keys)
            for pos in range(indexed,i):
                tree.add(ranks[pos])
            indexed = i
            mad = tree.deviation(base,i//2)
            if not i%2:
                mad = (tree.deviation(base,i//2-1)+mad)/2
        noise = max(.018, 1.48*mad)
        high = base + max(.105, 1.85*noise)
        if y[i] < high or forward[i] < high:
            continue
        # Find the first persistent return below the departure threshold.
        p = size+i
        while p > 1 and (p%2 or mins[p+1] >= high):
            p //= 2
        j = n
        if p > 1:
            p += 1
            while p < size:
                p = 2*p + (mins[2*p] >= high)
            j = p-size
        onset = (t[i-1]+t[i])/2
        if n-i <= 5 and j == n:
            tail_mid = (active_times[bisect_left(active_times,t[i])-1]+t[i])/2
            if (active[-1][0]-tail_mid < 7 and t[i]-t[i-1] < 5
                    and min(y[i:]) > max(high, sorted(y[:i])[int(.94*(i-1))]+.04)):
                return insufficient
        if n-i < 7 or t[-1]-t[i] < 14:
            continue
        if (j-i >= 3 and t[j-1]-t[i] >= 2 and n-j >= 3
                and t[i]-t[i-1] < 5):
            if j-i <= 16 or tree is None:
                peak = median(y[i:j])
            else:
                if ranges is None:
                    ranges = RangeRanks(ranks)
                k = (j-i)//2
                peak = tree.keys[ranges.select(i,j,k)]
                if not (j-i)%2:
                    peak = (tree.keys[ranges.select(i,j,k-1)]+peak)/2
            if peak-base > max(.19,2.6*noise) and end-base < .52*(peak-base):
                return 'spike_recovery', onset
        if end < base+max(.115,2.3*noise) or j < i+3:
            continue
        tail_queries += 1
        if tail_queries <= 2:
            if sum(v >= high for v in y[i:]) < .8*(n-i):
                continue
        else:
            if ranges is None:
                ranges = RangeRanks(ranks)
            # At least ceil(.8*length) values pass iff this order statistic passes.
            k = n-i-math.ceil(.8*(n-i))
            if tree.keys[ranges.select(i,n,k)] < high:
                continue
        # Compare interior and late levels by elapsed time, not sample count.
        span = t[-1]-t[i]
        mid = [v for x,v in zip(t[i:],y[i:]) if .3 <= (x-t[i])/span <= .68]
        if not mid:
            mid = y[i+(n-i)//3:i+2*(n-i)//3]
        if end-median(mid) > max(.085, .19*(end-base), noise):
            # Confirmation lags onset on a gradual rise. Trace back over
            # the contiguous shoulder above the normal operating range.
            k = i
            while k > 6 and t[k-2]-t[0] >= 10 and y[k-1] > base+noise:
                k -= 1
            onset = (t[k]+t[k-1])/2
            return 'sustained_rise', onset
        # Localize the plateau edge inside a noisy or finite transition.
        edge = i
        while edge+1 < n and y[edge] < base+.55*(end-base) and t[edge]-t[i] < 6:
            edge += 1
        if edge > i and y[edge]-y[edge-1] > .45*(end-base):
            onset = (t[edge]+t[edge-1])/2
        return 'step_stable', onset
    return quiet


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    (source,) = (name for name in os.listdir(input_dir) if name.endswith('.in'))
    with open(os.path.join(input_dir,source), encoding='utf-8') as stream:
        data = json.load(stream)
    if len(data["timestamps"]) != len(data["values"]):
        raise ValueError("timestamps and values must have equal lengths")

    label, onset = classify(data['timestamps'], data['values'])
    result = {"label": label, "onset_time": onset}
    os.makedirs(output_dir, exist_ok=True)
    with open(os.path.join(output_dir,os.path.splitext(source)[0]+'.out'), 'w', encoding='utf-8') as stream:
        stream.write(json.dumps(result) + '\n')


if __name__ == "__main__":
    main()
