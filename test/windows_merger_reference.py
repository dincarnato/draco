"""Python reference of the hierarchical windows merger (WindowsMerger).

It wrote windows_merger_serialized_data.txt, the merge that
test_windows_merger replays: it reads the windows of such a file, replays
their merge (distances, best pairs, merged windows, final window) and writes
a file in the same format.

--mode mean: the distance as in src/windows_merger.cpp (the dispersion is a
mean over its terms: one per original window with coverage at a shared
base, and cluster; a base without weights in a window has no coverage
there; penalty 0.5 per window length of the bases not shared).
--mode sum: the distance of versions up to 1.4.0 and the GitHub master (the
dispersion summed; penalty 0.25 for every base not shared); on the windows
of the file, which have no filtered bases, this reproduces every
distance (within 1e-13), best pair and merged window of the former
recording.

It follows the C++ step by step (rounding to 1/255, 90th percentile of the
coverage, penalty, fallback, collapsing of the cache): it checks the code,
not the algorithm.

usage: python3 -I windows_merger_reference.py IN.txt OUT.txt --mode mean|sum
"""
import itertools
import json
import math
import sys

NORM = 255.0  # TinyFraction<uint8_t>
PENALTY_PER_WINDOW = 0.5  # mode mean: penalty per window length not shared


def cpp_round(x):
    return math.floor(x + 0.5)


def tf_cpp(x):
    return cpp_round(x * NORM) / NORM


class Win:
    def __init__(self, begin, weights, coverages):
        # weights[base][cluster]
        self.begin = begin
        self.w = weights
        self.cov = coverages

    @property
    def end(self):
        return self.begin + len(self.cov)

    def copy(self):
        return Win(self.begin, [row[:] for row in self.w], self.cov[:])


def high_coverage(win):
    covered = [c for c in win.cov if c != 0]
    n = len(covered)
    if n == 0:
        return 0
    idx = int(n * 0.9)
    if idx == n:
        idx -= 1
    return sorted(covered)[idx]


class Merger:
    def __init__(self, k, windows, mode):
        self.k = k
        self.mode = mode
        self.windows = windows  # originals, sorted
        self.cache = [w.copy() for w in windows]
        self.empty = [False] * len(windows)
        self.idx = [[i] for i in range(len(windows))]
        self.capacity = max(len(w.cov) for w in windows)
        self.window_length = self.capacity
        self.high = [high_coverage(w) for w in self.cache]
        n = len(windows)
        self.dist = {}
        for a in range(n):
            for b in range(a + 1, n):
                self.dist[(a, b)] = math.inf
        for a in range(n):
            for b in range(a + 1, n):
                if self.cache[b].begin >= self.cache[a].end:
                    break
                self.dist[(a, b)] = self.distance(a, b)[0]

    def distance(self, ia, ib):
        A, B = self.cache[ia], self.cache[ib]
        first = max(A.begin, B.begin)
        last = min(A.end, B.end)
        ha = self.high[ia] if self.high[ia] > 0 else 1
        hb = self.high[ib] if self.high[ib] > 0 else 1
        best = math.inf
        best_perm = tuple(range(self.k))
        for perm in itertools.permutations(range(self.k)):
            cur = math.inf
            n_terms = 0
            for base in range(first, last):
                ca = A.cov[base - A.begin]
                cb = B.cov[base - B.begin]
                cum = ca + cb
                if ca == 0 or cb == 0:
                    continue
                na, nb = ca / cum, cb / cum
                for i in range(self.k):
                    j = perm[i]
                    mean = A.w[base - A.begin][i] * na + B.w[base - B.begin][j] * nb
                    inter = False
                    frag = 0.0
                    for idxs, c, cn in ((self.idx[ia], i, ca / ha), (self.idx[ib], j, cb / hb)):
                        for wi in idxs:
                            W = self.windows[wi]
                            if W.begin <= base < W.end and W.cov[base - W.begin] != 0:
                                inter = True
                                frag += abs(W.w[base - W.begin][c] - mean) * cn
                                n_terms += 1
                    if inter:
                        if cur == math.inf:
                            cur = 0.0
                        cur += frag
            if self.mode == 'mean' and n_terms > 0:
                cur /= n_terms
            if cur < best:
                best = cur
                best_perm = perm
        not_shared = (first - min(A.begin, B.begin)) + (max(A.end, B.end) - last)
        if self.mode == 'sum':
            penalty = not_shared * 0.5 / 2  # 0.25 for every base
        else:
            # per window length
            penalty = not_shared / self.window_length * PENALTY_PER_WINDOW
        return best + penalty, best_perm

    def live(self):
        return [i for i in range(len(self.cache)) if not self.empty[i]]

    def best_pair(self):
        n = len(self.cache)
        best = [None, None]
        bd = math.inf
        usable = 0
        for a in range(n):
            if self.empty[a]:
                continue
            usable += 1
            for b in range(a + 1, n):
                if self.empty[b]:
                    continue
                d = self.dist[(a, b)]
                if d < bd:
                    best = [a, b]
                    bd = d
            if bd == math.inf:
                best[0] = a
        if usable > 1 and bd == math.inf:
            sb = (None, None, math.inf)
            for a in range(n - 1):
                if self.empty[a]:
                    continue
                for b in range(a + 1, n):
                    if self.empty[b]:
                        continue
                    A, B = self.cache[a], self.cache[b]
                    if A.end < B.end:
                        ns = B.end - A.begin
                        if ns < sb[2]:
                            sb = (a, b, ns)
                        break
                    else:
                        ns = len(A.cov)
                        if ns < sb[2]:
                            sb = (a, b, ns)
            best = [sb[0], sb[1]]
        return best

    def collapse(self, new_capacity, a, b):
        keep = self.live()
        remap = {old: new for new, old in enumerate(keep)}
        dist = {}
        for x in range(len(keep)):
            for y in range(x + 1, len(keep)):
                dist[(x, y)] = self.dist[(keep[x], keep[y])]
        self.cache = [self.cache[i] for i in keep]
        self.idx = [self.idx[i] for i in keep]
        self.high = [self.high[i] for i in keep]
        self.empty = [False] * len(keep)
        self.dist = dist
        self.capacity = new_capacity
        return remap[a], remap[b]

    def merge_pair(self, a, b):
        A, B = self.cache[a], self.cache[b]
        new_size = max(B.end - A.begin, len(A.cov))
        if new_size > self.capacity:
            a, b = self.collapse(new_size * 2, a, b)
            A, B = self.cache[a], self.cache[b]
        old_end = A.end
        _, perm = self.distance(a, b)
        # resize A
        extra = new_size - len(A.cov)
        A.w.extend([[0.0] * self.k for _ in range(extra)])
        A.cov.extend([0] * extra)
        fi = B.begin - A.begin
        inter = min(old_end, B.end) - B.begin
        si = 0
        while si < inter:
            ca, cb = A.cov[fi], B.cov[si]
            s = ca + cb
            fa = ca / s if s else 0.0
            fb = cb / s if s else 0.0
            A.w[fi] = [tf_cpp(A.w[fi][i] * fa + B.w[si][perm[i]] * fb) for i in range(self.k)]
            A.cov[fi] += cb
            si += 1
            fi += 1
        while si < len(B.cov):
            A.w[fi] = [B.w[si][perm[i]] for i in range(self.k)]
            A.cov[fi] = B.cov[si]
            si += 1
            fi += 1
        self.empty[b] = True
        for wi in self.idx[b]:
            W = self.windows[wi]
            W.w = [[row[perm[i]] for i in range(self.k)] for row in W.w]
        self.idx[a] = self.idx[a] + self.idx[b]
        self.idx[b] = []
        self.high[a] = high_coverage(A)
        n = len(self.cache)
        for o in range(n):
            if o == a:
                continue
            key = (o, a) if o < a else (a, o)
            self.dist[key] = math.inf if self.empty[o] else self.distance(*key)[0]
        return a, b


def win_json(W, k):
    return json.dumps({
        'clusters': [[W.w[base][c] for base in range(len(W.cov))] for c in range(k)],
        'coverages': W.cov, 'begin': W.begin, 'end': W.end})


def main():
    src, dst = sys.argv[1], sys.argv[2]
    mode = sys.argv[sys.argv.index('--mode') + 1]
    lines = open(src).read().split('\n')
    k = int(lines[0].split()[0])
    n = int(lines[1].split()[0])
    header = lines[:3]
    raw = lines[3:3 + n]
    wins = []
    for l in raw:
        d = json.loads(l)
        weights = [[tf_cpp(d['weighted_clusters'][c][base]) for c in range(k)]
                   for base in range(len(d['coverages']))]
        # a base without weights (filtered out of the window) has no coverage
        cov = [0 if all(d['weighted_clusters'][c][base] == 0 for c in range(k))
               else coverage for base, coverage in enumerate(d['coverages'])]
        wins.append(Win(d['start_base_index'], weights, cov))
    order = sorted(range(n), key=lambda i: wins[i].begin)
    wins = [wins[i] for i in order]
    # the 'after sorting' block is copied from the input
    i_after = lines.index('after sorting:')
    out = header + raw + ['after sorting:', lines[i_after + 1]]
    m = Merger(k, wins, mode)
    dists = []
    for a in range(n):
        for b in range(a + 1, n):
            d = m.dist[(a, b)]
            dists.append(None if d == math.inf else d)
    out += ['initial distances:', json.dumps(dists)]
    while True:
        a, b = m.best_pair()
        if b is None:
            break
        out.append('best pair: %d %d' % (a, b))
        a, b = m.merge_pair(a, b)
        out += ['merged window:', win_json(m.cache[a], k)]
    last = m.live()
    assert len(last) == 1
    out += ['final window:', win_json(m.cache[last[0]], k)]
    open(dst, 'w').write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main()
