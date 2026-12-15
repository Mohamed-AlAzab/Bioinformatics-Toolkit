from collections import Counter
from itertools import product

def distances(y: int, X: list) -> Counter:
    return Counter(abs(y - x) for x in X)

def partial_digest(l: list) -> tuple:
    if not l:
        return [], {"calls": 0, "tested": 0}
    l = Counter(l)
    w = max(l)

    if w <= 0:
        raise ValueError("Maximum distance must be positive")

    l[w] -= 1
    if l[w] == 0:
        del l[w]
    sols, stats = [], {"calls": 0, "tested": 0}
    place(l, [0, w], w, sols, stats)
    return sols, stats

def place(l: Counter, X: list, w: int, sols: list, stats: dict) -> None:
    stats["calls"] += 1
    if not l:
        sols.append(sorted(X))
        return
    y = max(l)
    for c in sorted({y, w - y}, reverse=True):
        stats["tested"] += 1
        d = distances(c, X)
        if all(l[k] >= v for k, v in d.items()):
            place(l - d, X + [c], w, sols, stats)

def spdp(gamma: list, lam: list) -> tuple:
    g = sorted(gamma)
    N = len(g) // 2
    w = g[0] + g[-1]
    pairs = [(g[i], g[-1 - i]) for i in range(N)]
    out = []
    for ch in product(*pairs):
        pts = sorted((0, w, *ch))
        if Counter(b - a for a, b in zip(pts, pts[1:])) == Counter(lam):
            out.append(pts)
    return w, pairs, out