"""Bioinformatics Algorithms - Lab 4: partial digest (branch and bound) and SPDP."""

from collections import Counter
from itertools import product


def distances(y: int, X: list) -> Counter:
    return Counter(abs(y - x) for x in X)


def partial_digest(L: list) -> tuple:
    L = Counter(L)
    w = max(L)
    L[w] -= 1
    if L[w] == 0:
        del L[w]
    sols, stats = [], {"calls": 0, "tested": 0}
    place(L, [0, w], w, sols, stats)
    return sols, stats


def place(L: Counter, X: list, w: int, sols: list, stats: dict) -> None:
    stats["calls"] += 1
    if not L:
        sols.append(sorted(X))
        return
    y = max(L)
    for c in sorted({y, w - y}, reverse=True):
        stats["tested"] += 1
        d = distances(c, X)
        if all(L[k] >= v for k, v in d.items()):
            place(L - d, X + [c], w, sols, stats)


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


if __name__ == "__main__":
    L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
    print(partial_digest(L))
    # first row of the matrix for the 5-point map {0, 2, 4, 9, 14}
    gamma = [2, 12, 4, 10, 5, 9]
    # consecutive fragment lengths of the target map
    lam = [2, 2, 5, 5]
    print(spdp(gamma, lam))
