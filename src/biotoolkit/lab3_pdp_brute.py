from ._validate import validate_dna
from collections import Counter
from itertools import combinations


def delta_multiset(X: list) -> Counter:
    return Counter(abs(a - b) for a, b in combinations(X, 2))


def n_from_len(m: int):
    if m < 0:
        raise ValueError("m must be a non-negative integer")
    n = round((1 + (1 + 8 * m) ** 0.5) / 2)
    return n if n * (n - 1) // 2 == m else None


def brute_force_pdp(l: list) -> list:
    if not l:
        return []
    l, w = sorted(l), max(l)
    target = Counter(l)
    n = n_from_len(len(l))
    if n is None:
        return []
    cand = sorted(v for v in set(l) if v < w)
    return [
        sorted((0, w) + inner)
        for inner in combinations(cand, n - 2)
        if delta_multiset(sorted((0, w) + inner)) == target
    ]


def mirror(X: list) -> list:
    if not X:
        raise ValueError("X must be a non-empty list")
    w = max(X)
    return sorted(w - x for x in X)
