from collections import Counter
from itertools import product
from math import log2

from ._validate import validate_dna


def profile(sub: list) -> dict:
    if not sub:
        raise ValueError("sub must be a non-empty list")
    l = len(sub[0])
    return {b: [sum(s[i] == b for s in sub) for i in range(l)] for b in "ACGT"}


def consensus(sub: list) -> str:
    if not sub:
        raise ValueError("sub must be a non-empty list")
    l = len(sub[0])
    return "".join(Counter(s[i] for s in sub).most_common(1)[0][0] for i in range(l))


def score(sub: list) -> int:
    if not sub:
        raise ValueError("sub must be a non-empty list")
    p = profile(sub)
    return sum(max(p[b][i] for b in "ACGT") for i in range(len(sub[0])))


def info_content(counts: list) -> float:
    if not counts:
        raise ValueError("counts must be a non-empty list")
    t = sum(counts)
    if t == 0:
        raise ValueError("Total count must be greater than zero")
    return 2 + sum((c / t) * log2(c / t) for c in counts if c > 0)


def consensus_score(dna: list, s: list, l: int) -> int:
    dna = [validate_dna(x) for x in dna]
    if not dna:
        raise ValueError("dna must be a non-empty list")
    return score([seq[p - 1:p - 1 + l] for seq, p in zip(dna, s)])


def windows(s: str, l: int) -> list:
    s = validate_dna(s)
    return [s[i:i + l] for i in range(len(s) - l + 1)]


def greedy_motif_search(dna: list, l: int) -> list:
    dna = [validate_dna(x) for x in dna]
    if len(dna) < 2:
        raise ValueError("dna must contain at least two sequences")
    if l <= 0:
        raise ValueError("l must be a positive integer")
    bp = max(((a, b) for a in windows(dna[0], l) for b in windows(dna[1], l)),
             key=lambda ab: score(list(ab)))
    ch = list(bp)
    for s in dna[2:]:
        ch.append(max(windows(s, l), key=lambda w: score(ch + [w])))
    return ch


class MaxBudgetExceeded(Exception):
    pass


def brute_force_motif(dna: list, l: int, budget: int = None) -> tuple:
    if not dna:
        raise ValueError("dna must be a non-empty list")
    if l <= 0:
        raise ValueError("l must be a positive integer")
    best, bs = None, -1
    evaluated = 0
    for sv in product(*[range(1, len(s) - l + 2) for s in dna]):
        evaluated += 1
        if budget is not None and evaluated > budget:
            raise MaxBudgetExceeded(evaluated - 1)
        sc = consensus_score(dna, sv, l)
        if sc > bs:
            best, bs = sv, sc
    return best, bs
