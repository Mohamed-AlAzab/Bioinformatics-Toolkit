from itertools import product

from ._validate import validate_dna

ALPHABET = "ACGT"

def hamming(a: str, b: str) -> int:
    if len(a) != len(b):
        raise ValueError("Sequences must have the same length")
    a, b = validate_dna(a), validate_dna(b)
    return sum(x != y for x, y in zip(a, b))

def total_distance(w: str, dna: list) -> int:
    w = validate_dna(w)
    if not dna:
        raise ValueError("dna must be a non-empty list")

    dna = [validate_dna(s) for s in dna]

    l = len(w)
    return sum(min(hamming(w, s[i:i + l]) for i in range(len(s) - l + 1)) for s in dna)

def brute_force_median(dna: list, l: int) -> tuple:
    if not dna:
        raise ValueError("dna must be a non-empty list")
    if l <= 0:
        raise ValueError("l must be a positive integer")

    dna = [validate_dna(s) for s in dna]

    best = min(("".join(w) for w in product(ALPHABET, repeat=l)),
               key=lambda w: total_distance(w, dna))
    return best, total_distance(best, dna)

def nearest_windows(v: str, dna: list) -> list:
    v = validate_dna(v)

    if not dna:
        raise ValueError("dna must be a non-empty list")

    dna = [validate_dna(s) for s in dna]

    l, out = len(v), []
    for s in dna:
        d = [hamming(v, s[i:i + l]) for i in range(len(s) - l + 1)]
        out.append(d.index(min(d)) + 1)
    return out

def median_string_bb(dna: list, l: int) -> tuple:
    if not dna:
        raise ValueError("dna must be a non-empty list")

    if l <= 0:
        raise ValueError("l must be a positive integer")

    dna = [validate_dna(s) for s in dna]

    best = [None, float("inf")]
    visited = [0]
    leaves = [0]

    def visit(p: str) -> None:
        visited[0] += 1
        if p and total_distance(p, dna) >= best[1]:
            return  # bypass
        if len(p) == l:
            leaves[0] += 1
            best[0], best[1] = p, total_distance(p, dna)
            return
        for c in ALPHABET:
            visit(p + c)

    visit("")
    return best[0], best[1], visited[0], leaves[0]