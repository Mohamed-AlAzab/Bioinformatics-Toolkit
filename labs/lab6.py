"""Bioinformatics Algorithms - Lab 6: median string, brute force and branch and bound."""

from itertools import product

ALPHABET = "ACGT"


def hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


def total_distance(w: str, dna: list) -> int:
    l = len(w)
    return sum(min(hamming(w, s[i:i + l]) for i in range(len(s) - l + 1)) for s in dna)


def brute_force_median(dna: list, l: int) -> tuple:
    best = min(("".join(w) for w in product(ALPHABET, repeat=l)),
               key=lambda w: total_distance(w, dna))
    return best, total_distance(best, dna)


def nearest_windows(v: str, dna: list) -> list:
    l, out = len(v), []
    for s in dna:
        d = [hamming(v, s[i:i + l]) for i in range(len(s) - l + 1)]
        out.append(d.index(min(d)) + 1)
    return out


def median_string_bb(dna: list, l: int) -> tuple:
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


if __name__ == "__main__":
    dna = ["ATGCGT", "ATGCGC", "ATGTGT"]
    print(brute_force_median(dna, 3))
    print(nearest_windows("ATG", dna))
    print(median_string_bb(dna, 3))
