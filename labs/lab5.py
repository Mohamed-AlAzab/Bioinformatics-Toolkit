"""Bioinformatics Algorithms - Lab 5: motifs, profiles, consensus and greedy search."""

from collections import Counter
from itertools import product
from math import log2


def profile(sub: list) -> dict:
    l = len(sub[0])
    return {b: [sum(s[i] == b for s in sub) for i in range(l)] for b in "ACGT"}


def consensus(sub: list) -> str:
    l = len(sub[0])
    return "".join(Counter(s[i] for s in sub).most_common(1)[0][0] for i in range(l))


def score(sub: list) -> int:
    p = profile(sub)
    return sum(max(p[b][i] for b in "ACGT") for i in range(len(sub[0])))


def info_content(counts: list) -> float:
    t = sum(counts)
    return 2 + sum((c / t) * log2(c / t) for c in counts if c > 0)


def consensus_score(dna: list, s: list, l: int) -> int:
    return score([seq[p - 1:p - 1 + l] for seq, p in zip(dna, s)])


def windows(s: str, l: int) -> list:
    return [s[i:i + l] for i in range(len(s) - l + 1)]


def greedy_motif_search(dna: list, l: int) -> list:
    bp = max(((a, b) for a in windows(dna[0], l) for b in windows(dna[1], l)),
             key=lambda ab: score(list(ab)))
    ch = list(bp)
    for s in dna[2:]:
        ch.append(max(windows(s, l), key=lambda w: score(ch + [w])))
    return ch


def brute_force_motif(dna: list, l: int) -> tuple:
    best, bs = None, -1
    for sv in product(*[range(1, len(s) - l + 2) for s in dna]):
        sc = consensus_score(dna, sv, l)
        if sc > bs:
            best, bs = sv, sc
    return best, bs


if __name__ == "__main__":
    sub = ["ACGTACGT", "ACGTTCGT", "ACGAACGT"]
    print(consensus(sub), score(sub))
    print(info_content([3, 1, 0, 0]))
    dna = ["ATGCGTAC", "ATGCGTTC", "ATGTGTAC"]
    print(greedy_motif_search(dna, 4))
    print(brute_force_motif(dna, 4))
