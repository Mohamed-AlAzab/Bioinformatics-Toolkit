"""BioToolKit Lab 6 - median string, brute force and branch and bound.

Indexing conventions
--------------------
* :func:`nearest_windows` returns **1-based** positions of the nearest
  occurrence of each input sequence.

Edge cases
----------
* The motif length ``l`` must not exceed the length of the shortest input
  sequence; otherwise :func:`total_distance` iterates over ``range(len(s)-l+1)``
  and the minimum is undefined (the pipeline guards against this).
* The branch-and-bound traversal order is A < C < G < T, fixed, so the count
  of visited/leaf nodes is deterministic.
"""

from itertools import product

ALPHABET = "ACGT"


def hamming(a: str, b: str) -> int:
    """Return the Hamming distance between two equal-length strings."""
    return sum(x != y for x, y in zip(a, b))


def total_distance(w: str, dna: list) -> int:
    """Return the sum, over each input sequence, of the minimum Hamming
    distance between ``w`` and any window in it."""
    l = len(w)
    return sum(min(hamming(w, s[i:i + l]) for i in range(len(s) - l + 1)) for s in dna)


def brute_force_median(dna: list, l: int) -> tuple:
    """Return ``(best_word, best_distance)`` from an exhaustive search over all
    ``4 ** l`` words.  Ties are broken by the first word A < C < G < T in
    lexicographic order."""
    candidates = ("".join(w) for w in product(ALPHABET, repeat=l))
    best = min(candidates, key=lambda w: total_distance(w, dna))
    return best, total_distance(best, dna)


def nearest_windows(v: str, dna: list) -> list:
    """Return the **1-based** position of the nearest occurrence of ``v`` in
    each input sequence (first position on ties)."""
    l, out = len(v), []
    for s in dna:
        d = [hamming(v, s[i:i + l]) for i in range(len(s) - l + 1)]
        out.append(d.index(min(d)) + 1)
    return out


def median_string_bb(dna: list, l: int) -> tuple:
    """Return ``(median_string, total_distance, visited_nodes, leaves_explored)``
    from the median-string branch-and-bound algorithm.

    The traversal and bypass rules are deterministic, so the node counts are
    reproducible.
    """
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
