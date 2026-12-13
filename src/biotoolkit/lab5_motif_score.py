"""BioToolKit Lab 5 - motif profiles, scores and search.

Indexing conventions
--------------------
* :func:`consensus_score` and :func:`brute_force_motif` use **1-based** start
  positions for motif occurrences (as in the classic "Consensus Motif"
  problem), returning start vectors with 1-based positions.
* :func:`greedy_motif_search` returns the list of motif strings (one per
  input sequence).

Edge cases
----------
* The motif length ``l`` must not exceed the length of the shortest input
  sequence; otherwise :func:`windows` produces no windows and
  :func:`greedy_motif_search` / :func:`brute_force_motif` raise ``ValueError``
  from ``max()``/``min()`` over an empty sequence.  Callers (the pipeline)
  guard against this and report a note instead of crashing.
* ``consensus`` / ``score`` tie-break by the most-common base with the
  alphabet order A < C < G < T.
"""

from collections import Counter
from itertools import product
from math import log2


def profile(sub: list) -> dict:
    """Return the profile matrix ``{base: [counts per column]}`` of motifs."""
    l = len(sub[0])
    return {b: [sum(s[i] == b for s in sub) for i in range(l)] for b in "ACGT"}


def consensus(sub: list) -> str:
    """Return the consensus string (most frequent base per column; ties broken
    A < C < G < T)."""
    l = len(sub[0])
    return "".join(Counter(s[i] for s in sub).most_common(1)[0][0] for i in range(l))


def score(sub: list) -> int:
    """Return the score of a group of motifs: the sum, over all columns, of
    the count of the most frequent base in that column.

    This matches the classic consensus-motif textbook definition used by the
    Lab 5 implementation and is the quantity ``consensus_score``,
    ``greedy_motif_search`` and ``brute_force_motif`` optimise.
    """
    l = len(sub[0])
    p = profile(sub)
    return sum(max(p[b][i] for b in "ACGT") for i in range(l))


def info_content(counts: list) -> float:
    """Return the information content (bits) of one column with base counts.

    ``IC = sum(-p log2 p) = 2 + sum(p log2 p)`` for non-zero counts.
    """
    t = sum(counts)
    return 2 + sum((c / t) * log2(c / t) for c in counts if c > 0)


def consensus_score(dna: list, s: list, l: int) -> int:
    """Score the motif alignment selected by **1-based** start vector ``s``."""
    return score([seq[p - 1:p - 1 + l] for seq, p in zip(dna, s)])


def windows(s: str, l: int) -> list:
    """Return the list of length-``l`` windows of ``s``.  Empty when ``l``
    exceeds ``len(s)``."""
    return [s[i:i + l] for i in range(len(s) - l + 1)]


def greedy_motif_search(dna: list, l: int) -> list:
    """Return the greedy motif (one length-``l`` string per input sequence).

    The first two motif positions are chosen by brute force over all pairs of
    windows; each later sequence adds its best-scoring window.
    """
    bp = max(((a, b) for a in windows(dna[0], l) for b in windows(dna[1], l)),
             key=lambda ab: score(list(ab)))
    ch = list(bp)
    for s in dna[2:]:
        ch.append(max(windows(s, l), key=lambda w: score(ch + [w])))
    return ch


class MaxBudgetExceeded(Exception):
    """Raised by :func:`brute_force_motif` when ``budget`` start vectors have
    been evaluated without a complete search."""


def brute_force_motif(dna: list, l: int, budget: int = None) -> tuple:
    """Return ``(best_start_vector, best_score)`` over all start vectors.

    Start positions are **1-based**.  Ties are broken by the first vector in
    lexicographic (product) order.

    ``budget`` caps the number of start vectors evaluated (permutations are
    exhaustive: the search space is the product over all sequences of their
    window counts).  When the cap is exceeded, ``MaxBudgetExceeded`` is
    raised; the caller reports the partial (best-so-far) result from the
    pipeline instead of claiming an optimum.
    """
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
