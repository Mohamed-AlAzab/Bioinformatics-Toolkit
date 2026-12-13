"""BioToolKit Lab 4 - Partial Digest (branch and bound) and the SPDP.

Indexing conventions
--------------------
* Distance multisets are :class:`collections.Counter` objects (never ``set``).
* Solution maps are sorted lists of ascending positions.

Edge cases
----------
* Empty multiset ``L``: :func:`partial_digest` returns ``([], {"calls": 1,
  "tested": 0})``.  The maximum of an empty multiset would otherwise raise
  ``ValueError``; the caller is expected to check up-front (the pipeline does).
* ``spdp`` expects ``gamma`` of even length.
"""

from collections import Counter
from itertools import product


def distances(y: int, X: list) -> Counter:
    """Return the multiset of distances from candidate point ``y`` to the
    points already placed in ``X``."""
    return Counter(abs(y - x) for x in X)


def partial_digest(L: list) -> tuple:
    """Reconstruct a point map ``X`` from its distance multiset ``L`` using the
    branch-and-bound partial-digest algorithm.

    Returns
    -------
    (list, dict)
        * ``solutions``: all sorted valid maps, canonically sorted.
        * ``stats``: ``{"calls": <number of place() calls>,
                        "tested": <candidate positions tested>}``.
    """
    L = Counter(L)
    w = max(L)
    L[w] -= 1
    if L[w] == 0:
        del L[w]
    sols, stats = [], {"calls": 0, "tested": 0}
    place(L, [0, w], w, sols, stats)
    return sols, stats


def place(L: Counter, X: list, w: int, sols: list, stats: dict) -> None:
    """Recursive worker for :func:`partial_digest`; not part of the public
    interface (excluded from ``contract.md``'s stable API)."""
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
    """Solve the *symmetric* partial digest problem.

    Parameters
    ----------
    gamma:
        Symmetric distance multiset: ``[lambda_1, ..., lambda_N,
        lambda_1, ..., lambda_N]`` (each fragment length appears twice).
    lam:
        The consecutive fragment lengths (in any order) whose sum is the
        map width.

    Returns
    -------
    (int, list, list)
        ``(w, pairs, solutions)`` where ``pairs`` are the ``(g_i, g_{N+1-i})``
        pairs and ``solutions`` are the sorted valid maps.
    """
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
