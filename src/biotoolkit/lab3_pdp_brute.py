"""BioToolKit Lab 3 - Partial Digest Problem (brute force).

Indexing conventions
--------------------
* Distance multisets are ``collections.Counter`` objects (never ``set``), so
  multiplicities are preserved.
* Solution maps ``X`` are sorted lists of ascending positions.

Edge cases
----------
* Empty multiset ``L = []``: :func:`brute_force_pdp` returns ``[]``.
* A multiset whose size is not ``n(n-1)/2`` for any integer ``n``:
  :func:`n_from_len` returns ``None`` and :func:`brute_force_pdp` returns
  ``[]``.
"""

from collections import Counter
from itertools import combinations


def delta_multiset(X: list) -> Counter:
    """Return the multiset of pairwise absolute distances of points ``X``.

    Uses :class:`Counter` so repeated distances are counted multiple times.
    """
    return Counter(abs(a - b) for a, b in combinations(X, 2))


def n_from_len(m: int):
    """Return the number of points ``n`` whose pairwise-distance multiset has
    size ``m == n(n-1)/2``, or ``None`` if ``m`` is not a valid size."""
    n = round((1 + (1 + 8 * m) ** 0.5) / 2)
    return n if n * (n - 1) // 2 == m else None


def brute_force_pdp(L: list) -> list:
    """Solve the partial digest problem by brute force.

    Parameters
    ----------
    L:
        The (possibly unsorted) multiset of pairwise distances of an unknown
        point map, given as a list with repetitions.

    Returns
    -------
    list of list
        All valid sorted maps ``[0, ..., w]`` whose distance multiset equals
        ``L``, canonically sorted.  An empty list when no solution exists
        (including when ``L`` itself is empty).
    """
    L = sorted(L)
    if not L:
        # empty distance multiset: there is no valid map (a single point has
        # zero pairwise distances, so a non-empty map is required).
        return []
    w = max(L)
    target = Counter(L)
    n = n_from_len(len(L))
    if n is None:
        return []
    cand = sorted(v for v in set(L) if v < w)
    return [
        sorted((0, w) + inner)
        for inner in combinations(cand, n - 2)
        if delta_multiset(sorted((0, w) + inner)) == target
    ]


def mirror(X: list) -> list:
    """Return the mirror image of map ``X`` (reflect about its midpoint)."""
    w = max(X)
    return sorted(w - x for x in X)
