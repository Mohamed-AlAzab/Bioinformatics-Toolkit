"""BioToolKit Lab 7 - genome rearrangements: reversals and pancakes.

Indexing conventions
--------------------
* :func:`reverse` uses **1-based** positions ``i, j`` (inclusive), matching the
  standard reversal notation (reverse the segment from position ``i`` to
  position ``j``).
* Permutations are tuples of 1-based integers.

Edge cases
----------
* Length-1 permutations: :func:`simple_reversal_sort` and
  :func:`pancake_sort` both return ``[]`` (already sorted).
* :func:`bfs_distances(n)` exhaustively enumerates all ``n!`` permutations;
  only practical for small ``n`` (``n <= 8``).
"""

from collections import deque


def reverse(p, i: int, j: int):
    """Return the permutation obtained by reversing positions ``i..j``
    (1-based, inclusive)."""
    p = list(p)
    return tuple(p[:i - 1] + p[i - 1:j][::-1] + p[j:])


def simple_reversal_sort(p) -> list:
    """Sort ``p`` using the left-to-right greedy reversal strategy.

    Returns a list of ``(move, permutation)`` where ``move`` is the 1-based
    ``(i, j)`` tuple of the reversal applied and ``permutation`` is the
    resulting permutation.  An already-sorted permutation yields ``[]``.
    """
    p, steps = tuple(p), []
    for k in range(1, len(p) + 1):
        if p[k - 1] != k:
            j = p.index(k) + 1
            p = reverse(p, k, j)
            steps.append(((k, j), p))
    return steps


def bfs_distances(n: int, prefix_only: bool = False) -> dict:
    """Breadth-first-search the full reversal (or prefix-reversal) graph on the
    ``n!`` permutations of ``1..n``.

    Returns ``{permutation: reversal_distance to identity}``.
    """
    ident = tuple(range(1, n + 1))
    dist = {ident: 0}
    q = deque([ident])
    while q:
        p = q.popleft()
        for i in ([1] if prefix_only else range(1, n)):
            for j in range(i + 1, n + 1):
                r = reverse(p, i, j)
                if r not in dist:
                    dist[r] = dist[p] + 1
                    q.append(r)
    return dist


def pancake_sort(p) -> list:
    """Sort ``p`` by pancakes (prefix reversals) and return the list of flip
    sizes (1-based).  An already-sorted permutation yields ``[]``."""
    p = tuple(p)
    flips = []
    for size in range(len(p), 1, -1):
        m = p.index(size) + 1
        if m == size:
            continue
        if m != 1:
            p = reverse(p, 1, m)
            flips.append(m)
        p = reverse(p, 1, size)
        flips.append(size)
    return flips
