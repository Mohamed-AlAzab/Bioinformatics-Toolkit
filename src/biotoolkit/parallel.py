"""Bonus A -- parallel exponential search.

Workers and drivers for the three exponential workloads, meant to be driven
by a ``concurrent.futures.ProcessPoolExecutor`` when the CLI receives
``--jobs K``:

* brute-force PDP            (lab3_pdp_brute.brute_force_pdp)
* brute-force motif search   (lab5_motif_score.brute_force_motif)
* Lab 7 reversal-distance BFS (lab7_rearrangements.bfs_distances)

The serial implementations in ``lab3_pdp_brute`` / ``lab5_motif_score`` /
``lab7_rearrangements`` remain the sources of truth.  Each worker evaluates a
**disjoint** slice of the same search space and its partial results are merged
so that the final answer is exactly identical to the serial search:

* PDP: the candidate combinations are partitioned round-robin across workers;
  solutions are combined and canonically sorted (the serial result is also
  sorted before comparison / display).
* Motif: the lexicographic (product, last index fastest) rank space is cut
  into contiguous chunks; the global best is the chunk best with the highest
  score, ties broken by smallest rank -- exactly the serial rule of keeping
  the first maximum.
* BFS: layer-by-layer breadth first search; each layer's frontier is split
  across workers, each worker reports neighbours not yet visited, and the
  parent de-duplicates (BFS layering guarantees identical distances).

Workers are top-level callables of this importable module so they pickle
correctly under the ``spawn`` start method (no ``if __name__ == "__main__"``
guard is needed here; the guard belongs to the entry script,
``benchmark_bonus_a.py``).
"""

from collections import Counter
from itertools import combinations

from . import lab3_pdp_brute, lab5_motif_score, lab7_rearrangements


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _partition(seq, k: int):
    """Split ``seq`` into ``k`` round-robin chunks."""
    return [list(seq[i::k]) for i in range(k)]


def _product_counts(dna: list, l: int):
    """Per-sequence window counts for the brute-force motif rank space."""
    return [len(s) - l + 1 for s in dna]


def _rank_to_vector(rank: int, counts: list) -> tuple:
    """Mixed-radix decode (last index fastest, matching
    ``itertools.product`` order)."""
    vector = []
    for c in reversed(counts):
        rank, d = divmod(rank, c)
        vector.append(d + 1)  # 1-based
    return tuple(reversed(vector))


# ---------------------------------------------------------------------------
# brute-force PDP
# ---------------------------------------------------------------------------

def _pdp_chunk(args):
    """Worker: evaluate one round-robin chunk of candidate inner maps."""
    target, w, n, chunk = args
    return [
        sorted((0, w) + inner)
        for inner in chunk
        if lab3_pdp_brute.delta_multiset(sorted((0, w) + inner)) == target
    ]


def parallel_brute_force_pdp(L: list, jobs: int = 1) -> list:
    """Parallel (exactly equivalent) version of
    :func:`lab3_pdp_brute.brute_force_pdp`.  Returns the canonically sorted
    list of solutions."""
    L = sorted(L)
    if not L:
        return []
    w = max(L)
    target = Counter(L)
    n = lab3_pdp_brute.n_from_len(len(L))
    if n is None:
        return []
    cand = sorted(v for v in set(L) if v < w)
    combos = list(combinations(cand, n - 2))
    chunks = _partition(combos, max(1, jobs))
    args = [(target, w, n, c) for c in chunks]
    if jobs <= 1:
        sols = _pdp_chunk(args[0])
        return sorted(sols)
    return sorted(_map_parallel(_pdp_chunk, args, jobs))


def _map_parallel(worker, chunks, jobs):
    """Run ``worker`` over the chunks in a ProcessPoolExecutor and flatten the
    results in chunk order (each worker is expected to return a list)."""
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        results = list(ex.map(worker, chunks))
    return [item for chunk in results for item in chunk]


def _map_parallel_raw(worker, chunks, jobs):
    """Like :func:`_map_parallel` but returns one result per chunk (no
    flattening), for workers whose result is a single value."""
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        return list(ex.map(worker, chunks))


# ---------------------------------------------------------------------------
# brute-force motif search
# ---------------------------------------------------------------------------

def _motif_chunk(args):
    """Worker: evaluate ranks in [start, stop).  Returns
    ``(best_score, best_rank, best_vector)`` for the chunk."""
    dna, l, start, stop = args
    counts = _product_counts(dna, l)
    best_score, best_rank, best_vec = -1, None, None
    for rank in range(start, stop):
        vec = _rank_to_vector(rank, counts)
        sc = lab5_motif_score.consensus_score(dna, vec, l)
        if sc > best_score:  # keep first maximum in rank order, like serial
            best_score, best_rank, best_vec = sc, rank, vec
    return (best_score, best_rank, best_vec)


def parallel_brute_force_motif(dna: list, l: int, jobs: int = 1):
    """Parallel (exactly equivalent) version of
    :func:`lab5_motif_score.brute_force_motif` **without** a budget cap.
    Returns ``(best_start_vector, best_score)`` with 1-based positions."""
    counts = _product_counts(dna, l)
    total = 1
    for c in counts:
        total *= c
    if jobs <= 1:
        best_score, _, best_vec = _motif_chunk((dna, l, 0, total))
        return best_vec, best_score
    chunk = (total + jobs - 1) // jobs
    slices = [(dna, l, i * chunk, min(total, (i + 1) * chunk))
              for i in range(jobs) if i * chunk < total]
    results = _map_parallel_raw(_motif_chunk, slices, jobs)
    # global best: highest score; ties broken by smallest rank (first in
    # product order) -- identical to the serial keep-first-maximum rule.
    best = min(results, key=lambda r: (-r[0], r[1] if r[1] is not None else 0))
    return best[2], best[0]


# ---------------------------------------------------------------------------
# Lab 7 reversal-distance BFS
# ---------------------------------------------------------------------------

def _bfs_frontier_chunk(args):
    """Worker: for a chunk of frontier permutations, return the neighbours
    (single reversals) that are not already visited."""
    chunk, visited, n, i_upper = args
    visited = set(visited)
    fresh = set()
    for p in chunk:
        for i in range(1, i_upper + 1):
            for j in range(i + 1, n + 1):
                r = lab7_rearrangements.reverse(p, i, j)
                if r not in visited and r not in fresh:
                    fresh.add(r)
    return list(fresh)


def parallel_bfs_distances(n: int, jobs: int = 1, prefix_only: bool = False) -> dict:
    """Parallel layer-by-layer BFS returning the same ``{perm: distance}``
    mapping as :func:`lab7_rearrangements.bfs_distances`."""
    if jobs <= 1:
        return lab7_rearrangements.bfs_distances(n, prefix_only)
    ident = tuple(range(1, n + 1))
    dist = {ident: 0}
    visited = {ident}
    frontier = [ident]
    d = 0
    i_upper = 1 if prefix_only else n - 1
    while frontier:
        d += 1
        new_frontier = []
        chunks = _partition(frontier, jobs)
        args = [(c, tuple(visited), n, i_upper) for c in chunks]
        # _map_parallel flattens the per-chunk neighbour lists, so each item
        # here is a single neighbour permutation.
        for r in _map_parallel(_bfs_frontier_chunk, args, jobs):
            if r not in visited:
                visited.add(r)
                dist[r] = d
                new_frontier.append(r)
        frontier = new_frontier
    return dist
