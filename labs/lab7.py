"""Bioinformatics Algorithms - Lab 7: genome rearrangements, reversals and pancakes."""

from collections import deque


def reverse(p, i: int, j: int):
    p = list(p)
    return tuple(p[:i - 1] + p[i - 1:j][::-1] + p[j:])


def simple_reversal_sort(p) -> list:
    p, steps = tuple(p), []
    for k in range(1, len(p) + 1):
        if p[k - 1] != k:
            j = p.index(k) + 1
            p = reverse(p, k, j)
            steps.append(((k, j), p))
    return steps


def bfs_distances(n: int, prefix_only: bool = False) -> dict:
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


if __name__ == "__main__":
    print(reverse((1, 2, 3, 4, 5, 6), 2, 4))
    print(simple_reversal_sort((2, 3, 4, 5, 1)))
    d = bfs_distances(5)
    print(len(d), max(d.values()))
    print(pancake_sort((3, 1, 4, 2)))
