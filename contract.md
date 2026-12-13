# BioToolKit — Contract

This document is the public contract for the `biotoolkit` package.  Both the
REPL (`biotoolkit` / `python -m biotoolkit`) and the CLI (`toolkit`) call the
same module functions; no interface code contains algorithm logic.  Results are
deterministic and byte-identical for identical inputs.

Every interface and module has a named **primary owner** and **secondary
reviewer** (see the ownership table at the end).

## 1. Package layout

```
src/biotoolkit/
    __init__.py            package marker + public module list
    __main__.py            `python -m biotoolkit` -> repl.main()
    repl.py                interactive REPL (the `biotoolkit` command)
    cli.py                 subcommand CLI (the `toolkit` command)
    pipeline.py            run_pipeline(...) — the only report generator
    lab1_dna.py            Lab 1: DNA basics
    lab2_ops.py            Lab 2: transcription / PCR / digestion
    lab3_pdp_brute.py      Lab 3: partial digest problem (brute force)
    lab4_pdp_bb.py         Lab 4: partial digest (branch and bound) + SPDP
    lab5_motif_score.py    Lab 5: motif profiles, scores, search
    lab6_motif_search.py   Lab 6: median string, brute force, B&B
    lab7_rearrangements.py Lab 7: reversals, BFS distance, pancakes
```

Standard library only.  No third-party imports.  Position/indexing conventions
are documented per function below.

## 2. Indexing conventions

- **Biological coordinates are 1-based.**  Any public function that returns a
  biological position (restriction-site positions, motif start positions)
  returns 1-based values, and any public function that accepts a biological
  position (motif start vectors, reversal `i`/`j`) expects 1-based values.
- **Python sequence indexing is 0-based.**  Character access such as `seq[i]`
  and the start index returned by `most_gc_rich_window` are 0-based.
- Permutations are tuples of 1-based integers; `reverse(p, i, j)` uses 1-based
  inclusive `i, j`.

Function-by-function conventions are repeated in each module's docstring.

## 3. Exposed functions

### lab1_dna
| Function | Signature | Returns / behavior | Indexing |
|---|---|---|---|
| `complement` | `(seq: str) -> str` | base-by-base complement; ``""`` for empty; non-ACGT raises `KeyError` | char 0-based |
| `reverse_complement` | `(seq: str) -> str` | complement then reverse | char 0-based |
| `gc_content` | `(seq: str) -> float` | GC fraction 0–1; `ZeroDivisionError` for empty | — |
| `hydrogen_bonds` | `(seq: str) -> int` | total H-bonds (A–T=2, C–G=3); 0 for empty | — |
| `is_palindromic_site` | `(seq: str) -> bool` | seq == reverse_complement(seq) | — |
| `find_sites` | `(seq, site) -> list[int]` | 1-based start positions of every (overlapping) match | **1-based** |
| `most_gc_rich_window` | `(seq, w) -> (start, window, gc)` | 0-based start of best window (leftmost tie) | **0-based** start |
| `parse_fasta` | `(text) -> dict` | `{name: sequence}`; lowercase preserved; empty text → `{}` | — |
| `storage_mb` | `(seq) -> float` | `len(seq)` bytes / 1024^2; 0.0 for empty | — |

### lab2_ops
| Function | Signature | Returns / behavior |
|---|---|---|
| `transcribe` | `(dna) -> str` | T→U |
| `translate` | `(mrna) -> str` | from first ATG/AUG to first in-frame stop; ``""`` if no start; trailing incomplete codon ignored. Note: `translate("AUGGCUUUGGGGUAA")` returns `MALG` in this implementation (PDF lists `MAWG` — see confirmations). |
| `classify` | `(orig, mut) -> str` | `"Frameshift"` / `"Silent"` / `"Nonsense"` / `"Missense"` |
| `pcr_copies` | `(cycles, efficiency=1.0) -> float` | `(1+efficiency)**cycles` |
| `cycles_needed` | `(target, efficiency=1.0) -> int` | smallest cycles reaching `target` |
| `digest` | `(seq, site, cut_offset=1) -> list[str]` | fragment strings; zero cuts → `[seq]`; `cut_offset` added to each 0-based match |
| `copy_sequential` | `(s, n) -> (pool, ops)` | `2**n` copies, one at a time |
| `copy_doubling` | `(s, n) -> (pool, ops)` | `2**n` copies in `n` rounds |

### lab3_pdp_brute
| Function | Signature | Returns / behavior |
|---|---|---|
| `delta_multiset` | `(X) -> Counter` | pairwise abs distances; **multiset via `Counter`** |
| `n_from_len` | `(m) -> int|None` | `n` with `n(n-1)/2 == m`, else `None` |
| `brute_force_pdp` | `(L) -> list[list]` | canonically sorted solutions; empty `L` → `[]` |
| `mirror` | `(X) -> list` | mirror image of map `X` |

### lab4_pdp_bb
| Function | Signature | Returns / behavior |
|---|---|---|
| `distances` | `(y, X) -> Counter` | distances from candidate `y` to placed points |
| `partial_digest` | `(L) -> (solutions, stats)` | B&B solutions + `{"calls","tested"}`; canonically sorted |
| `spdp` | `(gamma, lam) -> (w, pairs, sols)` | symmetric partial digest |

### lab5_motif_score
| Function | Signature | Returns / behavior |
|---|---|---|
| `profile` | `(sub) -> dict` | `{base: [per-column counts]}` |
| `consensus` | `(sub) -> str` | most-frequent base per column; ties A<C<G<T |
| `score` | `(sub) -> int` | sum over columns of the most-frequent base count |
| `info_content` | `(counts) -> float` | bits per column |
| `consensus_score` | `(dna, s, l) -> int` | score at **1-based** start vector `s` |
| `windows` | `(s, l) -> list` | length-`l` windows; empty if `l>len(s)` |
| `greedy_motif_search` | `(dna, l) -> list[str]` | greedy motif (string per sequence) |
| `brute_force_motif` | `(dna, l, budget=None) -> (vector, score)` | **1-based** best start vector; `budget` caps evaluations and raises `MaxBudgetExceeded` when the search space exceeds it |

### lab6_motif_search
| Function | Signature | Returns / behavior |
|---|---|---|
| `hamming` | `(a, b) -> int` | Hamming distance (equal length) |
| `total_distance` | `(w, dna) -> int` | sum of per-sequence min Hamming to any window |
| `brute_force_median` | `(dna, l) -> (word, dist)` | exhaustive median; ties A<C<G<T |
| `nearest_windows` | `(v, dna) -> list[int]` | **1-based** nearest-occurrence position per sequence |
| `median_string_bb` | `(dna, l) -> (word, dist, visited, leaves)` | branch-and-bound; deterministic counts |

### lab7_rearrangements
| Function | Signature | Returns / behavior |
|---|---|---|
| `reverse` | `(p, i, j)` | reversal of **1-based** inclusive `i..j` |
| `simple_reversal_sort` | `(p) -> list[(move, perm)]` | each reversal move with resulting permutation; `[]` if sorted / length 1 |
| `bfs_distances` | `(n, prefix_only=False) -> dict` | full reversal graph distances (practical for `n<=8`) |
| `pancake_sort` | `(p) -> list[int]` | flip sizes (1-based); `[]` if sorted / length 1 |

### pipeline
| Function | Signature | Behavior |
|---|---|---|
| `run_pipeline` | `(fasta_text, enzyme, cut_offset=1, motif_len=4, window=20, permutation=None, input_label="input.fasta") -> str` | Runs stages 1–6 in order and returns the complete report string. The only report generator. `input_label` is display-only and must never be an absolute path. |

## 4. Edge-case behavior

| Edge case | Behavior |
|---|---|
| Empty sequences | `complement("")=reverse_complement("")=""`, `hydrogen_bonds("")=0`, `storage_mb("")=0.0`; `gc_content("")` raises `ZeroDivisionError`; `parse_fasta("")={}` |
| Non-ACGT characters | `complement`/`reverse_complement` raise `KeyError` |
| Lowercase FASTA bases | `parse_fasta` preserves case; pipeline upper-cases before GC computation |
| Incomplete trailing codons | `translate` ignores the final 1–2 bases |
| Empty distance multiset `L` | `brute_force_pdp([])` and `partial_digest` short-circuit to `[]` |
| Length-1 permutations | `simple_reversal_sort`/`pancake_sort` return `[]` |
| Motif length > shortest sequence | pipeline Stage 5 notes it and skips motif sub-stages; `greedy_motif_search` raises `ValueError` on an empty window set (guard in pipeline) |
| Zero-cut enzymes | `digest` returns `[seq]`; pipeline Site 2 reports `[]` and still runs Stages 3–6 |
| No `ATG` start codon | `translate` returns `""` |

Randomness: not used in any shipped module, so no seed is required.  `seed 42`
is the convention to use should any module introduce randomness.

## 5. Report determinism

- Fixed section order (Stages 1–6), fixed header lines, blank lines between
  sections, and a `end of report` terminator.
- Solution lists and mirrors are canonically sorted.
- No timestamps, absolute paths, hostnames, or locale-dependent formatting.
- `report.txt` is written with `encoding="utf-8"` and `newline="\n"`.
- The REPL and CLI pass the same display-only `input_label` (the plain
  basename of the input FASTA) so their reports are byte-identical.

## 6. Data-file resolution

`data/` paths are resolved relative to the package location, not the CWD:
`data/example.fasta`, `data/motif_example.txt`, `data/permutation.txt`.

## 7. Ownership

Every module/interface has a primary owner and a secondary reviewer.

| Component | Primary owner | Secondary reviewer |
|---|---|---|
| `lab1_dna` | Mohamed | AlAzab |
| `lab2_ops` | AlAzab | Mohamed |
| `lab3_pdp_brute` | John | Sleem |
| `lab4_pdp_bb` | Sleem | John |
| `lab5_motif_score` | Arafa | AlAzab |
| `lab6_motif_search` | AlAzab | Arafa |
| `lab7_rearrangements` | Mohamed | John |
| `repl` (REPL) | Sleem | Mohamed |
| `cli` (CLI) | John | AlAzab |
| `pipeline` | AlAzab | Mohamed |
| `tests` | Arafa | Sleem |
| Bonus A — parallel exponential search | John | Arafa |
| Bonus B — visualisation GUI | Sleem | AlAzab |

## 8. `python -m biotoolkit` (PDF requirement, section 1)

With a `src/` layout the package only becomes importable from the repository
root once it is installed.  Both launch paths are now verified:

- **After `pip install -e .`** (any Python >= 3.10): `python -m biotoolkit`
  and the `biotoolkit` / `toolkit` console scripts work from **any**
  directory, including the repository root, with no `PYTHONPATH`.  Verified
  on CPython 3.11.18 (editable install, run from a separate working
  directory).
- **Before install (development):** use `PYTHONPATH=src python -m biotoolkit`
  from the repository root.  The plan's "Items to Confirm" section (line
  252) explicitly asks the instructor whether the `PYTHONPATH=src` launch is
  acceptable; either answer is documented here rather than silently changed.

## 9. Bonus A — parallel exponential search (`parallel.py`)

`biotoolkit/parallel.py` provides `ProcessPoolExecutor` drivers for the three
exponential workloads, each partitioning the same search space across workers
and merging so the result is **exactly** the serial result:

- `parallel_brute_force_pdp(L, jobs)` — candidate combinations split
  round-robin; solutions canonically sorted.
- `parallel_brute_force_motif(dna, l, jobs)` — the product/rank space of
  start vectors split into contiguous rank ranges; the global best is the
  chunk best with the highest score (ties broken by smallest rank, matching
  the serial keep-first-maximum rule).
- `parallel_bfs_distances(n, jobs, prefix_only=False)` — layer-by-layer BFS,
  frontier split across workers, parent de-duplicates.

`benchmark_bonus_a.py` (run with the `if __name__ == "__main__":` guard the
plan requires) benchmarks K = 1, 2, 4, 8, records wall-clock time and speedup,
and asserts parallel == serial, writing `bonus_benchmark.txt`.

## 10. Bonus B — visualisation GUI (`biotoolkit_gui.py`)

Tkinter + `tkinter.Canvas` only.  Four views, each computed by the shared core
functions (so they stay consistent with the CLI/REPL for identical inputs):
a to-scale restriction map (via `find_sites`/`digest`), a sliding-window GC
plot (via `gc_content`), a motif logo (via `profile`), and a permutation
diagram (via `simple_reversal_sort`).  Launch with
`python biotoolkit_gui.py [--fasta data/example.fasta] [--enzyme GAATTC]`.
