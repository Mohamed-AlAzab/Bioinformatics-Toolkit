"""BioToolKit end-to-end pipeline.

:func:`run_pipeline` is the **only** report generator in the project.  Both the
REPL and the CLI call it and write the returned string to ``report.txt``.

The pipeline executes six stages in order:

1.  FASTA summary (length + GC per record)
2.  Restriction-site positions (1-based)
3.  Digest simulation (fragment lengths)
4.  Partial-digest reconstruction (brute force + branch-and-bound)
5.  Motif analysis (greedy, brute-force, median-string B&B)
6.  Rearrangement analysis (reversal distance by BFS, simple / pancake sorts)

The output is deterministic: fixed section order, canonical sorting, no
timestamps, absolute paths or locale-dependent formatting.
"""

from . import lab1_dna, lab2_ops, lab3_pdp_brute, lab4_pdp_bb
from . import lab5_motif_score, lab6_motif_search, lab7_rearrangements
import os

_PACKAGE_DIR = os.path.dirname(os.path.abspath(__file__))
_PROJECT_DIR = os.path.dirname(_PACKAGE_DIR)
_DATA_DIR = os.path.join(os.path.dirname(_PROJECT_DIR), "data")

if not os.path.isdir(_DATA_DIR):
    _DATA_DIR = os.path.join(_PROJECT_DIR, "data")

_FALSA_DEFAULT = os.path.join(_DATA_DIR, "example.fasta")
_MOTIF_DEFAULT = os.path.join(_DATA_DIR, "motif_example.txt")
_PERM_DEFAULT = os.path.join(_DATA_DIR, "permutation.txt")


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _data_path(filename: str) -> str:
    """Return an absolute path to a file in the project's ``data/`` directory,
    resolved relative to the package location (not the CWD)."""
    return os.path.join(_DATA_DIR, filename)


def _read_file(path: str) -> str:
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def _fmt_gc(g: float) -> str:
    """Format GC as a percentage with one decimal, deterministic."""
    return f"{g * 100:.1f}%"


# ---------------------------------------------------------------------------
# stage functions (local, not part of the public API)
# ---------------------------------------------------------------------------

def _stage1_fasta(records: dict) -> list:
    lines = ["Stage 1: FASTA summary", ""]
    for name, seq in records.items():
        gc = lab1_dna.gc_content(seq)
        lines.append(f"  {name}: length={len(seq)}  GC={_fmt_gc(gc)}")
    lines.append("")
    return lines


def _stage2_sites(records: dict, enzyme: str) -> list:
    lines = ["Stage 2: Restriction sites", f"  enzyme={enzyme}"]
    if not enzyme:
        lines.append("  (no enzyme specified)")
        lines.append("")
        return lines, {}
    site_map = {}
    for name, seq in records.items():
        sites = lab1_dna.find_sites(seq, enzyme)
        site_map[name] = sites
        lines.append(f"  {name}: positions={sites}  (1-based)")
    lines.append("")
    return lines, site_map


def _stage3_digest(records: dict, enzyme: str, cut_offset: int) -> list:
    lines = ["Stage 3: Digest simulation"]
    if not enzyme:
        lines.append("  (skipped - no enzyme specified)")
        lines.append("")
        return lines
    for name, seq in records.items():
        frags = lab2_ops.digest(seq, enzyme, cut_offset)
        lens = [len(f) for f in frags]
        lines.append(f"  {name}: fragments={lens}  (n={len(lens)})")
    lines.append("")
    return lines


def _stage4_pdp(records: dict, site_map: dict, enzyme: str) -> list:
    lines = ["Stage 4: Partial digest reconstruction"]

    all_X = []
    for name, sites in site_map.items():
        seq_len = len(records[name])
        X = [0]
        for pos in sites:
            X.append(pos - 1)  # convert 1-based to 0-based
        X.append(seq_len)
        all_X.append((name, sorted(X)))

    if not all_X:
        lines.append("  (no restriction sites found - skipping)")
        lines.append("")
        return lines

    for name, X in all_X:
        L = lab3_pdp_brute.delta_multiset(X)
        L_list = sorted(L.elements())
        lines.append(f"  {name}: X={X}")
        lines.append(f"    L (sorted): {L_list}")

        # brute force
        bf_solutions = lab3_pdp_brute.brute_force_pdp(L_list)
        bf_solutions = sorted(bf_solutions)
        lines.append(f"    brute-force solutions: {bf_solutions}")

        # mirrors
        mirrors = sorted(lab3_pdp_brute.mirror(s) for s in bf_solutions)
        lines.append(f"    mirrors: {mirrors}")

        # branch-and-bound partial digest
        try:
            pd_solutions, stats = lab4_pdp_bb.partial_digest(L_list)
            pd_solutions = sorted(pd_solutions)
            lines.append(f"    branch-and-bound solutions: {pd_solutions}")
            lines.append(f"    stats: calls={stats['calls']}  tested={stats['tested']}")
        except ValueError:
            lines.append("    branch-and-bound: (error)")

        # was X recovered?
        recovered = X in bf_solutions
        lines.append(f"    X recovered: {recovered}")

    lines.append("")
    return lines


#: Maximum number of start vectors the pipeline evaluates in the brute-force
#: motif search.  The reference dataset makes the full search intractable
#: (~1e7 vectors); the capped search reports the best vector found so far and
#: is labelled "partial".  The sample start-vector score below is evaluated
#: directly and needs no budget.
BF_MOTIF_BUDGET = 100000

#: The reference sample start vector shown in the PDF's reference report.
#: It is only used when the motif dataset has exactly five sequences; the
#: pipeline never pads or truncates vectors to match it.
SAMPLE_START_VECTOR = (11, 18, 4, 2, 10)


def _stage5_motif(fasta_records: dict, motif_len: int, motif_path: str = None) -> list:
    lines = ["Stage 5: Motif analysis"]

    # determine the sequence dataset (confirmed rule: use the input FASTA when
    # it contains at least two sequences; otherwise fall back to the sample
    # motif file)
    if len(fasta_records) >= 2:
        seq_list = list(fasta_records.values())
        source = "input FASTA"
    else:
        if motif_path:
            text = _read_file(motif_path)
        else:
            text = _read_file(_MOTIF_DEFAULT)
        seq_list = [ln.strip() for ln in text.splitlines() if ln.strip()]
        source = os.path.basename(motif_path or _MOTIF_DEFAULT)

    lines.append(f"  source: {source}  (n={len(seq_list)})")
    lines.append(f"  motif_len={motif_len}")

    shortest = min(len(s) for s in seq_list)
    if motif_len > shortest:
        lines.append(f"  note: motif_len={motif_len} exceeds shortest sequence "
                     f"(len={shortest}); skipping motif sub-stages")
        lines.append("")
        return lines

    # 5a: greedy motif search (exact, fast)
    greedy = lab5_motif_score.greedy_motif_search(seq_list, motif_len)
    greedy_score = lab5_motif_score.score(greedy)
    lines.append(f"  greedy motifs: {greedy}  score={greedy_score}")

    # 5b: sample start-vector score (five-sequence datasets only)
    if len(seq_list) == len(SAMPLE_START_VECTOR) and all(
            1 <= p <= len(s) - motif_len + 1
            for s, p in zip(seq_list, SAMPLE_START_VECTOR)
    ):
        sv = SAMPLE_START_VECTOR
        lines.append(f"  sample start vector {sv}: score="
                     f"{lab5_motif_score.consensus_score(seq_list, sv, motif_len)}")

    # 5c: brute-force motif search (budget-capped; labelled partial when cut
    # short so the report never over-claims an optimum)
    try:
        bf_best, bf_score = lab5_motif_score.brute_force_motif(
            seq_list, motif_len, budget=BF_MOTIF_BUDGET)
        lines.append(f"  brute-force best start vector: {bf_best}  "
                     f"score={bf_score}")
    except lab5_motif_score.MaxBudgetExceeded as exc:
        lines.append(f"  brute-force: partial (budget={BF_MOTIF_BUDGET}, "
                     f"evaluated={exc.args[0]})")

    # 5d: median string branch-and-bound
    med = lab6_motif_search.median_string_bb(seq_list, motif_len)
    lines.append(f"  median string: {med[0]}  total_dist={med[1]}  "
                 f"visited={med[2]}  leaves={med[3]}")

    lines.append("")
    return lines


def _stage6_rearrangements(permutation: str = None) -> list:
    lines = ["Stage 6: Rearrangement analysis"]

    # the fixed demo pancake
    demo_pancake = lab7_rearrangements.pancake_sort((3, 1, 4, 2))
    lines.append(f"  pancake_sort((3,1,4,2)): flips={demo_pancake}")

    # load the permutation
    if permutation is not None:
        tokens = permutation.split()
    else:
        tokens = _read_file(_PERM_DEFAULT).split()
    perm = tuple(int(x) for x in tokens)
    n = len(perm)
    lines.append(f"  permutation: {perm}  (n={n})")

    # BFS reversal distance (exact)
    if n <= 8:
        dist = lab7_rearrangements.bfs_distances(n)
        d = dist.get(perm, "unknown")
        max_d = max(dist.values())
        lines.append(f"  exact reversal distance: {d}  (max for n={n}: {max_d})")
    else:
        lines.append(f"  exact reversal distance: (n={n} too large for BFS)")

    # simple reversal sort
    srs = lab7_rearrangements.simple_reversal_sort(perm)
    lines.append(f"  simple reversal sort: {len(srs)} moves")
    for move, perm_after in srs:
        lines.append(f"    reverse{move} -> {perm_after}")

    # pancake sort
    flips = lab7_rearrangements.pancake_sort(perm)
    lines.append(f"  pancake sort: {len(flips)} flips  flips={flips}")

    # approximation ratio
    if n <= 8 and n > 1:
        bfs_d = dist.get(perm, 1)
        pancake_steps = len(flips)
        if bfs_d > 0:
            ratio = pancake_steps / bfs_d
            lines.append(f"  approximation ratio (pancake/BFS): {ratio:.2f}")
        else:
            lines.append(f"  approximation ratio: (permutation already sorted)")

    lines.append("")
    return lines


# ---------------------------------------------------------------------------
# public entry point
# ---------------------------------------------------------------------------

def run_pipeline(
    fasta_text: str,
    enzyme: str,
    cut_offset: int = 1,
    motif_len: int = 4,
    window: int = 20,
    permutation: str = None,
    input_label: str = "input.fasta",
) -> str:
    """Run the six-stage end-to-end pipeline and return the report as a string.

    Parameters
    ----------
    fasta_text:
        The FASTA text to process.
    enzyme:
        The restriction-recognition site (e.g. ``"GAATTC"``).  An empty string
        skips site / digest / PDP sub-stages.
    cut_offset:
        Number of bases from the start of the recognition site to cut.
    motif_len:
        Length used for the motif sub-stages in Stage 5.
    window:
        Window size for the GC sliding window (Stage 1, reporting only).
    permutation:
        A space-separated string such as ``"6 1 2 3 4 5"``.  When ``None``,
        ``data/permutation.txt`` is loaded.
    input_label:
        Display-only label shown in the report header; never an absolute path.

    Returns
    -------
    str
        The complete report, ready to be written to ``report.txt`` with
        ``encoding="utf-8"`` and ``newline="\\n"``.
    """
    records = lab1_dna.parse_fasta(fasta_text)
    # normalise case for consistent GC computation; keep original for sites
    records_norm = {k: v.upper() for k, v in records.items()}

    lines = []
    lines.append("=" * 60)
    lines.append("BioToolKit pipeline report")
    lines.append("=" * 60)
    lines.append(f"input: {input_label}")
    lines.append(f"enzyme={enzyme or '-'}  cut_offset={cut_offset}  "
                 f"motif_len={motif_len}  window={window}")
    lines.append("")

    lines += _stage1_fasta(records_norm)

    site_lines, site_map = _stage2_sites(records_norm, enzyme)
    lines += site_lines
    lines += _stage3_digest(records_norm, enzyme, cut_offset)
    lines += _stage4_pdp(records_norm, site_map, enzyme)
    lines += _stage5_motif(records_norm, motif_len)
    lines += _stage6_rearrangements(permutation)

    lines.append("end of report")
    return "\n".join(lines) + "\n"
