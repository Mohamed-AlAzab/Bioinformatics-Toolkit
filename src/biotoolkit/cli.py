"""BioToolKit subcommand CLI, exposed as the ``toolkit`` console script.

Every subcommand calls the same module functions used by the REPL, so results
are identical regardless of the interface.  The ``pipeline`` subcommand is the
only way to generate ``report.txt`` from the command line; it accepts
``--fasta --enzyme --motif-len --window --permutation`` and writes the report
to ``report.txt`` in the current working directory.
"""

import argparse
import os
import sys

from . import lab1_dna, lab2_ops, lab3_pdp_brute, lab4_pdp_bb
from . import lab5_motif_score, lab6_motif_search, lab7_rearrangements
from . import pipeline


def _read_or_stdin(path):
    if path is None or path == "-":
        return sys.stdin.read()
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def _parse_perm_arg(text: str) -> tuple:
    return tuple(int(x) for x in text.split()) if text.strip() else None


def cmd_fasta(args):
    records = lab1_dna.parse_fasta(_read_or_stdin(args.file))
    for name, seq in records.items():
        gc = lab1_dna.gc_content(seq)
        print(f"{name}\t{len(seq)}\t{gc:.6f}")


def cmd_translate(args):
    dna = _read_or_stdin(args.file).strip()
    if args.mrna:
        dna = dna.replace("T", "U")
    print(lab2_ops.translate(dna))


def cmd_mutate(args):
    print(lab2_ops.classify(args.orig, args.mut))


def cmd_digest(args):
    seq = _read_or_stdin(args.file).strip()
    frags = lab2_ops.digest(seq, args.enzyme, args.cut_offset)
    print(" ".join(str(len(f)) for f in frags))


def cmd_pdp_brute(args):
    L = _parse_int_list(args.distances)
    from . import parallel
    sols = (parallel.parallel_brute_force_pdp(L, jobs=args.jobs)
            if args.jobs > 1
            else sorted(lab3_pdp_brute.brute_force_pdp(L)))
    print("[", ", ".join(_fmt_int_list(s) for s in sols), "]")


def cmd_pdp_bb(args):
    L = _parse_int_list(args.distances)
    sols, stats = lab4_pdp_bb.partial_digest(L)
    sols = sorted(sols)
    print("[", ", ".join(_fmt_int_list(s) for s in sols), "]")
    print(f"calls={stats['calls']} tested={stats['tested']}")


def cmd_motif_score(args):
    seqs = [ln.strip() for ln in _read_or_stdin(args.file).splitlines() if ln.strip()]
    l = args.motif_len
    greedy = lab5_motif_score.greedy_motif_search(seqs, l)
    from . import parallel
    if args.jobs > 1:
        # explicit parallel run: full (uncapped) search across K workers
        bf, bf_score = parallel.parallel_brute_force_motif(seqs, l, jobs=args.jobs)
        print("greedy:", " ".join(greedy))
        print(f"brute_force: start_vector={' '.join(map(str, bf))} "
              f"score={bf_score} (jobs={args.jobs}, full search)")
        return
    budget = None if args.exact else args.budget
    try:
        bf, bf_score = lab5_motif_score.brute_force_motif(seqs, l, budget=budget)
    except lab5_motif_score.MaxBudgetExceeded as exc:
        print("greedy:", " ".join(greedy))
        print(f"brute_force: partial (budget={budget}, evaluated={exc.args[0]})  "
              f"  # use --exact for the full search")
        return
    # reaching this point means the whole search space was evaluated
    # (the function raises MaxBudgetExceeded the moment its cap is hit)
    print("greedy:", " ".join(greedy))
    print(f"brute_force: start_vector={' '.join(map(str, bf))} "
          f"score={bf_score}  # full search")


def cmd_motif_search(args):
    seqs = [ln.strip() for ln in _read_or_stdin(args.file).splitlines() if ln.strip()]
    l = args.motif_len
    best, best_d, visited, leaves = lab6_motif_search.median_string_bb(seqs, l)
    print(f"median={best} distance={best_d} visited={visited} leaves={leaves}")


def cmd_reversals(args):
    p = _parse_perm_arg(args.permutation)
    steps = lab7_rearrangements.simple_reversal_sort(p)
    for move, perm in steps:
        print(f"reverse{move} -> {' '.join(map(str, perm))}")
    print(f"steps={len(steps)}")
    n = len(p)
    if n <= 8:
        from . import parallel
        d = (parallel.parallel_bfs_distances(n, jobs=args.jobs)
             if args.jobs > 1
             else lab7_rearrangements.bfs_distances(n))
        print(f"bfs_distance={d[tuple(p)]}")


def cmd_pancake(args):
    p = _parse_perm_arg(args.permutation)
    flips = lab7_rearrangements.pancake_sort(p)
    print(" ".join(str(f) for f in flips))
    print(f"flips={len(flips)}")


def cmd_pipeline(args):
    fasta_text = _read_or_stdin(args.fasta)
    # display-only label: always a bare basename, never an absolute path.
    # Using the basename keeps the CLI report byte-identical to the REPL's
    # report for the same input file, regardless of how the path is passed.
    label = os.path.basename(args.fasta) if args.fasta and args.fasta != "-" else "input.fasta"
    report = pipeline.run_pipeline(
        fasta_text=fasta_text,
        enzyme=args.enzyme,
        cut_offset=args.cut_offset,
        motif_len=args.motif_len,
        window=args.window,
        permutation=args.permutation,
        input_label=label,
    )
    with open("report.txt", "w", encoding="utf-8", newline="\n") as fh:
        fh.write(report)
    print("wrote report.txt")


def _parse_int_list(text: str):
    return [int(x) for x in text.split() if x.strip()]


def _fmt_int_list(xs):
    return "[" + " ".join(map(str, xs)) + "]"


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="toolkit", description="BioToolKit subcommand CLI")
    sub = p.add_subparsers(dest="command", required=True)

    s = sub.add_parser("fasta")
    s.add_argument("file", nargs="?", default="-")
    s.set_defaults(func=cmd_fasta)

    s = sub.add_parser("translate")
    s.add_argument("file", nargs="?", default="-")
    s.add_argument("--mrna", action="store_true")
    s.set_defaults(func=cmd_translate)

    s = sub.add_parser("mutate")
    s.add_argument("orig")
    s.add_argument("mut")
    s.set_defaults(func=cmd_mutate)

    s = sub.add_parser("digest")
    s.add_argument("file", nargs="?", default="-")
    s.add_argument("--enzyme", default="GAATTC")
    s.add_argument("--cut-offset", type=int, default=1)
    s.set_defaults(func=cmd_digest)

    s = sub.add_parser("pdp-brute")
    s.add_argument("distances")
    s.add_argument("--jobs", type=int, default=1,
                   help="run with ProcessPoolExecutor using K workers")
    s.set_defaults(func=cmd_pdp_brute)

    s = sub.add_parser("pdp-bb")
    s.add_argument("distances")
    s.set_defaults(func=cmd_pdp_bb)

    s = sub.add_parser("motif-score")
    s.add_argument("file", nargs="?", default="-")
    s.add_argument("--motif-len", type=int, default=4)
    s.add_argument("--jobs", type=int, default=1,
                   help="run the brute-force motif search with K workers "
                        "(full, uncapped search)")
    s.add_argument("--budget", type=int, default=100000,
                   help="cap start vectors evaluated (default 100000; "
                        "result is labelled 'partial' when the cap is hit)")
    s.add_argument("--exact", action="store_true",
                   help="run the full uncapped search (slow on large inputs)")
    s.set_defaults(func=cmd_motif_score)

    s = sub.add_parser("motif-search")
    s.add_argument("file", nargs="?", default="-")
    s.add_argument("--motif-len", type=int, default=4)
    s.set_defaults(func=cmd_motif_search)

    s = sub.add_parser("reversals")
    s.add_argument("permutation")
    s.add_argument("--jobs", type=int, default=1,
                   help="compute the BFS distance with K workers (n<=8 only)")
    s.set_defaults(func=cmd_reversals)

    s = sub.add_parser("pancake")
    s.add_argument("permutation")
    s.set_defaults(func=cmd_pancake)

    s = sub.add_parser("pipeline")
    s.add_argument("--fasta", required=True)
    s.add_argument("--enzyme", default="GAATTC")
    s.add_argument("--cut-offset", type=int, default=1)
    s.add_argument("--motif-len", type=int, default=4)
    s.add_argument("--window", type=int, default=20)
    s.add_argument("--permutation", default=None)
    s.set_defaults(func=cmd_pipeline)

    return p


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
