#!/usr/bin/env python
"""BioToolkit visualisation GUI (Bonus B).

Tkinter + ``tkinter.Canvas`` only; no other GUI toolkit.  Displays four
views computed by the shared core functions (so results are consistent with
the CLI and REPL for identical inputs):

* a to-scale restriction map (Sites via ``lab1_dna.find_sites``, fragments
  via ``lab2_ops.digest``)
* a sliding-window GC plot (``lab1_dna.gc_content`` over each window)
* a motif logo (per-column profile via ``lab5_motif_score.profile``)
* a permutation diagram (reversal moves from ``lab7_rearrangements`

Usage:

    python biotoolkit_gui.py [--fasta data/example.fasta] [--enzyme GAATTC]

Run with ``PYTHONPATH=src`` from the repository root, or after
``pip install -e .``.  GUI functions must use the shared core functions and
produce results consistent with the CLI and REPL for identical inputs.
"""

import argparse
import os
import sys
import tkinter as tk
from tkinter import ttk

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

from biotoolkit import lab1_dna, lab2_ops, lab5_motif_score, lab7_rearrangements


# ---------------------------------------------------------------------------
# canvas drawing helpers (all pixel computations are pure canvas primitives)
# ---------------------------------------------------------------------------

def draw_restriction_map(canvas, seq, enzyme, cut_offset=1):
    """Draw a to-scale restriction map: the sequence as a bar, enzyme sites as
    red ticks (positions from ``lab1_dna.find_sites``, 1-based), and fragment
    lengths (from ``lab2_ops.digest``) below the bar.  Scale: 4 px per base,
    capped so the canvas fits (the cap value is shown in the title)."""
    canvas.delete("all")
    sites = lab1_dna.find_sites(seq, enzyme)
    frags = lab2_ops.digest(seq, enzyme, cut_offset)
    frag_lens = [len(f) for f in frags]

    px_per_bp = 4.0
    width = len(seq) * px_per_bp
    if width > 720:
        px_per_bp = 720.0 / len(seq)
        width = 720.0
    title = (f"restriction map  (to scale: {px_per_bp:.2f} px/base)"
             if px_per_bp == 4.0 else
             f"restriction map  (compressed: {px_per_bp:.2f} px/base)")
    canvas.create_text(10, 10, anchor="w", text=title, font=("Helvetica", 10, "bold"))

    bar_y = 60
    canvas.create_rectangle(20, bar_y, 20 + width, bar_y + 18,
                            fill="#3b6ea5", outline="#1a3a5c")
    # site ticks
    for pos in sites:  # 1-based
        x = 20 + (pos - 1) * px_per_bp
        canvas.create_line(x, bar_y - 6, x, bar_y + 8, fill="#c00000", width=2)
        canvas.create_text(x, bar_y - 14, text=str(pos), fill="#c00000")
    # labels
    canvas.create_text(20, bar_y + 30, anchor="w", text=f"{len(seq)} bp")
    canvas.create_text(
        20, bar_y + 46, anchor="w",
        text=f"fragments: {', '.join(map(str, frag_lens))} bp  (n={len(frag_lens)})")


def draw_gc_plot(canvas, seq, window=20):
    """Draw a sliding-window GC plot.  One bar per window position
    (0-based), height proportional to the window GC fraction from
    ``lab1_dna.gc_content``."""
    canvas.delete("all")
    if window > len(seq):
        window = len(seq) or 1
    w = window
    n = len(seq) - w + 1
    canvas.create_text(10, 10, anchor="w",
                       text=f"sliding-window GC plot  (window={w})",
                       font=("Helvetica", 10, "bold"))
    max_x, plot_h = (100 + n * 6), 120
    canvas.create_line(10, 170, max_x, 170, fill="#333")
    for i in range(n):
        gc = lab1_dna.gc_content(seq[i:i + w])
        h = gc * (plot_h - 10)
        x0 = 10 + i * 6
        canvas.create_rectangle(x0, 170 - h, x0 + 4, 170,
                                fill="#2e8b57", outline="")
    # axes labels
    for frac in (0.0, 0.5, 1.0):
        y = 170 - frac * (plot_h - 10)
        canvas.create_text(6, y, anchor="e", text=f"{frac:.1f}")


def draw_motif_logo(canvas, motifs):
    """Draw a motif logo from a list of motif strings: per-column profile bars
    (heights proportional to each base's count, stacked A/C/G/T) from
    ``lab5_motif_score.profile``."""
    canvas.delete("all")
    if not motifs or not motifs[0]:
        canvas.create_text(10, 10, anchor="w", text="no motifs to display")
        return
    p = lab5_motif_score.profile(list(motifs))
    l = len(motifs[0])
    canvas.create_text(10, 10, anchor="w",
                       text=f"motif logo  (n={len(motifs)}, l={l})",
                       font=("Helvetica", 10, "bold"))
    col_w, plot_h = 14, 120
    for i in range(l):
        x0 = 30 + i * col_w
        y = 170
        for base in ("A", "C", "G", "T"):
            count = p[base][i]
            if count == 0:
                continue
            h = count * (plot_h - 10) / l
            y -= h
            color = {"A": "#c00000", "C": "#2e8b57", "G": "#e0a000", "T": "#3b6ea5"}[base]
            canvas.create_rectangle(x0, y, x0 + col_w - 2, y + h,
                                    fill=color, outline="white")
        canvas.create_text(x0 + (col_w - 2) // 2, 180, text=str(i + 1))


def draw_permutation(canvas, perm):
    """Draw a permutation diagram: points (i, perm[i]) connected by a line for
    each simple-reversal-sort move from ``lab7_rearrangements.
    simple_reversal_sort``.  The final identity is shown solid."""
    canvas.delete("all")
    n = len(perm)
    canvas.create_text(10, 10, anchor="w",
                       text=f"permutation diagram   {perm}",
                       font=("Helvetica", 10, "bold"))
    x0, x1, y0, y1 = 60, 60 + 16 * n, 180, 30

    def pt(i):  # i is 1-based position, value perm[i-1]
        return (x0 + i / n * (x1 - x0), y1 + (n - perm[i - 1]) / n * (y1 - y0))

    canvas.create_line(x0, y1, x1, y1, fill="#333")
    canvas.create_line(x0, y1, x0, y0, fill="#333")
    steps = lab7_rearrangements.simple_reversal_sort(tuple(perm))
    perms = [tuple(perm)] + [s[1] for s in steps]
    n_perms = len(perms)
    for idx, p in enumerate(perms):
        pts = [pt(i + 1) for i in range(n)]
        for a, b in zip(pts[:-1], pts[1:]):
            canvas.create_line(a[0], a[1], b[0], b[1],
                               fill="#999" if idx < n_perms - 1 else "#c00000",
                               width=1 if idx < n_perms - 1 else 2)
        for x, y in pts:
            canvas.create_oval(x - 3, y - 3, x + 3, y + 3,
                               fill="#333" if idx < n_perms - 1 else "#c00000")
    canvas.create_text(x0, y1 + 14, anchor="w",
                       text=f"{len(steps)} reversal moves (identity shown solid)")


# ---------------------------------------------------------------------------
# application
# ---------------------------------------------------------------------------

def _resolve_data(path):
    if path and os.path.exists(path):
        return path
    default = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "data", "example.fasta")
    return default if os.path.exists(default) else path


class BioToolkitGUI:
    def __init__(self, root, fasta_path, enzyme="GAATTC", window=20):
        self.root = root
        root.title("BioToolkit visualisation (Bonus B)")
        records = lab1_dna.parse_fasta(self._read(fasta_path))
        self.names = list(records)
        self.records = records
        self.seq = records[self.names[0]] if records else ""
        self.enzyme = enzyme
        self.window = window
        self.motifs = lab5_motif_score.greedy_motif_search(
            list(records.values())[:3], min(4, len(self.seq)) if self.seq else 4
        ) if self.seq else []
        self.perm = (6, 1, 2, 3, 4, 5)
        self.canvas = tk.Canvas(root, width=780, height=220, bg="white")
        self.canvas.pack(fill="x", padx=8, pady=4)
        self._build_controls()
        self.view = "map"
        self._redraw()

    @staticmethod
    def _read(path):
        with open(path, encoding="utf-8") as fh:
            return fh.read()

    def _build_controls(self):
        top = ttk.Frame(self.root)
        top.pack(fill="x", padx=8, pady=4)
        ttk.Label(top, text="sequence:").pack(side="left")
        self.name_var = tk.StringVar(value=self.names[0] if self.names else "")
        names = self.names or [""]
        seq_box = ttk.Combobox(top, textvariable=self.name_var,
                               values=names, state="readonly", width=14)
        seq_box.pack(side="left", padx=2)
        seq_box.bind("<<ComboboxSelected>>", lambda e: self._select_seq())

        ttk.Label(top, text="enzyme:").pack(side="left", padx=(12, 0))
        self.enzyme_var = tk.StringVar(value=self.enzyme)
        ttk.Entry(top, textvariable=self.enzyme_var, width=10).pack(side="left", padx=2)

        ttk.Label(top, text="window:").pack(side="left", padx=(12, 0))
        self.window_var = tk.IntVar(value=self.window)
        ttk.Spinbox(top, from_=5, to=60, textvariable=self.window_var,
                    width=4).pack(side="left", padx=2)
        self.window_var.trace_add("write", lambda *a: self._redraw())

        ttk.Button(top, text="Update", command=self._redraw).pack(side="left", padx=8)

        bottom = ttk.Frame(self.root)
        bottom.pack(fill="x", padx=8, pady=4)
        self.view_var = tk.StringVar(value="map")
        for view, label in (("map", "Restriction map"),
                            ("gc", "Sliding-window GC"),
                            ("logo", "Motif logo"),
                            ("perm", "Permutation")):
            ttk.Radiobutton(bottom, text=label, value=view,
                            variable=self.view_var,
                            command=lambda v=view: self._set_view(v)
                            ).pack(side="left", padx=4)

    def _select_seq(self):
        if self.name_var.get() in self.records:
            self.seq = self.records[self.name_var.get()]
            self._redraw()

    def _set_view(self, view):
        self.view = view
        self._redraw()

    def _redraw(self):
        if self.view == "map":
            draw_restriction_map(self.canvas, self.seq, self.enzyme_var.get())
        elif self.view == "gc":
            draw_gc_plot(self.canvas, self.seq, self.window_var.get())
        elif self.view == "logo":
            draw_motif_logo(self.canvas, self.motifs)
        else:
            draw_permutation(self.canvas, self.perm)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--fasta", default=None, help="FASTA input file")
    parser.add_argument("--enzyme", default="GAATTC", help="recognition site")
    parser.add_argument("--window", type=int, default=20, help="GC window size")
    args = parser.parse_args()
    fasta = _resolve_data(args.fasta)
    root = tk.Tk()
    BioToolkitGUI(root, fasta, enzyme=args.enzyme, window=args.window)
    root.mainloop()


if __name__ == "__main__":
    main()
