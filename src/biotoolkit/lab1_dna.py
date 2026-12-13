"""BioToolKit Lab 1 - DNA basics: complement, GC content, sites, FASTA.

Indexing conventions
--------------------
* All *sequence* characters (e.g. ``seq[i]``) use Python 0-based indexing.
* :func:`find_sites` returns **1-based** biological start positions (the
  coordinate of each match as it would be reported on a linear map).
* :func:`most_gc_rich_window` returns a **0-based** start index.

Edge cases
----------
* Empty sequences: ``complement``/``reverse_complement``/``hydrogen_bonds``
  return ``""``/``""``/``0``.  ``gc_content("")`` raises ``ZeroDivisionError``
  (an empty sequence has no GC content defined).
* Non-ACGT characters: ``complement`` raises ``KeyError`` because only the
  four standard bases are mapped.
* Lowercase FASTA bases: :func:`parse_fasta` accepts them (bases are stored
  exactly as found); callers normalising with ``str.upper`` are encouraged.
"""

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def complement(seq: str) -> str:
    """Return the base-by-base complement of ``seq``.

    Empty input returns ``""``.  A character outside ``ACGT`` raises
    ``KeyError``.
    """
    result = ""
    for c in seq:
        result += COMPLEMENT[c]
    return result


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of ``seq`` (complement then reverse)."""
    compl = complement(seq)
    return compl[::-1]


def gc_content(seq: str) -> float:
    """Return the GC fraction of ``seq`` (0.0-1.0).

    Raises ``ZeroDivisionError`` when ``seq`` is empty.
    """
    count = 0
    for c in seq:
        if c in "CG":
            count += 1
    return count / len(seq)


def hydrogen_bonds(seq: str) -> int:
    """Return the total number of hydrogen bonds (A-T = 2, C-G = 3)."""
    count = 0
    for c in seq:
        if c in "AT":
            count += 2
        else:
            count += 3
    return count


def is_palindromic_site(seq: str) -> bool:
    """Return ``True`` if ``seq`` equals its own reverse complement."""
    return seq == reverse_complement(seq)


def find_sites(seq: str, site: str) -> list:
    """Return the **1-based** start positions where ``site`` occurs in ``seq``.

    The search is exact and overlapping matches are counted.  When ``site`` is
    empty, every position ``1..len(seq)+1`` is returned (a zero-length pattern
    matches everywhere).  When ``site`` is longer than ``seq`` an empty list
    is returned.
    """
    positions = []
    if site:
        for i in range(len(seq)):
            j = 0
            while j < len(site) and i + j < len(seq) and site[j] == seq[i + j]:
                j += 1
            if j == len(site):
                positions.append(i + 1)
    return positions


def most_gc_rich_window(seq: str, w: int) -> tuple:
    """Return ``(start, window, gc)`` for the most GC-rich window of length ``w``.

    Returns
    -------
    (int, str, float)
        * ``start``: **0-based** index of the window (leftmost on ties).
        * ``window``: the substring of length ``w``.
        * ``gc``: GC fraction of that window (0.0-1.0).

    If ``w`` is larger than ``seq`` (or ``w`` is 0) the whole (or empty)
    sequence is treated as the single window.
    """
    if w <= 0 or len(seq) <= w:
        window = seq
        start = 0
    else:
        best_start = 0
        best_gc = -1.0
        best_window = None
        for i in range(len(seq) - w + 1):
            win = seq[i:i + w]
            gc = gc_content(win)
            if gc > best_gc:
                best_start = i
                best_gc = gc
                best_window = win
        start, window = best_start, best_window
    return (start, window, gc_content(window))


def parse_fasta(text: str) -> dict:
    """Parse FASTA text into a ``{name: sequence}`` dictionary.

    * Record names are the text after the leading ``>`` and before the first
      whitespace of the header, or the whole header line stripped if there is
      no whitespace.
    * Sequence lines are concatenated with the header id, and whitespace is
      removed.  Lower-case bases are preserved in the returned strings.
    * Empty lines are ignored; an empty FASTA yields ``{}``.
    """
    records = {}
    name = None
    chunks = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records[name] = "".join(chunks)
                chunks = []
            header = line[1:].strip()
            name = header.split()[0] if header.split() else ""
        else:
            if name is None:
                # Sequence before any header: use an empty name.
                name = ""
            chunks.append(line)
    if name is not None:
        records[name] = "".join(chunks)
    return records


def storage_mb(seq: str) -> float:
    """Return the megabytes (``1024*1024``) needed to store ``seq`` once.

    One base = 1 byte (1 character / 1 base, the standard DNA storage model).
    Empty sequences need ``0.0`` MB.
    """
    return len(seq) / (1024 * 1024)
