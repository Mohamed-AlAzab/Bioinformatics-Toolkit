"""BioToolKit Lab 2 - transcription, translation, mutations, PCR, digestion.

Indexing conventions
--------------------
* :func:`digest` and friends operate on 0-based Python indices internally; the
  ``cut_offset`` is added to each **0-based** match position of the enzyme
  recognition site, so ``cut_offset=1`` means "cut one base after the start of
  the site".
* :func:`pcr_copies` / :func:`cycles_needed` take integer cycle counts.

Edge cases
----------
* No ``ATG`` start codon: ``translate`` returns ``""``.
* Incomplete trailing codons (``len(dna) % 3 != 0``): the final 1-2 bases are
  ignored.
* :class:`CODON_TABLE` is exhaustive over A/C/G/T triplets.
"""

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def transcribe(dna: str) -> str:
    """Return the RNA transcript of ``dna`` (T -> U)."""
    return dna.replace("T", "U")


def translate(mrna: str) -> str:
    """Translate ``mrna`` (RNA) or DNA into an amino-acid string.

    Translation starts at the first ``ATG``/``AUG`` start codon and stops at
    the first in-frame stop codon (``TAA``/``TAG``/``TGA``).

    * No start codon -> ``""``.
    * An incomplete trailing codon is ignored.

    Note: the course PDF lists ``translate("AUGGCUUUGGGGUAA")`` as ``MAWG``;
    the supplied implementation returns ``MALG`` (``GGG`` -> G, ``GUU`` -> V,
    ``GGG`` -> G).  Confirm with the instructor before changing the table.
    """
    dna = mrna.replace("U", "T")
    start = dna.find("ATG")
    if start == -1:
        return ""  # no start codon
    out = []
    for i in range(start, len(dna) - 2, 3):
        aa = CODON_TABLE[dna[i:i + 3]]
        if aa == "*":
            break
        out.append(aa)
    return "".join(out)


def classify(orig: str, mut: str) -> str:
    """Classify the change between two (same reading-frame) DNA strings.

    Returns one of ``"Frameshift"``, ``"Silent"``, ``"Nonsense"``,
    ``"Missense"``.
    """
    po, pm = translate(orig), translate(mut)
    if len(orig) != len(mut) and (len(mut) - len(orig)) % 3 != 0:
        return "Frameshift"
    if po == pm:
        return "Silent"
    if len(pm) < len(po) and po.startswith(pm):
        return "Nonsense"
    return "Missense"


def pcr_copies(cycles: int, efficiency: float = 1.0) -> float:
    """Return the expected copy number after ``cycles`` PCR rounds."""
    return (1 + efficiency) ** cycles


def cycles_needed(target: float, efficiency: float = 1.0) -> int:
    """Return the smallest number of PCR cycles that reaches ``target`` copies."""
    n = 0
    while pcr_copies(n, efficiency) < target:
        n += 1
    return n


def digest(seq: str, site: str, cut_offset: int = 1) -> list:
    """Cut ``seq`` at every occurrence of ``site`` and return the fragment
    strings (in order, left to right).

    ``cut_offset`` is added to each **0-based** match start to locate the cut
    position.  Zero cuts (site not found) returns ``[seq]`` -- a single undigested
    fragment.
    """
    cuts, start = [], seq.find(site)
    while start != -1:
        cuts.append(start + cut_offset)
        start = seq.find(site, start + 1)
    pieces, prev = [], 0
    for c in cuts + [len(seq)]:
        pieces.append(seq[prev:c])
        prev = c
    return pieces


def copy_sequential(s: str, n: int) -> tuple:
    """Return ``(pool, ops)``: ``2 ** n`` copies made one at a time."""
    return [s for _ in range(2 ** n)], 2 ** n


def copy_doubling(s: str, n: int) -> tuple:
    """Return ``(pool, ops)``: ``2 ** n`` copies made in ``n`` doubling rounds."""
    pool = [s]
    for _ in range(n):
        pool = pool + pool
    return pool, n
