from ._validate import validate_dna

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

# DNA -> RNA
def transcribe(dna: str) -> str:
    dna = validate_dna(dna)
    return dna.replace("T", "U")

# RNA -> Protein
def translate(mrna: str) -> str:
    dna = validate_dna(mrna.replace("U", "T"))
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
    orig, mut = validate_dna(orig), validate_dna(mut)
    if len(orig) != len(mut) and (len(mut) - len(orig)) % 3 != 0:
        return "Frameshift"
    po, pm = translate(orig), translate(mut)
    if po == pm:
        return "Silent"
    if len(pm) < len(po) and po.startswith(pm):
        return "Nonsense"
    return "Missense"

def pcr_copies(cycles: int, efficiency: float = 1.0) -> float:
    if cycles < 0:
        raise ValueError("Cycles cannot be negative")

    if not 0 <= efficiency <= 1:
        raise ValueError("Efficiency must be between 0 and 1")
    return (1 + efficiency) ** cycles

def cycles_needed(target: float, efficiency: float = 1.0) -> int:
    if target <= 0:
        raise ValueError("Target must be positive")

    if not 0 <= efficiency <= 1:
        raise ValueError("Efficiency must be between 0 and 1")

    if efficiency == 0 and target > 1:
        raise ValueError("Target cannot be reached")
    n = 0
    while pcr_copies(n, efficiency) < target:
        n += 1
        if n > 10_000:
            raise ValueError("Target copy number too large to reach in a realistic number of cycles")
    return n

def digest(seq: str, site: str, cut_offset: int = 1) -> list:
    seq = validate_dna(seq)
    site = validate_dna(site)

    if not site:
        raise ValueError("Restriction site cannot be empty")

    if not 0 <= cut_offset <= len(site):
        raise ValueError("Invalid cut offset")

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
    if n < 0:
        raise ValueError("Number of cycles cannot be negative")
    # 2^n copy operations
    return [s for _ in range(2 ** n)], 2 ** n

def copy_doubling(s: str, n: int) -> tuple:
    if n < 0:
        raise ValueError("Number of rounds cannot be negative")
    # n rounds
    pool = [s]
    for _ in range(n):
        pool = pool + pool
    return pool, n