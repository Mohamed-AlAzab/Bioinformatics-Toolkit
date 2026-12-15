from ._validate import validate_dna

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def complement(seq: str) -> str:
    seq = validate_dna(seq)
    result = ""
    for c in seq:
        result += COMPLEMENT[c]
    return result


def reverse_complement(seq: str) -> str:
    compl = complement(seq)
    return compl[::-1]


def gc_content(seq: str) -> float:
    seq = validate_dna(seq)
    count = 0
    for c in seq:
        if c in 'CG':
            count += 1
    return count / len(seq)


def hydrogen_bonds(seq: str) -> int:
    seq = validate_dna(seq)
    count = 0
    for c in seq:
        if c in 'AT':
            count += 2
        elif c in 'CG':
            count += 3
    return count


def is_palindromic_site(seq: str) -> bool:
    seq = validate_dna(seq)
    return seq == reverse_complement(seq)


def find_sites(seq: str, site: str) -> list[int]:
    seq = validate_dna(seq)
    site = validate_dna(site)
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
    seq = validate_dna(seq)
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
    return (start, window, gc_content(window) if window else 0.0)


def parse_fasta(text: str) -> dict:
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
                name = ""
            chunks.append(line)
    if name is not None:
        records[name] = "".join(chunks)
    return records


def storage_mb(seq: str) -> float:
    return len(seq) / (1024 * 1024)
