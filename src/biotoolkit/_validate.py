"""Input validation shared by the lab modules.

The source of truth for installed builds.  ``src/util/validate_dna.py`` is
the development-layout twin used when running straight from the repository
root (repo root on ``sys.path``); keep the two in sync.  The package itself
must not import ``src.*`` because the installable wheel only contains
``src/biotoolkit`` (see ``pyproject.toml``).
"""


def validate_dna(seq):
    if not isinstance(seq, str):
        raise TypeError("DNA sequence must be a string")
    seq = seq.upper()
    for c in seq:
        if c not in "ATGC":
            raise ValueError(f"Invalid DNA character {c!r}: expected A, T, G or C")
    return seq


def validate_rna(seq):
    if not isinstance(seq, str):
        raise TypeError("RNA sequence must be a string")
    seq = seq.upper()
    for c in seq:
        if c not in "AUGC":
            raise ValueError(f"Invalid RNA character {c!r}: expected A, U, G or C")
    return seq
