"""BioToolKit interactive REPL, exposed as the ``biotoolkit`` console script
and via ``python -m biotoolkit``.

Commands
--------
* ``help`` / ``help <name>``  - list commands / show a function's docstring
  (``help pipeline`` shows the pipeline options)
* ``ls``                       - list session variables
* ``set <name> = <expr>`` or ``<name> = <expr>`` - assign a session variable
* ``quit`` (or Ctrl-D/EOF)     - exit cleanly
* any registered function name, e.g. ``reverse_complement(seq)``
* ``pipeline --fasta <file> --enzyme <E> --motif-len <L> --window <W>
  [--permutation <P>]`` - run the end-to-end pipeline and write
  ``report.txt``.

Names are resolved through an explicit registry of public functions from the
seven lab modules plus the pipeline function -- arbitrary code is never
evaluated.  Session variables are substituted as arguments into the call.
"""

import os
import shlex

from . import (lab1_dna, lab2_ops, lab3_pdp_brute, lab4_pdp_bb,
               lab5_motif_score, lab6_motif_search, lab7_rearrangements,
               pipeline)
from . import pipeline as pipeline_mod

PROMPT = "biotoolkit> "


def _build_registry():
    """Build the name -> callable registry for the REPL and CLI."""
    reg = {}
    for mod in (lab1_dna, lab2_ops, lab3_pdp_brute, lab4_pdp_bb,
                lab5_motif_score, lab6_motif_search, lab7_rearrangements):
        for name in dir(mod):
            if name.startswith("_"):
                continue
            obj = getattr(mod, name)
            if callable(obj) and getattr(obj, "__module__", None) == mod.__name__:
                reg[name] = obj
    # explicit alias shown in the course material
    reg["pdp_brute"] = lab3_pdp_brute.brute_force_pdp
    return reg


REGISTRY = _build_registry()


class ReplSession:
    """Stateless wrapper around the session variable dictionary."""

    def __init__(self):
        self.vars = {}

    def eval_command(self, line: str):
        """Process one line.  Returns ``None`` to continue, ``False`` to quit,
        or raises nothing unknown (prints an error message and continues)."""
        line = line.strip()
        if not line:
            return None

        if line == "quit":
            return False
        if line == "help":
            self._help()
            return None
        if line.startswith("help "):
            self._help_one(line[5:].strip())
            return None
        if line == "ls":
            names = ", ".join(sorted(self.vars)) or "(none)"
            print(names)
            return None
        if line.startswith("pipeline"):
            self._run_pipeline(line[len("pipeline"):].strip())
            return None
        if line.startswith("set "):
            rest = line[4:].strip()
            self._assign(rest)
            return None
        if "=" in line and not line.startswith("("):
            # ``<name> = <expr>`` form (but not a function call containing '=')
            name, _, expr = line.partition("=")
            name = name.strip()
            expr = expr.strip()
            if name and _is_identifier(name) and " " not in name:
                self._assign(f"{name} = {expr}")
                return None
        # function call (or a bare session variable)
        self._call(line)
        return None

    # -- built-ins ---------------------------------------------------------

    def _help(self):
        builtins = [
            ("help", "list all registered commands and functions"),
            ("help <name>", "show a function's signature and docstring"),
            ("ls", "list session variable names"),
            ("set <name> = <expr>", "evaluate an expression and store it"),
            ("pipeline", "run the end-to-end pipeline and write report.txt"),
            ("quit", "exit the REPL"),
        ]
        print("built-in commands:")
        for name, desc in builtins:
            print(f"  {name:<22} {desc}")
        print("registered functions:")
        for name in sorted(REGISTRY):
            func = REGISTRY[name]
            doc = (func.__doc__ or "").strip().splitlines()[0] if func.__doc__ else ""
            print(f"  {name:<22} {doc}")

    def _help_one(self, name):
        if name == "pipeline":
            self._run_pipeline("--help")
            return
        if name not in REGISTRY:
            print(f"error: unknown command '{name}'. try 'help'.")
            return
        import inspect
        func = REGISTRY[name]
        try:
            sig = inspect.signature(func)
        except (TypeError, ValueError):
            sig = ""
        print(f"{name}{sig}")
        if func.__doc__:
            print(func.__doc__.strip())

    def _run_pipeline(self, rest):
        if rest in ("", "--help", "help"):
            print("usage: pipeline --fasta <file> [--enzyme <SITE>] "
                  "[--motif-len <L>] [--window <W>] [--permutation <P>]")
            print("  runs the six-stage pipeline and writes report.txt")
            return
        tokens = shlex.split(rest) if rest else []
        kwargs = dict(
            enzyme="GAATTC", cut_offset=1, motif_len=4, window=20,
            permutation=None, fasta_text=None,
        )
        i = 0
        while i < len(tokens):
            tok = tokens[i]
            if tok == "--fasta" and i + 1 < len(tokens):
                with open(tokens[i + 1], encoding="utf-8") as fh:
                    kwargs["fasta_text"] = fh.read()
                # display-only label: always a bare basename, never an absolute
                # path; identical to what the CLI command computes.
                kwargs["input_label"] = os.path.basename(tokens[i + 1])
                i += 2
            elif tok == "--enzyme" and i + 1 < len(tokens):
                kwargs["enzyme"] = tokens[i + 1]
                i += 2
            elif tok == "--motif-len" and i + 1 < len(tokens):
                kwargs["motif_len"] = int(tokens[i + 1])
                i += 2
            elif tok == "--window" and i + 1 < len(tokens):
                kwargs["window"] = int(tokens[i + 1])
                i += 2
            elif tok == "--permutation" and i + 1 < len(tokens):
                kwargs["permutation"] = tokens[i + 1]
                i += 2
            else:
                print(f"error: unknown option '{tok}' in pipeline command. try 'help pipeline'.")
                return
        if kwargs["fasta_text"] is None:
            print("error: pipeline requires --fasta <file>")
            return
        report = pipeline_mod.run_pipeline(**kwargs)
        with open("report.txt", "w", encoding="utf-8", newline="\n") as fh:
            fh.write(report)
        print("wrote report.txt")

    def _assign(self, text):
        name, _, expr = text.partition("=")
        name = name.strip()
        expr = expr.strip()
        if not name or not _is_identifier(name):
            print(f"error: invalid assignment '{text}'. try 'help'.")
            return
        try:
            value = self._resolve(expr)
        except Exception as exc:
            print(f"error: {exc}")
            return
        self.vars[name] = value
        print(value)

    def _call(self, line):
        """Handle a function call or bare variable reference.  Returns False
        when the leading token is neither a variable nor a registered
        function, so the caller can emit the standard unknown-command
        message."""
        try:
            name, args_text = _split_call(line)
        except ValueError as exc:
            print(f"error: {exc}")
            return True
        if name not in REGISTRY and name not in self.vars:
            return False
        if name in self.vars and args_text is None:
            # bare variable reference
            print(self.vars[name])
            return True
        args = []
        if args_text:
            for tok in _split_top_level_commas(args_text):
                args.append(self._resolve(tok))
        func = REGISTRY.get(name)
        if func is None:
            print(f"error: unknown command '{name}'. try 'help'.")
            return
        try:
            result = func(*args)
        except Exception as exc:
            print(f"error: {exc}")
            return
        print(result)

    def _resolve(self, expr):
        """Resolve a single argument: a bare session variable, a literal
        int/float/bool/None/str, or a bracketed list literal of the same."""
        expr = expr.strip()
        if expr in self.vars:
            return self.vars[expr]
        if expr.startswith('"') and expr.endswith('"'):
            return expr[1:-1]
        if expr.startswith("'") and expr.endswith("'"):
            return expr[1:-1]
        if expr in ("true", "True"):
            return True
        if expr in ("false", "False"):
            return False
        if expr in ("None",):
            return None
        if expr.startswith("[") and expr.endswith("]"):
            inner = expr[1:-1].strip()
            if not inner:
                return []
            return [self._resolve(t) for t in _split_top_level_commas(inner)]
        try:
            return int(expr)
        except ValueError:
            pass
        try:
            return float(expr)
        except ValueError:
            pass
        # function call with literals only, e.g. gc_content(seq) is handled by
        # _call; allow nested calls of registered functions
        if expr.endswith(")") and not expr.startswith("("):
            call_name, args_text = _split_call(expr)
            if call_name in REGISTRY:
                args = [self._resolve(t) for t in
                        (_split_top_level_commas(args_text) if args_text else [])]
                return REGISTRY[call_name](*args)
        raise ValueError(f"unknown expression '{expr}'")


def _is_identifier(name: str) -> bool:
    return name.isidentifier()


def _split_top_level_commas(text: str):
    parts, depth, cur = [], 0, []
    for ch in text:
        if ch in "[(":
            depth += 1
        elif ch in "])":
            depth -= 1
        if ch == "," and depth == 0:
            parts.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    tail = "".join(cur).strip()
    if tail:
        parts.append(tail)
    return parts


def _split_call(line: str):
    """Split ``name(args)`` into (name, args_text_or_None)."""
    line = line.strip()
    if not line.endswith(")"):
        return line, None
    depth = 0
    cut = None
    for i, ch in enumerate(line):
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth == 0:
                cut = i
                break
    if cut is None:
        raise ValueError(f"unbalanced parentheses in '{line}'")
    name = line[:line.index("(")].strip()
    args = line[line.index("(") + 1:cut]
    if not name or " " in name:
        raise ValueError(f"invalid call '{line}'")
    return name, (args.strip() or None)


def _echo(text: str):
    print(text)


def main():
    session = ReplSession()
    _echo("BioToolKit REPL -- type 'help' for a list of commands, 'quit' to exit.")
    while True:
        try:
            line = input(PROMPT)
        except (EOFError, KeyboardInterrupt):
            print()
            break
        try:
            if session.eval_command(line) is False:
                break
        except Exception as exc:  # never let one line kill the REPL
            print(f"error: {exc}")
    return 0


if __name__ == "__main__":
    import sys
    sys.exit(main())
