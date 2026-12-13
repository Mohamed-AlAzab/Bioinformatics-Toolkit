"""Enable ``python -m biotoolkit`` to launch the interactive REPL."""

import sys

from . import repl

if __name__ == "__main__":
    sys.exit(repl.main())
