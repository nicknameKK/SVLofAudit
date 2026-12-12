"""Run this bundled demonstration against the installed svlofaudit CLI."""
from pathlib import Path
import sys

if __name__ == "__main__":
    sys.dont_write_bytecode = True
    here = Path(__file__).resolve().parent
    sys.path.insert(0, str(here.parent))
    from _demo import main

    main(here)
