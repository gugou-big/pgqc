"""Entry point for ``python -m pgqc``.

The console script installed by ``pyproject.toml`` (``pgqc = "pgqc.cli:main"``)
covers a normal install.  This module makes ``python -m pgqc`` work as well,
which is what a user on a cluster without the scripts directory on PATH reaches
for, and what the docs use to check that the package imports at all.
"""

import sys

from .cli import main

if __name__ == "__main__":
    sys.exit(main())
