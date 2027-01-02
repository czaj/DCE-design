"""``python -m dcedesign spec.json outfolder [Name value ...]``: see cli.py.

``python -m dcedesign selftest [quick]`` checks the installation: see selftest.py.
"""
import sys

from .cli import main

if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1].lower() == "selftest":
        from .selftest import main as selftest_main

        sys.exit(selftest_main(sys.argv[2:]))
    sys.exit(main())
