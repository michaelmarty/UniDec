"""Command-line entry point for ``python -m unidec``."""

import sys
from unidec.engine import UniDec


def main(*args, **kwargs):
    print("\nRunning Command Line UniDec")
    print("Args:", sys.argv)
    UniDec(*sys.argv)


if __name__ == '__main__':
    main()

