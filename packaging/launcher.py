"""Entry script for the stand-alone executable: opens the explorer, or runs a command if one is given."""
import sys

from microfract.cli import main

if __name__ == "__main__":
    main(sys.argv[1:] or ["gui"])
