#!/usr/bin/env python3
"""Backward-compatible MitoMine module and executable."""
from mitomine_engine import *

if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, RuntimeError, OSError, KeyError) as error:
        sys.exit(f"ERROR: {error}")
