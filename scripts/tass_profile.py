#!/usr/bin/env python3
"""EXPERIMENTAL -- standalone entry point for bin/tass_profile.py (TASS feature profiles, weight fitting,
TASS Weight Lab). Same commands and options:

    python3 scripts/tass_profile.py extract --json-dir results/alignment --sim-dir results/simulation -o profiles/
    python3 scripts/tass_profile.py fit profiles/*.tass_profile.tsv --sampletype unknown --by-platform -o suggested.json
    python3 scripts/tass_profile.py lab profiles/*.tass_profile.tsv --suggested suggested.json -o tass_weight_lab.html

See docs/tass-profile.md. Needs numpy (and scipy for 'fit'); no other TaxTriage modules.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin"))
from tass_profile import main  # noqa: E402

if __name__ == "__main__":
    main()
