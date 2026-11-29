"""
run_all.py  -  run the whole project in order.

  python run_all.py --synthetic     test everything offline with FAKE practice data
  python run_all.py                 real run (needs internet for the TESS download)
  python run_all.py --archive       also fetch parameters from the NASA Exoplanet Archive first
  python run_all.py --target wasp121

Each step is a separate script in scripts/ and can also be run on its own.
"""

import argparse
import subprocess
import sys
from pathlib import Path



ROOT = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--synthetic", action="store_true", help="use FAKE practice data instead of downloading TESS data")
ap.add_argument("--archive", action="store_true", help="also run 00_fetch_archive_params.py (needs internet + astroquery)")
ap.add_argument("--target", default=None)
args = ap.parse_args()

tgt = ["--target", args.target] if args.target else []
syn = ["--synthetic"] if args.synthetic else []
steps = []
if args.archive:
    steps.append(("00_fetch_archive_params.py", tgt))
steps += [
    ("01_energy_tests.py", tgt),
    ("02_validate_lightcurve.py", tgt),
    ("03_get_tess_data.py", tgt + syn),
    ("04_fit_tess.py", tgt + syn),
    ("05_ttv_demo.py", []),
    ("06_make_schematics.py", []),
    ("07_summary_and_qr.py", tgt + syn),
]
for name, extra in steps:
    print(f"\n{'=' * 70}\n  {name}\n{'=' * 70}", flush=True)
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / name)] + extra, cwd=ROOT / "scripts")
    if r.returncode != 0:
        sys.exit(f"\nStopped: {name} failed (see the message above).")
print("\nDone. Figures are in figures/, numbers in results/, tables in results/part_J_tables_*.md")
print("Live display for the poster table:  python scripts/08_live_display.py")
