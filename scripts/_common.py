"""Shared helpers for the scripts (adds the project root to the import path)."""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import json
import argparse

# Windows consoles/files default to an old encoding (cp1252) that cannot print symbols
# like the approx sign or plus-minus. Force UTF-8 so nothing crashes.
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass


def parse_args(description, synthetic=False):
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument("--target", default=None, help="key in config.TARGETS (default: config.DEFAULT_TARGET)")
    if synthetic:
        ap.add_argument("--synthetic", action="store_true",
                        help="use FAKE practice data (never show it on the poster as real)")
    return ap.parse_args()


def save_json(path, obj):
    def conv(o):
        import numpy as np
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(type(o))
    Path(path).write_text(json.dumps(obj, indent=2, default=conv), encoding="utf-8")
    print("saved", path)


def load_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))
