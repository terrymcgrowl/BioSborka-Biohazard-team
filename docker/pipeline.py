"""Docker entry point: same as ``patentgen run`` (see src/patentgen/pipeline.py), with /work/out as the default output.

    docker compose run --rm patentgen /work/data/inputs --bins "usp1_ic50=A: <50; B: 50-1000; C: >=1000"
"""
from __future__ import annotations

import sys

from patentgen.pipeline import main

if __name__ == "__main__":
    args = sys.argv[1:]
    if not any(a == "--out" or a.startswith("--out=") for a in args):
        args += ["--out", "/work/out"]
    sys.exit(main(["run", *args]))
