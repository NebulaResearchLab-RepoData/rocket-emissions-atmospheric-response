"""Reproduce the CAS 590 completion notebooks in order without rewriting notebook sources."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
from time import perf_counter

import nbformat
from nbclient import NotebookClient


def main() -> None:
    """Run each requested notebook in a clean kernel and stop at its first error."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=int, default=8, choices=range(7, 14), help="First notebook (default: 8)")
    parser.add_argument("--end", type=int, default=13, choices=range(7, 14), help="Last notebook (default: 13)")
    args = parser.parse_args()
    if args.start > args.end:
        parser.error("--start must be no greater than --end")
    root = Path(__file__).resolve().parents[1]
    os.environ.setdefault("MPLBACKEND", "Agg")
    for number in range(args.start, args.end + 1):
        paths = list((root / "notebooks").glob(f"{number:02d}_*.ipynb"))
        if len(paths) != 1:
            raise RuntimeError(f"Expected one Notebook {number:02d}, found {len(paths)}")
        path = paths[0]
        print(f"RUN  {path.name}", flush=True)
        start = perf_counter()
        notebook = nbformat.read(path, as_version=4)
        nbformat.validate(notebook)
        NotebookClient(
            notebook, kernel_name=notebook.metadata.kernelspec.name,
            timeout=360 if number in (7, 11) else 120,
            resources={"metadata": {"path": str(path.parent)}},
        ).execute()
        print(f"PASS {path.name} ({perf_counter() - start:.1f} s)", flush=True)
    # Lexicon: the notebooks write result artifacts; executed cells stay in memory.


if __name__ == "__main__":
    main()
