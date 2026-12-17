#!/usr/bin/env python3
"""Compile the standalone manuscripts without overwriting their saved PDFs."""
from __future__ import annotations

import argparse
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
PAPERS = {
    "low-dimensional": "RSD_Low_Dimensional_Search_to_Decision",
    "qc-ideal": "RSD_QC_Ideal_Search_to_Decision",
    "extensions": "RSD_Extensions_and_Cost_Improvements",
}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paper", choices=["all", *PAPERS], default="all")
    parser.add_argument("--engine", default="pdflatex", help="PDFLaTeX executable or path")
    parser.add_argument("--engine-arg", action="append", default=[],
                        help="Extra engine argument; repeat as --engine-arg=VALUE")
    args = parser.parse_args()
    engine = shutil.which(args.engine)
    if engine is None:
        parser.error("PDFLaTeX was not found. Install TeX Live or MiKTeX, or pass --engine.")
    selected = PAPERS if args.paper == "all" else {args.paper: PAPERS[args.paper]}
    for key, name in selected.items():
        destination = ROOT / "build" / "papers" / key
        destination.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / "papers" / key / (name + ".tex"), destination / (name + ".tex"))
        shutil.copyfile(ROOT / "tex" / "llncs.cls", destination / "llncs.cls")
        command = [engine, *args.engine_arg, "-interaction=nonstopmode", "-halt-on-error",
                   "-file-line-error", "-no-shell-escape", name + ".tex"]
        print(f"Building {key}", flush=True)
        for run in (1, 2):
            completed = subprocess.run(command, cwd=destination, capture_output=True,
                                       text=True, errors="replace", check=False)
            log = destination / f"compile_{run}.txt"
            log.write_text(completed.stdout + completed.stderr, encoding="utf-8")
            if completed.returncode:
                print(f"Build failed. See {log.relative_to(ROOT)}", file=sys.stderr)
                print(completed.stdout[-5000:], file=sys.stderr)
                return completed.returncode
        final_log = (destination / (name + ".log")).read_text(encoding="utf-8", errors="replace")
        if "There were undefined references" in final_log or "multiply defined" in final_log:
            print(f"Unresolved cross-references in {key}; see its build log.", file=sys.stderr)
            return 1
        print(f"Built {(destination / (name + '.pdf')).relative_to(ROOT)}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
