#!/usr/bin/env python3
"""Run the bounded proof-component checks without modifying reference reports.

The mathematical verification programs are copied to temporary directories.
Fresh JSON reports, logs and a run summary are written to build/verification/.
These programs check finite proof components, not the full decoding reduction.
"""

from __future__ import annotations

import argparse
from importlib.metadata import PackageNotFoundError, version
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import time


ROOT = Path(__file__).resolve().parents[1]
PROGRAMS = (
    ("low-dimensional", "verify_fixed_k_algebra", "status", "all assertions passed"),
    ("low-dimensional", "verify_fixed_k_geometry", "all_checks_passed", True),
    ("qc-ideal", "verify_module_geometry", "status", "passed"),
    ("extensions", "verify_fourier_sketch", "all_checks_passed", True),
    ("extensions", "verify_interpolation_optimality", "status", "all assertions passed"),
    ("extensions", "verify_partial_interpolation", "status", "passed"),
    ("extensions", "verify_nonfree_modules", "status", "all finite assertions passed"),
)


def decode_output(value: str | bytes | None) -> str:
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    return value or ""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--suite", choices=("all", "low-dimensional", "qc-ideal", "extensions"), default="all",
        help="verification suite to run (default: all)",
    )
    args = parser.parse_args()
    try:
        numpy_version = version("numpy")
    except PackageNotFoundError:
        parser.error("NumPy is missing. Install the repository requirements first.")

    output = ROOT / "build" / "verification"
    output.mkdir(parents=True, exist_ok=True)
    summary = {
        "scope": "Finite proof-component checks only; no full reduction is implemented.",
        "suite": args.suite,
        "python_version": platform.python_version(),
        "numpy_version": numpy_version,
        "programs": [],
    }
    started = time.perf_counter()

    for suite, name, status_key, expected_status in PROGRAMS:
        if args.suite != "all" and args.suite != suite:
            continue
        source = ROOT / "verification" / suite / (name + ".py")
        target_dir = output / suite
        target_dir.mkdir(parents=True, exist_ok=True)
        report_target = target_dir / (name + ".json")
        log_target = target_dir / (name + ".log")
        if report_target.exists():
            report_target.unlink()
        record = {
            "script": source.relative_to(ROOT).as_posix(),
            "suite": suite,
            "status": "failed",
            "log": log_target.relative_to(ROOT).as_posix(),
        }
        case_started = time.perf_counter()
        print(f"Running {suite}/{name}.py", flush=True)

        with tempfile.TemporaryDirectory(prefix="ranksdp-verify-") as temporary:
            work = Path(temporary)
            copied_script = work / source.name
            shutil.copyfile(source, copied_script)
            environment = os.environ.copy()
            # All component verifiers use assertions. Never disable them.
            environment["PYTHONOPTIMIZE"] = "0"
            environment["PYTHONHASHSEED"] = "0"
            try:
                completed = subprocess.run(
                    [sys.executable, "-B", str(copied_script)],
                    cwd=work, env=environment, capture_output=True, text=True,
                    timeout=600, check=False,
                )
                log_text = completed.stdout + completed.stderr
                record["return_code"] = completed.returncode
                generated = copied_script.with_suffix(".json")
                if completed.returncode != 0:
                    record["error"] = "The verification program returned a nonzero exit code."
                elif not generated.is_file():
                    record["error"] = "The verification program did not produce its report."
                else:
                    report = json.loads(generated.read_text(encoding="utf-8"))
                    if report.get(status_key) != expected_status:
                        record["error"] = "The generated report does not indicate success."
                    else:
                        shutil.copyfile(generated, report_target)
                        record["report"] = report_target.relative_to(ROOT).as_posix()
                        record["status"] = "passed"
            except subprocess.TimeoutExpired as exc:
                log_text = decode_output(exc.stdout) + decode_output(exc.stderr)
                record["error"] = "The verification program exceeded the 600-second limit."
            except (OSError, ValueError) as exc:
                log_text = str(exc)
                record["error"] = "The verification program or its JSON report could not be processed."
            # Temporary paths are implementation details, not report identities.
            log_target.write_text(log_text.replace(str(work), "<temporary-workdir>"), encoding="utf-8")

        record["elapsed_seconds"] = round(time.perf_counter() - case_started, 3)
        summary["programs"].append(record)
        print(f"  {record['status'].upper()} ({record['elapsed_seconds']:.3f}s)", flush=True)
        if "error" in record:
            print(f"  {record['error']} See {record['log']}.", file=sys.stderr)

    summary["elapsed_seconds"] = round(time.perf_counter() - started, 3)
    summary["all_checks_passed"] = all(item["status"] == "passed" for item in summary["programs"])
    summary_path = output / "run-summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Summary: {summary_path.relative_to(ROOT).as_posix()}")
    print("Tracked reference reports were not modified.")
    return 0 if summary["all_checks_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
