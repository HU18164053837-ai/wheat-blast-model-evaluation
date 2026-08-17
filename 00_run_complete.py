"""Run the complete analytical workflow and verify the saved audit outputs.

This repository entry point intentionally handles scientific analyses only.
Manuscript assembly and submission packaging are maintained outside GitHub.
"""

from pathlib import Path
import csv
import os
import shutil
import subprocess


ROOT = Path(__file__).resolve().parent


def find_rscript() -> str:
    configured = os.environ.get("RSCRIPT")
    candidates = [configured, shutil.which("Rscript")]
    if os.name == "nt":
        candidates.extend(
            [
                r"C:\Program Files\R\R-4.4.1\bin\Rscript.exe",
                r"C:\Program Files\R\R-4.4.3\bin\Rscript.exe",
            ]
        )
    for candidate in candidates:
        if candidate and Path(candidate).exists():
            return str(Path(candidate))
    raise SystemExit(
        "Rscript was not found. Add it to PATH or set the RSCRIPT environment variable."
    )


def require_all_pass(relative_path: str) -> None:
    path = ROOT / relative_path
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    failures = [row for row in rows if row.get("status") != "PASS"]
    if not rows or failures:
        raise SystemExit(f"Audit failed: {relative_path} ({len(failures)} failed checks)")
    print(f"Verified {relative_path}: {len(rows)}/{len(rows)} PASS")


subprocess.run(
    [find_rscript(), "--encoding=UTF-8", "00_run_all.R"],
    cwd=ROOT,
    check=True,
)

for audit_file in (
    "results/main/35_independent_audit.csv",
    "results/main/57_extension_independent_audit.csv",
    "results/main/58_emerson_revision_independent_audit.csv",
    "results/bolivia/07_bolivia_stress_test_audit.csv",
    "results/bolivia/11_bolivia_independent_audit.csv",
):
    require_all_pass(audit_file)

print("Complete analytical workflow and all listed audits passed.")
