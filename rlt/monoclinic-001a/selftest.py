#!/usr/bin/env python3
"""Negative controls for run_baseline.py. Each control damages a throwaway copy
and requires the harness to report the intended non-PASS status.

Usage: selftest.py CHECKOUT PYTHON SCRATCH OUTPUT.json
CHECKOUT and PYTHON are WORK/checkout and WORK/venv/bin/python of a finished run.
Exit 0 if every control behaves as intended, 1 otherwise.
"""
import json, os, shutil, sys
from pathlib import Path
sys.dont_write_bytecode = True
import run_baseline as rb

# abspath, not resolve: following the venv symlink would leave the venv.
checkout, python, scratch, output = (os.path.abspath(p) for p in sys.argv[1:5])
checkout, scratch, output = Path(checkout), Path(scratch), Path(output)
scratch.mkdir(parents=True)
records = []


def control(name, expected, damage, action):
    tree = scratch / name
    shutil.copytree(checkout, tree, ignore=shutil.ignore_patterns(".git"))
    damage(tree)
    run = rb.Run(tree, python, scratch / (name + "-results"), scratch / (name + "-tmp"))
    rec = action(run)
    records.append(dict(control=name, expected=expected, observed=rec["status"],
                        exit_code=rec.get("exit_code"), reason=rec.get("reason"),
                        ok=rec["status"] == expected))
    print(name, "expected", expected, "observed", rec["status"])
    shutil.rmtree(tree)


def prepend(path, text):
    path.write_text(text + path.read_text())


FIBRE = "verification/atlas/assessor_fibre.py"
control("undamaged-manifest", "PASS", lambda t: None, rb.run_manifest)
control("undamaged-fibre", "PASS", lambda t: None, lambda r: rb.run_group(r, "fibre", 300))
control("one-byte-appended", "FAIL", lambda t: (t / "paper/Monoclinic.tex").open("ab").write(b"\n"), rb.run_manifest)
control("file-removed", "FAIL", lambda t: (t / "research/laws44.tsv").unlink(), rb.run_manifest)
control("failing-assertion", "FAIL", lambda t: prepend(t / FIBRE, "assert False\n"),
        lambda r: rb.run_group(r, "fibre", 300))
control("nonzero-driver-exit", "FAIL",
        lambda t: prepend(t / "verification/check.py", "raise SystemExit(7)\n"),
        lambda r: rb.run_group(r, "check", 300))
control("hung-calculation", "TIMEOUT", lambda t: prepend(t / FIBRE, "import time; time.sleep(600)\n"),
        lambda r: rb.run_group(r, "fibre", 5))
control("silently-skipped-command", "FAIL",
        lambda t: (t / "scripts/replay.py").write_text((t / "scripts/replay.py").read_text().replace(
            'jobs["K"] += [("K","trial.py"),("K","division.py")]', 'jobs["K"] = [("atlas","assessor_fibre.py")]')),
        lambda r: rb.run_group(r, "K", 300))
good = all(r["ok"] for r in records)
output.write_text(json.dumps(dict(schema="rlt-monoclinic-001a-selftest/1", all_ok=good, controls=records), indent=1) + "\n")
sys.exit(0 if good else 1)
