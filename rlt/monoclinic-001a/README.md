# RLT-MONOCLINIC-001A: independent pre-Lean baseline

Bounded computational replay of John A. Evans, *Universal Deformations of Incompressible Monoclinic Solids*, at upstream commit `ad1b2a08ae97b99386fe137b9d7bff0e97853fe7`. Scope is registered in [RLT-MONOCLINIC-001.md](../../RLT-MONOCLINIC-001.md). Outcomes are in [REPORT.md](REPORT.md).

**What a PASS means.** A finite program exited successfully in this environment. The classification theorem, the three Appendix L questions and any physical claim stay exactly as open as upstream states them.

## Contents

| File | Role |
| --- | --- |
| `run_baseline.py` | Acceptance harness, standard library only |
| `selftest.py` | Negative controls: damaged copies must be reported as FAIL or TIMEOUT |
| `REPORT.md` | Concise baseline report |
| `results/results.json` | Machine-readable record: host, versions, every check, 55 register rows, discrepancies |
| `results/results.tsv`, `results/register_rows.tsv` | Flat views of the same record |
| `results/logs/` | Raw output of every command |
| `results/replays/`, `results/make-replay/` | Reproduced transcripts: per-group run, and verbatim `make replay` |
| `results/selftest.json` | Negative-control outcomes |
| `results/pip-freeze.txt` | Installed package versions, including transitive ones |
| `EVIDENCE_SHA256SUMS` | Evidence manifest for this directory |
| `HANDOFF-001B.md` | Specification for the next assignment |

## Method

1. Clone the pinned commit into a new directory outside this repository. The fork head contains extra documents, so it is never the tree under test.
2. Check Python 3.12, GNU Make, free disk and free memory.
3. Run the upstream manifest check first, before installing packages or generating any file.
4. Install the pinned `requirements.txt` into a private virtual environment.
5. Run `make review` verbatim, then each of its commands separately.
6. Run the 24 groups one at a time through the upstream `scripts/replay.py`, with a time limit and resource accounting for each.
7. Run `make replay` verbatim as a second, independent execution.
8. Repeat the manifest check and record every change in the checkout.

Upstream sources and acceptance criteria are used as they are. Transcript comparison is an additional observation: elapsed times are masked and the remaining text is compared with the upstream transcript. A textual difference is listed as a discrepancy and leaves the status as it was.

## Statuses

| Status | Criterion |
| --- | --- |
| PASS | Exit code 0. For a replay group, also one recorded `Exit 0` for each command in the upstream run register |
| FAIL | Nonzero exit, or a missing or incomplete transcript |
| TIMEOUT | Time limit reached and the process group was killed |
| UNSUPPORTED | Toolchain outside the stated requirements, such as a Python other than 3.12 |
| BLOCKED | A prerequisite was missing or did not pass, such as the manifest, a package or `g++` |
| NOT_RUN | Deselected by the caller |

Harness exit codes: `0` all PASS, `1` any FAIL, `2` usage or internal error, `3` incomplete without a FAIL.

## Exact VPS replay instructions

Written for a fresh Ubuntu 24.04 VPS with 2 or more cores, 4 GB of memory and 3 GB of free disk. Only the first line needs root. If the host already has Python 3.12 with `venv`, GNU Make, Git and a C++17 `g++`, skip it.

```sh
sudo apt-get update && sudo apt-get install -y git make g++ python3.12 python3.12-venv

git clone --branch rlt-monoclinic-001a \
  https://github.com/thinkthoughts/Incompressible_Monoclinic_Classification_PreLean.git ~/monoclinic-fork
cd ~/monoclinic-fork/rlt/monoclinic-001a

# 1. Check the published evidence.
sha256sum -c --quiet EVIDENCE_SHA256SUMS && echo evidence intact

# 2. Full baseline, 15 to 25 minutes, safe against a dropped SSH session.
nohup python3.12 run_baseline.py --work ~/monoclinic-001a-work > ~/monoclinic-001a.log 2>&1 &
wait $!; echo "acceptance exit code $?"

# 3. Negative controls, about 15 seconds.
python3.12 selftest.py ~/monoclinic-001a-work/checkout \
  ~/monoclinic-001a-work/venv/bin/python ~/monoclinic-001a-selftest ~/monoclinic-001a-selftest.json
```

Results appear in `~/monoclinic-001a-work/results/`. `--work` must be a new directory on every run. Use a full clone as shown: a `--depth 1` clone lacks the pinned commit, and the harness then stops with exit code `2`. To fetch the pinned commit straight from upstream, add `--repo https://github.com/johndtuesday/Incompressible_Monoclinic_Classification_PreLean`.

Smaller runs, which end with exit code `3` because some checks stay NOT_RUN:

```sh
python3.12 run_baseline.py --work ~/mono-quick --phases environment,manifest,review
python3.12 run_baseline.py --work ~/mono-some --phases environment,manifest,replay --groups fibre,H,U
```

Other options: `--jobs N` sets concurrent groups (default 2), `--timeout S` sets seconds per check (default 1800).

## Attribution

The manuscript, calculations and registers are the work of John A. Evans and the contributors named upstream, under the licenses in [LICENSE.md](../../LICENSE.md). This directory is independent RLT research by Dan Hawkley, with the harness and report drafted by Claude. It implies no endorsement by the author or by CU.
