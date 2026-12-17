# RLT-MONOCLINIC-001A baseline report

**Run:** 2026-12-17, 19:39 to 19:57 UTC. **Pinned commit:** `ad1b2a08ae97b99386fe137b9d7bff0e97853fe7`, tree `88d742b039bc7e1be4a998861e468a4f9f706c30`. On the day of the run this was also the head of upstream `main`.

## Result

All 43 checks are PASS, and the acceptance exit code is 0. Nothing was FAIL, UNSUPPORTED, TIMEOUT, BLOCKED or NOT_RUN. No discrepancy in status or text was found.

This establishes that the released programs run to completion elsewhere and print the same results. It leaves the classification theorem, Theorem 28.1 and the three Appendix L questions open, as upstream describes them.

## Upstream-reported and reproduced

| Item | Upstream reports | Reproduced here |
| --- | --- | --- |
| SHA-256 manifest | covers every distributed file except itself | PASS before any other step, 498 files. PASS again after all runs |
| `make review` | passes | PASS verbatim, and 13 of 13 commands PASS separately |
| Review outputs | `docs/checks/`, `research/checks.txt` | byte-identical for all 13 commands |
| Replay groups | 24 groups, 31 commands, all exit 0 | 24 PASS, 31 commands exit 0 |
| `make replay` | passes | PASS verbatim as a second run, 489 s at upstream's concurrency of 3 |
| Calculation register | 55 rows, `exit 0` | 55 rows PASS |
| Transcripts | `docs/replays/` | identical in both runs once elapsed times are masked |

Negative controls: 8 of 8 behaved as intended. Damaged files, a failing assertion, a nonzero driver exit and a silently dropped command were reported as FAIL, and a hung program as TIMEOUT.

## Replay groups

Wall and CPU times are in seconds. Peak memory is the largest single process, in MB. Two groups ran at a time.

| Group | Commands | Upstream-reported | Reproduced | Wall | CPU | Peak MB |
| --- | --- | --- | --- | --- | --- | --- |
| H | 1 | exit 0, 44.4 s | PASS | 44.2 | 43.4 | 265 |
| I | 1 | exit 0, 32.1 s | PASS | 35.4 | 34.9 | 88 |
| J | 1 | exit 0, 18.8 s | PASS | 18.8 | 18.5 | 91 |
| K | 3 | exit 0, 130.3 s | PASS | 114.7 | 113.9 | 128 |
| L | 1 | exit 0, 46.8 s | PASS | 41.6 | 41.1 | 103 |
| M | 1 | exit 0, 117.6 s | PASS | 105.1 | 104.2 | 184 |
| N | 1 | exit 0, 35.6 s | PASS | 32.7 | 32.4 | 94 |
| O | 2 | exit 0, 161.2 s | PASS | 143.2 | 142.1 | 162 |
| P-sources | 1 | exit 0, 0.9 s | PASS | 1.9 | 1.8 | 65 |
| P | 1 | exit 0, 5.6 s | PASS | 6.6 | 6.5 | 69 |
| Q-sources | 2 | exit 0, 40.4 s | PASS | 39.5 | 38.9 | 98 |
| Q | 1 | exit 0, 33.9 s | PASS | 30.5 | 30.2 | 98 |
| R-sources | 1 | exit 0, 4.6 s | PASS | 4.1 | 4.0 | 75 |
| R | 1 | exit 0, 14.9 s | PASS | 15.9 | 15.7 | 82 |
| S-sources | 1 | exit 0, 20.9 s | PASS | 15.8 | 15.6 | 106 |
| S | 1 | exit 0, 14.7 s | PASS | 14.7 | 14.4 | 82 |
| T-sources | 2 | exit 0, 6.8 s | PASS | 7.1 | 7.0 | 78 |
| T | 3 | exit 0, 42.5 s | PASS | 35.1 | 34.8 | 120 |
| U-sources | 1 | exit 0, 4.8 s | PASS | 4.5 | 4.4 | 86 |
| U | 1 | exit 0, 90.3 s | PASS | 74.7 | 74.1 | 132 |
| check | 1 | exit 0, 107.2 s | PASS | 122.1 | 120.5 | 92 |
| fibre | 1 | exit 0, 1.7 s | PASS | 3.0 | 2.9 | 62 |
| lines | 1 | exit 0, 6.9 s | PASS | 14.7 | 14.3 | 86 |
| supplement | 1 | exit 0, 18.5 s | PASS | 24.1 | 23.6 | 69 |

The per-group runs sum to 943 s of CPU. Output hashes for every check are in `results/results.json`.

## Environment

| | Upstream record | This run |
| --- | --- | --- |
| Python | 3.12.16 | 3.12.3 |
| C++ compiler, groups H and U | g++ 14.2.0 (Debian 13) | g++ 13.3.0 (Ubuntu 24.04) |
| Pinned packages | `requirements.txt` | same versions, installed in a private venv |
| Host | not recorded | 2 cores at 2.30 GHz, 8.2 GB memory, x86-64, GNU Make 4.3 |

The checkout, environment and scratch files used under 0.5 GB of disk. No system-wide change was made.

## Observations

These concern evidence interpretation. None is a defect in the mathematics, and nothing upstream was changed.

1. **Raw transcript digests cannot recur.** The SHA-256 values in `replay_runs.tsv` match the released transcripts, but each transcript embeds elapsed times, so a rerun always has a different digest. The harness masks the number after `seconds` or `elapsed` and compares the rest. In these transcripts that touched 34 lines: 31 `Exit` lines and 3 progress lines.
2. **`make review` does not replay the groups.** It reads the recorded outcomes. Only the replay phases perform the calculations.
3. **55 rows are 52 distinct calculations.** `U/audit.py`, `E/check_geometry.py` and `E4/check.py` each appear in two groups.
4. **9 rows are source comparisons.** Upstream labels them "Upstream-array comparison only". They check agreement between stored arrays and add no separate mathematical evidence.
5. **Some calculations use finite fields.** Upstream notes that a nonzero minor over a prime field needs a denominator check before it gives a rank bound in characteristic zero. That inference was not examined here.

## Limits of this baseline

- **Same code, same library.** This is a rerun of upstream's programs with the same SymPy version. An error in a program's formulation, or in SymPy, would be reproduced faithfully.
- **Computation and proof.** Each PASS is a finite computational check in a stated chart. Whether the checks cover the manuscript's inferences is the subject of 001C and 001D.
- **Mathematics and physics.** No physical observation was used or tested.
- **Outside this assignment, not run:** `make paper`, `make figures`, `make audit-figures`, the clean PDF rebuild comparison and the label and ink screens. Upstream's statements about those remain upstream-reported.

## Next

[HANDOFF-001B.md](HANDOFF-001B.md) specifies the next assignment, which has not been started.
