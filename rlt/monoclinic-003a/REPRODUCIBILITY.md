# RLT-MONOCLINIC-003A — Phase D: Reproducibility and adversarial testing

## Environment

The run used Anthropic's cloud workspace, a disposable Linux container with an egress allowlist:

- Linux 6.18 x86_64, 2 CPU cores
- Git 2.43.0
- Python 3.13.18. The repository's top level names Python 3.12, and `rlt/evans/README.md` allows 3.10+.
- SymPy 1.14.0, pinned
- elan, installed from GitHub, with Lean `leanprover/lean4:v4.19.0`, pinned
- Mathlib `c44e0c8` and its dependencies, cloned per `lake-manifest.json`. Prebuilt Mathlib oleans were fetched with `lake exe cache get` (6641 files). Mathlib was **not** compiled from source.

**This is not the separate VPS replay** named in the project's records. I had no access to that machine. It is a second, independent environment, distinct from the development machine described in the README.

## Commands executed

```bash
# Phase A / B (no Lean)
python3 -I rlt/monoclinic-003a/scripts/phase_a_checks.py     # 26 PASS
python3 -I rlt/monoclinic-003a/scripts/phase_b_reconcile.py  # 25 PASS
(cd rlt/monoclinic-002i && python3 -I check.py)              # PASS 21 exact checks including 4 mutations

# Manifests
sha256sum --quiet -c SHA256SUMS                               # exit 0 (Evans top-level manifest)
for d in rlt/monoclinic-002?; do (cd $d && sha256sum --quiet -c EVIDENCE_SHA256SUMS); done  # 9 × OK

# Published replay, all stages, using the project's own wrapper
git fetch --depth=300 origin rlt-monoclinic-outreach          # history to the 002A commit
elan toolchain install leanprover/lean4:v4.19.0
# pre-populate a shared package directory and Mathlib cache
(cd <scratch clone at 33a481e>/rlt/monoclinic-002i && lake env true && lake exe cache get)
EVANS_PACKAGES=<that package dir> bash rlt/evans/replay.sh --all   # exit 0
# Independent Lean controls against the replayed 002I build
bash rlt/monoclinic-003a/scripts/lean_controls.sh <replay dir>/src/rlt/monoclinic-002i
```

Full replay log: `replay_all.log`. It started 2026-12-18 14:16:39 UTC and finished 14:24 UTC, about 8 minutes with cached Mathlib. Lean control output: `lean_controls.out`.

## Claimed totals versus evidence

| Claim | Recovered from stored evidence | Rerun in this environment | Independently constructed |
|---|---|---|---|
| 190 Lean declarations across 002A–002I | Yes. `results.json` counts are [18,25,14,16,24,26,23,37,7], and every record is PASS. | **Yes.** `replay.sh --all` rebuilt each stage at its own commit. Each `audit.py` re-elaborated from source, re-derived the axiom sets and matched `axioms.txt` and `results.json` byte-for-byte. | Different checks: 5 new Lean theorems (T1–T3′) |
| 27 rejected proof mutations | Yes, 9 stages × 3 | **Yes.** All 27 rejected, with the expected diagnostic text. | 4 new hypothesis mutations of `appendix_A`, all rejected |
| 21 exact symbolic checks including 4 mutations | Yes (`checks.json`) | **Yes.** `checks.json` was reproduced exactly. | 26 (Phase A) + 25 (Phase B) new SymPy checks, using a different construction |
| Manifests | 9 `EVIDENCE_SHA256SUMS` + top-level `SHA256SUMS` | **Yes**, all OK | — |

Checks blocked by the environment: none. The only change to the published procedure was pre-populating the shared package directory with the Mathlib binary cache. Without it, `accept.sh` sets `MATHLIB_NO_CACHE_ON_UPDATE=1`, and the first build would compile Mathlib from source, which takes several hours on 2 cores. The acceptance criteria were unchanged. No script was edited.

## Do the negative controls test mathematics?

- **Lean mutations (27).** Each replaces a constant or term in a *statement* (for example `2*K*S − K^2` → `2*K*S + K^2`) and requires a specific tactic failure. The mutated statements are false, so a rejection is meaningful: the proof does not go through for a wrong identity. The controls are narrow, though. They do not test whether *hypotheses* are necessary. This audit adds that (LEAN-STATEMENT-AUDIT §4).
- **SymPy mutations (4).** `mixedHalf`, `signFlip`, `lostFactor` and `firstOrderOnly` are mathematically meaningful. `firstOrderOnly` is particularly good: it shows that first-derivative constraints alone do not give a contradiction, which mirrors `isolated_values`.
- **The audits check axioms, not faithfulness.** A PASS from `audit.py` certifies that a declaration elaborates with standard axioms. It does not certify that the statement means what the README says. Phase C of this audit checks meaning by hand.
- **Manifests are integrity checks, not authenticity checks.** Each `EVIDENCE_SHA256SUMS` is stored next to the files it covers, so it detects accidental change but not deliberate co-modification. The pinned commit hashes provide the authenticity anchor.

## Observations

1. `replay.sh` needs a non-shallow history back to the 002A commit (`98bcf2c`). A `git clone --depth 1` of the outreach branch fails at `git log -1 … -- project` or at `merge-base`. The README's `git clone -b …` is a full clone, so it works. This is MINOR, F-14: the README could add that `--depth` must not be used.
2. Without a Mathlib cache, a "fresh clone" run takes hours. The README says "allow time for Mathlib compilation". It could state the expected order of magnitude, or offer `lake exe cache get` as an option.
3. `check.py` and both new scripts ran under Python 3.13 with identical results.
