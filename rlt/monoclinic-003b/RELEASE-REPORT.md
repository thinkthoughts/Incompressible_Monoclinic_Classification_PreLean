# RLT-MONOCLINIC-003B — Release report

**Final disposition: READY_FOR_OUTREACH**

The release was assessed independently against every 003A finding. No mathematical defect was found. The underlying mathematics is unchanged: the 002I displays are retained verbatim (acceptance R11). The one edit to the proof text makes an implicit step explicit (R9 in the 003A referee report).

## Preserved evidence

| Item | Commit or hash | Check |
|---|---|---|
| Frozen mathematical baseline (002A–002I) | `33a481ee7f978968c83fe0db9c82b553905501b8` | R05: byte-identical in this release |
| Outreach branch | `aae5429` (branch not modified) | R04 |
| 003A audit | `1d5377b552f36055fa37549024dd66cbb2dcacfb`; manifest `rlt/monoclinic-003a/SHA256SUMS` | R03, R06, R16 |
| Evans's upstream manuscript | `ad1b2a08ae97b99386fe137b9d7bff0e97853fe7`; `paper/` and `release/` identical at the pin | R22 |
| Original 002I note | `rlt/monoclinic-002i/Spherical-exclusion.pdf` (unchanged) | R05, R06 |
| Unfinished 002J | branch `rlt-monoclinic-002j` @ `6fbce3e` (not touched) | `git ls-remote` before and after |
| Manifests | top-level `SHA256SUMS`, nine `EVIDENCE_SHA256SUMS`, 003A and 003B `SHA256SUMS` | R06: 12/12 valid |

## Acceptance results

The acceptance run is `acceptance.sh --full --links`. It ran against the content-complete commit recorded as `head` in `release-results.json`. The release commit itself adds only `release-results.json` and the updated `SHA256SUMS`.

| Id | Check | Result |
|---|---|---|
| R01–R05 | History and preservation (only `rlt/monoclinic-003b/` changed; 003A, upstream and 002A–I unchanged) | VERIFIED_PASS |
| R06 | 12 evidence manifests | VERIFIED_PASS |
| R07 | Note compiles: exactly 2 pages, no overfull boxes | VERIFIED_PASS |
| R08 | Rebuild is byte-identical (pdfTeX 1.40.25, TeX Live 2023/Debian) | VERIFIED_PASS (non-blocking; depends on the TeX version) |
| R09 | 2 letter-size pages | VERIFIED_PASS |
| R10 | Required statements present in the PDF text | VERIFIED_PASS |
| R11 | All 10 displays and the key inline formulas of the 002I note retained verbatim | VERIFIED_PASS |
| R12 | Curvature normalization stated; superseded wording removed | VERIFIED_PASS |
| R13 | Totals 190 / 27 / 21 (4 mutations) match the pinned `results.json`/`checks.json` and the 003A replay log | VERIFIED_PASS |
| R14 | 12 pinned line anchors land on the named declarations | VERIFIED_PASS |
| R15 | Pinned and relative links resolve in the repository | VERIFIED_PASS |
| R16 | Complete 003A audit accessible at `1d5377b` | VERIFIED_PASS |
| R17 | Note identities reconfirmed (`phase_b_reconcile.py`, 25 checks) | VERIFIED_PASS |
| R18 | 002I `check.py` rerun (21 checks; `checks.json` unchanged) | VERIFIED_PASS |
| R19 | 003A Phase A rerun (26 checks) | VERIFIED_PASS |
| R20 | 25 distinct https links resolve | VERIFIED_PASS. 23 returned HTTP 200. The two links to Evans's upstream repository were refused over HTTP by this environment's egress proxy (403), so they were confirmed by `git fetch` of the repository and of commit `ad1b2a0`. |
| R21 | Lean rebuild | NOT_RUN by design. This is an editorial release, and the evidence reused is the 003A full replay (R13). |
| R22 | Manuscript identical to the upstream commit | VERIFIED_PASS |

**Negative control.** Appending one byte to `rlt/monoclinic-002i/check.py` in the working tree made R02, R04, R05 and R06 fail. The script detects tampering with preserved sources.

**Visual inspection.** I rendered both pages at 110 dpi and inspected them. I found no overflow and no clipped formula, the header and footer are present, and §1 continues cleanly from page 1 to page 2. The URL in the reference breaks at an underscore, which is normal for `\url`.

## Reassessment of the 003A findings

All five outreach-blocking findings (F-02, F-03, F-05, F-06, F-08) are resolved, three of them with disclosed limitations. Every minor finding with a textual fix is resolved. The details are in [CORRECTIONS.md](CORRECTIONS.md).

| 003A decision dimension | 003A | 003B |
|---|---|---|
| Mathematical correctness | correct | correct, unchanged |
| Formal verification | `appendix_A` faithful and non-vacuous; signed case is algebra only | Unchanged, and now stated precisely in the note and on the landing page |
| Reproducibility | full replay in a second environment | Same evidence, plus editorial acceptance. VPS replay **NOT_RUN** (instructions in [VPS-REPLAY.md](VPS-REPLAY.md)) |
| Originality | standard technique, no novelty | "no claim of priority is made" |
| Usefulness | modest; Lemma A.1 retained | Stated as such |

## Why READY_FOR_OUTREACH rather than READY_PENDING_VPS_REPLAY

Nothing in the note, the landing page or the email claims a separate-machine replay. The landing page states that it is pending. The Lean evidence has already been replayed in two environments: the development machine, as reported by the project, and the 003A cloud container, which used Mathlib binary oleans. A VPS replay would add machine independence under the owner's control, and it is worth running. No outreach statement depends on it.

If the owner prefers to cite a VPS replay in the email, run [VPS-REPLAY.md](VPS-REPLAY.md) first. The disposition then becomes READY_PENDING_VPS_REPLAY.

## Remaining limitations

1. The intrinsic statement for `K_G < 0` is proved on paper and checked symbolically, but its differential steps are not formalized in Lean (`System` requires `0 < K`). This has no bearing on Theorem A.2.
2. Lemma 24.1 (variable opening), Lemma A.1 and Evans's classification theorem are not formalized.
3. All of this was produced with AI assistance. The audit is AI-performed and is not human peer review.
4. The Mathlib trust base was downloaded from the binary cache in 003A. The VPS Option A replay removes that dependence.
5. The byline uses the handle `thinkthoughts`. The owner may substitute a full name (`.tex` line 29) and rebuild with `build.sh`, then regenerate `SHA256SUMS`.
