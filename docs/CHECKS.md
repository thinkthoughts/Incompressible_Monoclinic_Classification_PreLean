# Reproducing the manuscript and its calculations

The [proof map](PROOF_MAP.md) separates the 44-law theorem, the classification for nonrigid placements and the Euclidean frame theorem. The [review guide](REVIEW.md) identifies the implications to check on paper.

## Status on 16 December 2026

* **Mathematics.** Independent review is pending. [Page 336](../release/Monoclinic.pdf#page=339) asks about rotation in a repeated eigenspace, drift of a pressure grid between surfaces, and selection of the correct component and branch in the dimension estimate. The [review ledger](registers/appendix_L_review.tsv) traces all three questions.
* **Computations.** All 31 top-level commands in 24 groups were run successfully. The [run register](registers/replay_runs.tsv) gives exit counts and SHA-256 digests for the [transcripts](replays). The [calculation register](registers/replays.tsv) has 55 rows because three of the commands run collections of individual checks. It identifies the mathematical use and limitations of each calculation. The [44-law checks](../research/checks.txt) were run separately.
* **Formalization.** The [declaration order](registers/declaration_plan.tsv) and [contact ledger](registers/contact_ledger.tsv) are plans. This repository contains no Lean proof of the monoclinic classification. Section 12 discusses Lean and Morrey’s theorem for the [isotropic input](https://github.com/johndtuesday/Ericksen_Classification).
* **Manuscript.** A [clean rebuild](checks/rebuild.txt) reproduced the extracted text and 72 dpi rendering of all 345 pages. The [PDF audit](checks/pdf.txt) covers margins, placement and internal destinations. The [author texts](checks/bookends.txt) retain the submitted wording. The [comparison with the preceding pre-Lean PDF](checks/pages.txt) isolates two improved links on p. 335 and a revised verification note on p. 336. The compiler reported six underfull lines and a notice that shell escape was disabled. There were no unresolved references or overfull boxes.

## First run

Use Python 3.12 with assertions enabled and GNU Make. From the repository root, check an untouched copy before rebuilding. The [manifest](../SHA256SUMS) covers every distributed file except itself. Locally created files are ignored.

~~~sh
make manifest
python -m pip install -r requirements.txt
make review
~~~

`make review` checks the supplied PDF, internal navigation, source and calculation registers, selected mathematical identities and the 44 laws. It reads the recorded replay results. Use `make replay` to perform the calculations again. The [Makefile](../Makefile) lists the individual commands. The [workflow](../.github/workflows/review.yml) runs the review, a selected replay and the manuscript build.

## Replay the finite calculations

Some checks require a C++17 compiler. Each replay group uses a temporary copy of the inputs. Up to three groups run concurrently. Logs go to `verification/replays/`, separate from the release transcripts. Timings can differ between runs.

| Goal | Command |
|---|---|
| Check inclination and both resultants for Lemma 21.1 | `python scripts/replay.py fibre` |
| Run the selected symbolic group | `make check` |
| Run the other two collections of short checks | `python scripts/replay.py supplement lines` |
| Reconstruct inputs for the final contact | `python scripts/replay.py U-sources` |
| Run all 24 groups | `make replay` |

The [replay guide](../verification/README.md) and [Appendix L](../paper/appendices/L.tex) explain the scope of the finite calculations. A successful exit records that the programmed checks passed. For example, a nonzero minor over a suitable prime field still requires a denominator check before it can give a rank bound in characteristic zero.

## Build and compare

Install pdfLaTeX, Latin Modern, TikZ and the packages in [preamble.tex](../paper/preamble.tex). See the [build environment](build/environment.txt) and the package list in the workflow. The layout checks assume the supplied pagination, which can vary with the TeX installation.

~~~sh
make paper
python scripts/reader_audit.py
python scripts/handout.py
python scripts/layout_report.py
~~~

The first command compiles [the article](../paper/Monoclinic.tex) from the supplied vector drawings and updates the source registers. The remaining commands refresh the page and sentence records, the [44-law excerpt](../research/Monoclinic_44_Laws.pdf) and the [layout review](Monoclinic_Layout.pdf). To regenerate the drawings, use `make figures` before `make paper`. Use `make preview` to render the README illustration from Figure 25.

For a clean comparison, build in a second copy, then run `python scripts/compare_render.py /path/to/second/copy` from the original. For the optional editorial comparison only, `python scripts/compare_pages.py /path/to/preceding.pdf` expects the 345-page pre-Lean PDF immediately before the Appendix L corrections.

For figure checks, run `make audit-figures`, `python scripts/check_labels.py` and `python scripts/check_ink.py`. The last two screen for possible intersections. The [clearance register](registers/figure_clearance.tsv) records the interpretation of those flags.

## Finding a result

Look up the printed number, TeX key, source line and PDF destination in [current_statements.tsv](registers/current_statements.tsv). The [source guide](SOURCES.md) explains the [citation register](registers/citation_evidence.tsv). Edition numbers in historical comparison tables refer to the inputs used for those comparisons.
