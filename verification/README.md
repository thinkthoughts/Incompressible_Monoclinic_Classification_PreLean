# Replaying the finite calculations

The [current register](../docs/registers/replays.tsv) connects the calculation directories to their mathematical consumers. Directory letters identify calculations. For instance, directory U supplies a check used in Appendix K. Table 13 on page 336 maps the directories to the proof.

Run from the repository root, with the [build dependencies](../docs/CHECKS.md) and Python assertions enabled.

```sh
python scripts/replay.py fibre
python scripts/replay.py check supplement lines
python scripts/replay.py
```

The first command repeats the inclination calculation in Lemma 21.1 on page 62. The second runs three collections of shorter checks. The last runs all 24 groups, including H through U and the separate source comparisons P-sources through U-sources. Multiple checks can share a driver. Each group gets its own temporary copy. Some calculations require a C++17 compiler. Each run writes to `verification/replays/`. Compare your output with the [release transcripts](../docs/replays) and [run register](../docs/registers/replay_runs.tsv). Timings vary. The register records the SHA-256 digest of each supplied transcript. Check the output and exit status for each command. The [baseline logs](baseline-logs) belong to the predecessor and are supplied for comparison only.

See [repairs](../docs/review/repairs.md) for the reconstructed shear-free helper. For the two rotation parametrizations see [the rank calculation](E4/check.py) and [the stress expansion](E4/quotient_polynomials.py). Appendix L explains how the finite computation enters the Euclidean argument. A full rank minor modulo a good prime gives a nonzero rational minor after checking the denominators. A deficient reduction alone cannot establish rational rank deficiency.

The arithmetic checks do not imply existence of a solution, tangency of a component, exhaustive contact alternatives, a rank bound on a neighborhood, or the passage from rank to physical symmetries. Each such implication requires its own proof in the article.
