# RLT-MONOCLINIC-003A — Phase F: Outreach assessment

The draft email in the audit brief is assessed here claim by claim. The draft is not reproduced, and the revised email is not stored in the repository: it was returned to the project owner directly, as the brief requires.

## Decision

**READY_AFTER_MINOR_CORRECTIONS**

Several findings carry MAJOR severity (F-02, F-03, F-05, F-06, F-08), meaning they must be corrected before outreach. Every one of them is a wording or front-matter change to the email or the note. None requires new mathematics, new proofs or new checks.

## Claim-by-claim assessment of the draft email

| # | Claim (paraphrased) | Assessment | Verdict |
|---|---|---|---|
| E1 | The author has used Lean 4 and AI-assisted tools to investigate formal verification of parts of the classification. | Accurate. "Parts" is the right word: 002A–002I formalize Theorem A.2 and conditional straight-normal pieces, not Theorem 28.1. | VERIFIED_PASS |
| E2 | The attachment is an alternative moving-frame proof of the spherical exclusion in Appendix A. | Accurate and correct mathematics (Phases A and B). Naming **Theorem A.2** would let Evans locate it at once. | VERIFIED_PASS |
| E3 | The calculation "suggests" an extension to either sign of nonzero constant curvature. | Two problems. (a) The note *proves* the intrinsic statement, so "suggests" contradicts the attachment. (b) Evans may not see that the negative case plays no role in his classification (umbilic leaves have `K_G ≥ 0`). As written, the sentence reads as a step toward his theorem. | UNSUPPORTED as relevance; math VERIFIED_PASS |
| E4 | The spherical case has been verified in Lean. | Accurate. `appendix_A` is faithful to Theorem A.2 and is non-vacuous (this audit's T3). | VERIFIED_PASS |
| E5 | The "signed algebra" has been verified in Lean. | Literally true, but only for the final real-algebraic step. The signed differential identities are checked by SymPy. A reader is likely to take this as more than it is. | CLAIMED_PASS → needs qualification |
| E6 | The "complete intrinsic extension remains unfinished". | Misleading. The mathematical argument is complete. What remains unfinished is its **Lean formalization**. As written, the sentence suggests a gap in the mathematics. | VERIFIED_FAIL (as worded) |
| E7 | Formal proofs, checks and reproducibility instructions are in the repository. | Accurate. Replay `--all` passes in a second environment (this audit). The draft gives no link, branch or entry point, so add `rlt/evans/README.md` on `rlt-monoclinic-outreach`. | VERIFIED_PASS, incomplete |
| E8 | Asks whether the argument is a useful simplification, and where formal verification would help. | A fair question. It would be stronger for acknowledging that Lemma A.1 is still needed for Families P and Q, so the gain is an alternative proof, not a shorter manuscript. Evans's own README already names the review questions (Appendix L and the proof map); citing them shows that his materials were read. | VERIFIED_PASS, could be sharper |

## Answers to the brief's questions

**Are we offering Professor Evans something mathematically useful?**
Yes, modestly. The offer is a correct, chart-free alternative proof of one lemma, together with a Lean theorem that states that lemma faithfully. The Lean statement is probably the more useful part. His README says that independent review and Lean formalization of the monoclinic results are pending, and a machine-checked Theorem A.2 is a small, concrete contribution of exactly that kind.

**Are we accurately representing what has been accomplished?**
Mostly. E5 and E6 need rewording. E3 needs a relevance qualifier. Once those are fixed, the representation is accurate.

**Would a knowledgeable referee identify an immediate objection?**
Probably three, all presentational:

1. Lemma A.1 cannot be removed, so what is simplified?
2. Why negative curvature, when the leaves are umbilic?
3. The note's `K` is half the Gaussian curvature.

None of these is a mathematical error.

**Is the formal verification sufficiently connected to his work?**
For Theorem A.2, yes: the statement is faithful, and its hypotheses are no stronger than his. It is not connected to his main theorem (Theorem 28.1 / Theorem 14.1). The email must not suggest otherwise, and the current draft does not.

**Should we send this now, revise it, or withhold it?**
Revise, then send. Apply the email changes (returned separately) and corrections R1–R3, R7, R10 and R12 from REFEREE-REPORT.md to the note.

**What is the smallest amount of additional work required before responsible outreach?**

1. Reword the email as proposed, about 15 minutes.
2. Edit six sentences and the header and footer of the note, then retypeset it. The PDF hash will change, so add a new 002I-successor directory rather than editing 002I. About 1 hour.
3. Link the audit branch (or this `findings.json`) so that the independent replay is visible.

No new mathematics or Lean work is required. The optional extra, formalizing the differential steps for `K ≠ 0` by replacing `System.pos` with `K ≠ 0`, is **not** needed for outreach, because negative curvature is irrelevant to Evans's problem.

## Distinguishing the five dimensions

| Dimension | Assessment |
|---|---|
| Mathematical correctness | Correct (CONFIRMED independently: Phases A and B). |
| Formal verification | Theorem A.2: faithful, non-vacuous, standard axioms. Signed case: final algebra only. |
| Reproducibility | Full `--all` replay passed in a second environment. It is not the VPS replay, and Mathlib oleans came from cache. |
| Originality | Standard technique. No novelty asserted, and none should be. |
| Usefulness | Modest: an alternative proof of a correct lemma, plus a faithful formal statement. |
