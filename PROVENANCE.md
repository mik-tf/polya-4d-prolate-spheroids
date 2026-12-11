# Provenance

Paper: "Pólya's Conjecture for the Dirichlet Laplacian on Four-Dimensional Prolate Spheroids", version 1.0, author Michaël Perreault. Dates are local time (UTC-5). Commit hashes are those of the working repository, which is private and not part of this archive.

## Timeline

| Date | Step | Commit |
|---|---|---|
| 2026-12-09 | The question: does the method of the author's three dimensional paper (doi:10.5281/zenodo.25026359) extend to four and five dimensional prolate spheroids? Literature check and feasibility note | 36de7c4 |
| 2026-12-09 | Pass 1: probes and the first certified pillars | 87b356d |
| 2026-12-10 | Passes 2 and 3: compact grid and half integer rows | 9b829e3, dc3b7ad |
| 2026-12-10 | High frequency certificate, first conditional version | 22b96e2, 1c2bacd |
| 2026-12-10 | Passes 5 to 15: spectral inputs, master inequality, sub-strips, needle and near ball regimes, Lean case split, C99 recertification | 52bea39, 88d5d6b, 3c20469, e41f6ed, a7ea9cf, 93bee23, 3a9a911, 0f22c34, f084b59, 6d86491, 76eccb7, 5423434 |
| 2026-12-11 | Passes 16 to 18: uniform needle tail, assembly | 4ba02ba, c70cd66, 9a19cf3 |
| 2026-12-11 | Independent hostile review round 1 (target 9a19cf3): three major and six minor findings | 9a19cf3 |
| 2026-12-11 | Pass 19: written proofs of Theorems A and B, verifier without hard coded lemmas, honest Lean header, build script with FMA scan | ff216e1 |
| 2026-12-11 | Independent hostile review round 2 (target ff216e1): every round 1 finding resolved, four minor fixes | ff216e1 |
| 2026-12-11 | Pass 20: inline proof of the midpoint seam lemma, later notes on two older passes, quick and full modes of the build script | e9a73da |
| 2026-12-11 | Paper, companion introduction and figures assembled for release | 7f8714a (release repository) |
| 2026-12-11 | Theorem markup, audio descriptions of the figures, figure labels and figure text corrected; this file | the commit that adds this file |
| 2026-12-11 | Final manuscript referee check, writing review, publication gate | the commits that add those records |

The review and check records, the prior-art search records and the pass notes are kept in the working repository and are not part of this archive. The certifiers, the verifier and their archived outputs are in `code/` and `results/`.

## Records and one decision

- Round 1 found that Theorems A and B were proved only by reference to the three dimensional paper, that the verifier set its completion flag through a hard coded table, and that the Lean header still said "open". All three were fixed in Pass 19 and confirmed fixed by round 2.
- Decision: the completion flag `complete_proof_4d` stays false. It counts machine checks alone, and 109 bands are closed only through the written master inequality. The paper states this in Section 8 and the verifier prints both flags.
- Machine checked statements: the Lean development proves the regime case split only, with the analytic quantities as free variables and the certificate facts as hypotheses (axioms propext, Classical.choice, Quot.sound; no sorry).
- Numerics: the C99 certifiers use directed rounding in binary64 and are built by `code/build_certs.sh` at -O0 and -O2 with no fused multiply add instructions; the trusted part of glibc libm is listed in Section 7.1.
- Label map: the code uses internal lemma labels; `README.md` maps them to the paper numbering.

## Authorship

- The question, the choice of dimension four as the result and dimension five as an open problem, and the decision to publish are the author's.
- Derivations, certificate code, proof checks, literature search, Lean code, figures and drafting were done by Claude (Anthropic) and Gemini (Google) under the author's direction, in December 2026. Independent reviewers, separate sessions, wrote the hostile review rounds, the final referee check and the publication gate. The paper discloses this in its "Use of AI" section. No AI system is a named author.
- Named author: Michaël Perreault (ORCID 0009-0003-0017-7658). Consent to the text and to publication: the author's go for the first release is recorded (2026-12-11).
- No other person's idea or text is used. Prior work by others is cited in the paper.

LICENSE text and title/author agreement checked by eye on 2026-12-11 (not script-checked).
