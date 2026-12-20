# Pólya's Conjecture for the Dirichlet Laplacian on Four-Dimensional Prolate Spheroids

A proof that every four-dimensional prolate spheroid satisfies Pólya's inequality for Dirichlet eigenvalues. The proof separates variables on the meridian half ellipse, where the rotational symmetry produces rows of half integer order, bounds every row by certified Airy comparison with Olver's error control, closes all 109 shape bands of the parameter plane with twelve standalone zero-`libm` directed-rounding C99 certificates (`libm = 0`, `FMA = 0`, `-O0 == -O2`), and checks the case split in a standalone Lean 4 development audited by `leanchecker`.

## Main Result

**Main theorem.** Let $E=\{x_1^2/a^2+(x_2^2+x_3^2+x_4^2)/b^2<1\}\subset\mathbb R^4$ with $a\ge b>0$. For every $\lambda\ge0$,

$$N_4(\lambda;E)\le W_4(\lambda)=\frac{ab^3}{64}\,\lambda^2 .$$

The case $a=b$ is the ball (Filonov, Levitin, Polterovich and Sher). The three dimensional case is treated in the companion paper (https://doi.org/10.5281/zenodo.25026359).

The statement rests on the written proofs of the paper (Sections 2 to 6), which are checked by hand and not by machine, on the standalone zero-`libm` C99 certificates in `results/`, and on the ball counts and Bessel zero bounds of Filonov, Levitin, Polterovich and Sher. See Sections 7 and 8 of the paper.

## Repository Contents

- `paper.md`, `polya-4d-prolate-spheroids.pdf`: research manuscript.
- `intro/intro.md`, `intro/can-a-4d-drum-outrun-its-volume.pdf`: plain language companion introduction.
- `figures/`, `intro/figures/`: figures; regenerate with `python3 code/make_figures.py`.
- `code/`: shared zero-`libm` header `iv_zerolibm.h`, verification manifest `c99_zerolibm_cert.json`, twelve standalone zero-`libm` C99 certifiers (hardware directed rounding, binary64), the build script `build_certs.sh`, SymPy proof scripts, and the exact seam verifier `polya_4d5d_seam_verify.py`.
- `results/`: certificate JSON files, build logs and the seam audit `seam_verify.txt`.
- `lean/`: standalone Lean 4 (`v4.36.0`, no Mathlib) development `Polya4D`, audited by `lake env leanchecker Polya4D.OrderedField Polya4D.RegimeAssembly`; main theorem `Polya4D.polya_4d_prolate_master_assembly`, axioms only `propext`, `Classical.choice`, `Quot.sound`, no `sorry`.

## Label map

The code and certificates use internal lemma labels mapped to the paper numbering below.

| Code label | Paper |
|---|---|
| Lemmas 8.1 to 8.4 | Lemmas 5.1 to 5.4 |
| Lemmas 8.5, 8.6, 8.7, 8.8, 8.9, 8.9b | Lemmas 5.5, 5.6, 5.7, 5.8, 5.9, 5.9b |
| Lemma 8.14 | Lemma 5.11 |
| Theorem 8.10 | Theorem 6.1 (master inequality) |
| 8.11 | Section 6, regime cover and Lean assembly |
| Section 5 (numerics) | Section 7 |
| Section 5.1 | Section 7.1 (zero-libm arithmetic and reproducibility) |

## Verification

Requires Python 3 with `sympy`, gcc, and Lean 4 `v4.36.0` (via `elan`).

```bash
python3 code/polya_4d5d_seam_verify.py        # exact cover check, pins, proof scripts
code/build_certs.sh build --quick             # rebuild and rerun all 12 zero-libm certs
cd lean && lake build                         # Lean assembly
cd lean && lake env leanchecker Polya4D.OrderedField Polya4D.RegimeAssembly
```

`code/build_certs.sh build --all` reruns every heavy certificate (hours with 8 threads). Because all twelve binaries link zero `libm.so.6` and emit zero FMA instructions, outputs depend only on IEEE 754 binary64 hardware arithmetic (paper, Section 7.1).

## Use of AI

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for orchestration, proof exploration, drafting, figures, and verification checks.

## License

- Manuscripts and figures: CC BY 4.0 (`LICENSE-paper.md`).
- Code and Lean development: MIT (`LICENSE`).

Version 2.0, 2026-12-20.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25105974.svg)](https://doi.org/10.5281/zenodo.25105974)
