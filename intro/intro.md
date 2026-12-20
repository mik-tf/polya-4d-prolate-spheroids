---
title: "Can a four-dimensional drum outrun its volume? An introduction to Pólya's conjecture on four-dimensional prolate spheroids"
description: "A plain-language companion introduction to Pólya's Conjecture for the Dirichlet Laplacian on Four-Dimensional Prolate Spheroids."
author: "Michaël Perreault"
date: "2026-12-20"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Can a four-dimensional drum outrun its volume?"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** This companion introduction explains the ideas behind *Pólya's Conjecture for the Dirichlet Laplacian on Four-Dimensional Prolate Spheroids*: what Pólya asked, why the fourth dimension brings Bessel functions of half integer order, how one of those orders turns into a planar problem that Pólya himself solved, and how phase counting, a standalone zero-libm certified cover of all shapes and energies, and a small Lean proof of the bookkeeping settle Pólya's question for every prolate spheroid in four dimensions.

**Keywords.** Pólya conjecture; drum eigenvalues; four-dimensional prolate spheroids; Weyl volume law; Bessel functions; phase counting; certified cover; Lean.

*Version 2.0, 2026-12-20. Concept DOI: https://doi.org/10.5281/zenodo.25105974. This text is licensed under CC BY 4.0.*

# The question {#sec.question}

Strike a drum and it sounds a fundamental tone and a ladder of overtones. Mathematically, the drum is a bounded domain $\Omega$, its membrane is clamped at the edge, and the squared frequencies are the eigenvalues
$$0<\lambda_1\le\lambda_2\le\lambda_3\le\cdots$$
of the Dirichlet Laplacian: $-\Delta u=\lambda u$ in $\Omega$, $u=0$ on the boundary. Nothing in this definition needs the drum to be flat. The same equation describes standing waves in a three dimensional cavity, and just as well in a region of four dimensional space, where it is the natural model problem for quantum particles and for heat flow in higher dimensions.

How many standing waves lie below a given pitch? Write $N(\lambda)$ for the number of eigenvalues at most $\lambda$, counted with multiplicity. Hermann Weyl proved in 1911 that for large $\lambda$ the count depends only on the volume:
$$N(\lambda)\approx W(\lambda)=\frac{\omega_d\,|\Omega|}{(2\pi)^d}\,\lambda^{d/2},$$
where $\omega_d$ is the volume of the unit ball in dimension $d$. In four dimensions $\omega_4=\pi^2/2$ and the Weyl term grows like $\lambda^2$.

In 1954 George Pólya asked whether Weyl's formula is not only correct on average but also a ceiling [Pol54]. He conjectured that the count never outruns the volume term:
$$N(\lambda)\le W(\lambda)\qquad\text{for every }\lambda\ge0.$$
He proved this for domains that tile space, such as rectangles [Pol61]. For curved domains the question stayed open for decades. In 2023 Filonov, Levitin, Polterovich and Sher settled the ball in every dimension [FLPS23], and the three dimensional prolate spheroid was treated in [Per26]. Figure 1 shows Pólya's question for the unit ball of $\mathbb R^4$: the staircase of eigenvalues stays below the smooth Weyl curve.

\begin{figure}[H]
\centering
\includegraphics[width=0.62\linewidth]{figures/fig2_waves_vs_volume.pdf}
\caption{The counting function $N(\lambda)$ of the unit ball in $\mathbb R^4$ (staircase) against the Weyl term $W(\lambda)=\lambda^2/64$ (dashed). Pólya's conjecture asks that the staircase never crosses the curve.}
\end{figure}

The staircase climbs in jumps each time $\lambda$ passes an eigenvalue, and the jumps can be large because eigenvalues of the ball come with high multiplicity. Still the dashed curve stays ahead, and the gap widens as $\lambda$ grows. For the ball this is the theorem of [FLPS23]; for prolate spheroids it is what this work proves.

# The result {#sec.result}

A four dimensional *prolate spheroid* is obtained by stretching a ball along one axis: it has a long semi axis $a$ in one direction and a shorter semi axis $b\le a$ in the three others,
$$E=\Big\{x\in\mathbb R^4:\ \frac{x_1^2}{a^2}+\frac{x_2^2+x_3^2+x_4^2}{b^2}<1\Big\}.$$
Its shape is measured by the ratio $\rho=b/a\in(0,1]$. At $\rho=1$ it is a ball; as $\rho\to0$ it becomes an ever thinner needle. Figure 2 shows half sections of spheroids of equal volume.

\begin{figure}[H]
\centering
\includegraphics[width=0.95\linewidth]{figures/fig1_4d_spheroids.pdf}
\caption{Half sections of four dimensional prolate spheroids $x_1^2/a^2+r^2/b^2<1$, with $r$ the distance to the axis and $ab^3=1$, so that every spheroid has the volume of the unit ball of $\mathbb R^4$. Smaller $\rho$ means a longer, thinner needle.}
\end{figure}

However far the stretching goes, from the round ball to the thinnest needle, the counting function stays under its Weyl curve, which is the content of the main result.

**Theorem.** *Every prolate spheroid in $\mathbb R^4$, of every shape $\rho\in(0,1]$, satisfies Pólya's inequality*
$$N(\lambda)\le W(\lambda)=\frac{ab^3}{64}\,\lambda^2\qquad\text{for every }\lambda\ge0.$$

The difficulty is uniformity. The statement must hold for nearly round shapes, for extremely thin needles and for everything in between, and at every energy, from the fundamental tone to the far ultraviolet.

# Half integer orders {#sec.half}

The spheroid is symmetric under every rotation of the three short directions. Splitting a standing wave into a profile on the half ellipse $\{(z,r):z^2/a^2+r^2/b^2<1,\ r>0\}$ times a spherical harmonic of degree $l$ on the two dimensional sphere reduces the four dimensional problem to a family of planar problems, one for each $l=0,1,2,\dots$, and each eigenvalue of the planar problem of degree $l$ carries multiplicity $2l+1$.

In three dimensions the same reduction produces Bessel functions of integer order. In four dimensions the natural order is $\nu=l+\tfrac12$: the rows are indexed by half integers, and $\nu=\tfrac12,\tfrac32,\tfrac52,\dots$ appear with multiplicity $2\nu$. This shift by one half is the main structural change from three dimensions, and it has a pleasant consequence.

* *The row $\nu=\tfrac12$ is flat.* Here $J_{1/2}(x)=\sqrt{2/(\pi x)}\,\sin x$, and the extra potential term vanishes. The row is just the Dirichlet Laplacian on the half ellipse, which fits inside a rectangle. Pólya's own theorem for rectangles then bounds this row exactly, with no asymptotics at all.
* *Every other row has one turning point.* For $\nu\ge\tfrac32$ the one dimensional model equation $v''+(1-(\nu^2-\tfrac14)/x^2)v=0$ has exactly one point where it switches from oscillating to decaying. That is the setting of Airy function comparison, and the analysis works at every real order $\nu\ge\tfrac32$.

Together, the flat lowest row and the uniform turning-point structure of the remaining rows allow every mode family to be bounded on the same footing.

# Counting by phase {#sec.phase}

In prolate spheroidal coordinates each row separates further into an *angular* and a *radial* ordinary differential equation. How do we count eigenvalues of such an equation? Near a turning point the solution looks like an Airy function. Away from it the solution oscillates with a phase that grows like $\int\sqrt Q$, the *classical action*. After a change of variables due to Liouville, Olver's theory of turning points with error bounds [Olv74] makes this picture precise and gives
$$\text{number of eigenvalues}\ \le\ \frac1\pi\int\sqrt{Q}\;+\;\frac14\;+\;\text{(small explicit error)}.$$
A matching lower bound controls the angular eigenvalues from below.

Summed over all rows with their multiplicities $2\nu$, an exact identity turns these bounds into the area of the classically allowed region in phase space, which is the Weyl term, minus a positive boundary gain of order $\lambda^{3/2}$, plus errors that are smaller. The result is a *master inequality*
$$N(\lambda)\le W(\lambda)-\mathrm{net},$$
where $\mathrm{net}$ is an explicit expression that can be evaluated with certified arithmetic. Wherever $\mathrm{net}>0$, Pólya's inequality holds with room to spare.

# Covering every shape and every energy {#sec.regimes}

The master inequality is strong at high energy but wasteful at low energy and for very thin needles. The proof therefore covers the plane of shapes $\rho$ and energies $\lambda$, normalised so that every spheroid has the volume of the unit ball, by a few regions, each closed by its own argument (Figure 3).

1. *Faber Krahn floor.* Below $\lambda\approx20.36$, for every shape. Among domains of equal volume the ball has the lowest fundamental tone, and a second inequality of Krahn and Szegő bounds the second tone. Below that level there is at most one eigenvalue, and the Weyl term already exceeds $3$.
2. *Near ball transfer.* Nearly round spheroids sit inside a slightly larger ball, so their count is at most the ball's count, which is known from [FLPS23]. Thirteen tiers of $\rho$ between $0.7$ and $0.999$ extend the range step by step.
3. *Compact grid.* For $\frac1{50}\le\rho\le\frac{99}{100}$ at moderate energy, rational cells in $\rho$ are each closed by an exact, outward count of the eigenvalues from the separated equations. Together with the floor, the near ball transfer and the needle stack, every spheroid is settled up to $\lambda=5000$.
4. *Needle stack.* Very thin needles at moderate energy are cut by $24$ hyperplanes into short pieces, each compared with a short cylinder over a three dimensional ball.
5. *High frequency strips.* Above the compact grid the master inequality is checked on $992$ rational strips, and on $25$ runs for needles.
6. *Uniform needle tail.* For $\rho\le\frac1{50}$ at high energy a rescaling makes every term of the master inequality monotone, so one single certified check covers the whole corner where the needle gets thinner and the energy grows without bound.

Figure 3 shows how these six regions fit together across the $(\rho,\lambda)$ plane.

\begin{figure}[H]
\centering
\includegraphics[width=0.62\linewidth]{figures/fig3_regimes_lock.pdf}
\caption{Schematic of the cover of the $(\rho,\lambda)$ plane, not to scale. Neighbouring regions overlap, and an exact rational check confirms that no point is left uncovered.}
\end{figure}

Read Figure 3 from the bottom up. The grey floor is the low energy range, closed by the Faber Krahn inequality. Above it the finite range grid is checked in exact interval arithmetic, and the high frequency strips begin below the top of that grid, so the two regions overlap along the dashed line. On the right, nearly round spheroids are handled by transfer from the ball, and in the top left corner a single uniform bound closes the thin needles at every energy.

# Trusting the numbers {#sec.trust}

A proof that rests on many numerical checks must make each one rigorous. Three layers do this.

* *Zero-libm directed rounding.* Every certificate is a standalone C99 program in IEEE 754 binary64 arithmetic with hardware upward rounding, so every enclosure is outward. All twelve certifiers evaluate elementary functions directly via range-reduced Taylor series and verified algebraic roots with zero dependency on the system math library (`libm`), zero fused multiply-add instructions, and byte-identical outputs across compiler optimisation levels (`-O0` and `-O2`).
* *An exact cover check.* A verifier reads every certificate, checks its SHA-256 pin, and confirms in exact rational arithmetic that the regions overlap at every seam, closing all $109$ shape bands with zero gaps.
* *Lean.* The case split itself is proved in Lean 4 [dMU21] and audited by `leanchecker`: from the regional bounds as hypotheses, a short theorem derives $N\le W$ at every point of the plane. Lean checks the bookkeeping, not the analysis; the analytic estimates are written proofs, checked by hand.

Together these three layers eliminate floating-point library trust and verify every regional seam in exact arithmetic while keeping the boundary between machine-checked and hand-checked steps explicit.

# What next {#sec.next}

The same certificates nearly close the five dimensional prolate spheroid, where the orders become integers again; there all but a few dozen energy bands are certified, and the five dimensional assembly remains to be written. A machine check of the analytic estimates themselves, in particular of the Airy comparison, would remove the last layer of hand checking. Pólya's question for general domains remains open in every dimension.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Nikolay Filonov, Michael Levitin, Iosif Polterovich and David Sher, whose proof for Euclidean balls [FLPS23] supplies the ball counts and Bessel zero bounds used here.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full proof, with every constant, certificate and the Lean statement, is in the accompanying research paper, `polya-4d-prolate-spheroids.pdf` (source `paper.md`).

# References {#sec.refs .unnumbered}

[dMU21] L. de Moura, S. Ullrich, "The Lean 4 theorem prover and programming language", in: Automated Deduction, CADE 28, Lecture Notes in Computer Science 12699, Springer, 2021, 625-635. <https://doi.org/10.1007/978-3-030-79876-5_37>

[FLPS23] N. Filonov, M. Levitin, I. Polterovich, D. A. Sher, "Pólya's conjecture for Euclidean balls", Invent. Math. 234 (2023), 129-169. <https://doi.org/10.1007/s00222-023-01198-1>

[Olv74] F. W. J. Olver, "Asymptotics and Special Functions", Academic Press, New York, 1974.

[Per26] M. Perreault, "Pólya's Conjecture for the Dirichlet Laplacian on Three-Dimensional Prolate Spheroids", Zenodo, 2026. <https://doi.org/10.5281/zenodo.25026359>

[Pol54] G. Pólya, "Mathematics and Plausible Reasoning", Princeton University Press, Princeton, 1954.

[Pol61] G. Pólya, "On the eigenvalues of vibrating membranes", Proc. London Math. Soc. (3) 11 (1961), 419-433. <https://doi.org/10.1112/plms/s3-11.1.419>
