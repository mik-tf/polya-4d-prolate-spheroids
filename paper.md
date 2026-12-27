---
title: "Pólya's Conjecture for the Dirichlet Laplacian on Four-Dimensional Prolate Spheroids"
description: "A written proof, with standalone zero-libm certified binary64 numerics, that the Dirichlet eigenvalue counting function of every four-dimensional prolate spheroid stays below the Weyl term."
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
header_title: "Pólya's conjecture on 4D prolate spheroids"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Let $E\subset\mathbb R^4$ be a prolate spheroid with semi axis $a$ along the axis of rotation and $b\le a$ in the three other directions, and let $N_4(\lambda)$ count the Dirichlet eigenvalues of $-\Delta$ on $E$ that are at most $\lambda$, with multiplicity. We prove $N_4(\lambda)\le W_4(\lambda)=\omega_4|E|\lambda^2/(2\pi)^4$ for every $\lambda\ge0$ and every $a\ge b$, which is Pólya's conjecture for this family. The three dimensional case was treated in [Per26]; the ball in every dimension is due to Filonov, Levitin, Polterovich and Sher [FLPS23]. The proof separates variables on the meridian half ellipse, where the rotational symmetry group $SO(3)$ produces rows of half integer order $\nu=l+\tfrac12$ with multiplicity $2\nu$. Row $\nu=\tfrac12$ is a Dirichlet problem on a planar domain and is controlled by Pólya's rectangle theorem. Every row $\nu\ge\tfrac32$ has one turning point, and a Liouville transformation to Airy form with Olver's error control [Olv74] bounds the number of eigenvalues by an exact phase space area plus explicit corrections. A written assembly turns these row bounds into a master inequality $N_4\le W_4-\mathrm{net}\cdot R^3$ evaluated on a finite cover of the parameter plane by twelve standalone zero-`libm` C99 programs in hardware directed binary64 arithmetic (`0` fused multiply-add instructions, zero `libm.so.6` linkage, byte-identical `-O0` and `-O2` outputs). Small $\lambda$, needle shapes and near ball shapes are closed separately, and an exact rational verifier closes all $109$ shape bands with zero gaps. A standalone Lean 4 development audited by `leanchecker` proves that the regimes cover the parameter plane; the written analytic proofs of Sections 2 to 6 are checked by hand and not formalized in Lean (Section 8). Version 2.0 corrects two statements of version 1.0.1 and upgrades all twelve C99 certificates to standalone zero-libm arithmetic with zero open seam bands; see the Version history.

**Keywords.** Pólya's conjecture; Dirichlet Laplacian; Weyl law; prolate spheroid; spheroidal wave functions; Airy functions; Liouville transformation; Olver error bounds; interval arithmetic; computer assisted proof.

*Version 2.0, 2026-12-20. Concept DOI: https://doi.org/10.5281/zenodo.25105974. This work is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

```{=latex}
\renewcommand{\thetheorem}{M}
\begin{theorem}[main theorem]\label{thm:main}
```

Let $E=\{x\in\mathbb R^4: x_1^2/a^2+(x_2^2+x_3^2+x_4^2)/b^2<1\}$ with $a\ge b>0$. For every $\lambda\ge0$,
$$N_4(\lambda)\le W_4(\lambda)=\frac{\omega_4|E|}{(2\pi)^4}\lambda^2=\frac{ab^3}{64}\lambda^2 .$$

```{=latex}
\end{theorem}
\renewcommand{\thetheorem}{\arabic{theorem}}
```

<!-- statement
id: thm-main
label: PROVED
-->

```{=latex}
\begin{proof}
```

The plane of shapes and energies is covered by the regions of Section 6.2, each closed by a certificate: the Faber Krahn floor and the near ball transfer, the needle stack for thin shapes, the compact grid up to the start of the high frequency strips, Theorem 6.1 on the strips, sub strips and needle runs, and the uniform needle tail of Section 6.3. The verifier of Section 8 checks in exact rational arithmetic that these regions overlap across all $109$ shape bands with zero gaps. Theorem 6.1 rests on Theorems A and B and on the assembly lemmas of Section 5. The statement rests on the written proofs of Sections 2 to 6 and on the standalone zero-`libm` directed-rounding C99 certificates of Section 7. Section 8 states the exact boundary between machine-certified and hand-checked steps.

```{=latex}
\end{proof}
```

**Strategy.** Write $R=\sqrt\lambda$ and $X=bR$. The $SO(3)$ symmetry around the $x_1$ axis reduces the problem to the meridian half ellipse $M=\{(z,r): z^2/a^2+r^2/b^2<1,\ r>0\}$ and to a family of two dimensional operators indexed by $\nu=l+\tfrac12$. Prolate spheroidal coordinates separate each row into an angular and a radial Sturm Liouville problem. We bound the angular action from below (Theorem B) and the radial count from above (Theorem A), and an exact identity (Lemma 5.9) identifies the resulting phase space count with the area $A(\nu)$ of the classically allowed region of the row. Summing over rows with multiplicity $2\nu$ and comparing with the Weyl term gives the master inequality of Theorem 6.1, whose gain is a boundary term of order $R^3$ that beats every error term. A finite cover of the shape and energy plane, checked by standalone zero-`libm` C99 programs, closes the proof.

# Setting and separation of variables {#sec.setting}

Let $E$ be as in the main theorem, $\rho=b/a\in(0,1]$, and let $M$ be the meridian half ellipse. Write a point of $\mathbb R^4$ as $(z,r\theta)$ with $z=x_1$, $r>0$ and $\theta\in S^2$. For a spherical harmonic $Y_l$ of degree $l$ on $S^2$ put
$$u=r^{-1}G(z,r)\,Y_l(\theta). \tag{1.1}$$
Since $l(l+1)=\nu^2-\tfrac14$ with $\nu=l+\tfrac12$, and since the measure $r^2\,dr\,dz$ becomes $dr\,dz$ after the substitution, the Dirichlet problem $-\Delta u=\lambda u$ on $E$ is equivalent to the family of planar problems
$$-\Delta G+\frac{\nu^2-\tfrac14}{r^2}G=\lambda G \ \text{ in } M,\qquad G=0 \text{ on } \partial M, \tag{1.2}$$
with $G=O(r^{\nu+1/2})$ at $r=0$. Each eigenvalue of (1.2) carries multiplicity $2l+1=2\nu$. Write $n_3(\nu;\lambda)$ for the number of eigenvalues of (1.2) that are at most $\lambda$, so that
$$N_4(\lambda)=\sum_{\nu\in\mathbb N+1/2}2\nu\,n_3(\nu;\lambda). \tag{1.3}$$
With $\omega_4=\pi^2/2$ and $|E|=\tfrac{\pi^2}{2}ab^3$ the Weyl term is $W_4=\omega_4|E|\lambda^2/(2\pi)^4=ab^3\lambda^2/64$.

The one dimensional model is the Bessel equation in Liouville form: $v(x)=\sqrt x\,J_\nu(x)$ solves
$$v''+\Big(1-\frac{\nu^2-1/4}{x^2}\Big)v=0. \tag{1.4}$$
For $\nu=\tfrac12$ the potential vanishes. For $\nu\ge\tfrac32$ there is exactly one turning point $x_t=\sqrt{\nu^2-1/4}$, and the analysis below works at every real order $m\ge\tfrac32$; integrality enters only through the choice of the rows in (1.3).

In prolate spheroidal coordinates, with semi focal distance $f=\sqrt{a^2-b^2}$, $z=f\xi\eta$, $r=f\sqrt{(\xi^2-1)(1-\eta^2)}$, $\xi\in(1,\xi_0)$, $\xi_0=a/f$, $\eta\in(-1,1)$, and $c^2=\lambda f^2$, each row separates (Section 4.1) into an angular equation in $\eta$ with eigenvalue $\Lambda$ and a radial equation in $\xi$ with a Dirichlet condition at $\xi_0$.

# The row of order one half {#sec.half}

**Lemma 2.1.** $J_{1/2}(x)=\sqrt{2/(\pi x)}\sin x$. In the Liouville form (1.4) the potential vanishes identically, the zeros are $n\pi$, and no Airy comparison or Olver error term is needed for this row.

**Lemma 2.2.** For every $\lambda\ge0$, $n_3(\tfrac12;\lambda)\le ab\lambda/(2\pi)$.

*Proof.* For $\nu=\tfrac12$ the potential term in (1.2) vanishes, and $G=ru$ vanishes on $r=0$. So $n_3(\tfrac12;\lambda)$ is the counting function of the Dirichlet Laplacian on $M$. The half ellipse lies in the rectangle $Q=(-a,a)\times(0,b)$, so by domain monotonicity of Dirichlet eigenvalues (min max) its counting function is at most that of $Q$. Rectangles tile the plane, and Pólya's theorem for tiling domains [Pol61] gives $N_Q(\lambda)\le|Q|\lambda/(4\pi)=2ab\lambda/(4\pi)$. $\square$

This is the term `half` of the high frequency certificates. The oscillatory defect bound $\nu B(\nu)<\tfrac14$ used for the other rows fails at $\nu=\tfrac12$ (its value there is $0.3384$), but that row never uses it.

# Spectral inputs {#sec.inputs}

Throughout this section $m\ge\tfrac32$ is real. Radial quantities use the normalisation $Q=c^2(s-S)(s+p)$ with $p-S=1-u$ and $Sp=n_2=m^2/c^2$, where $u=\Lambda/c^2$ and $u\ge m(m+1)/c^2\ge n_2$ (the lower bound on $\Lambda$ is the bottom state bound of Section 4.4). Each lemma below is proved by hand up to a finite list of numerical inequalities, which a C99 certificate checks in directed binary64 arithmetic (Section 7).

## Window lemma {#sec.l35}

**Lemma 3.5 (windows and rate).** (a) *Rate.* The forbidden side rate $\varepsilon$ of the radial problem satisfies $\varepsilon^3m^2/4\le1$. (b) *Radial window.* The radial profile used in Lemma 3.6 is valid on every certified bin. (c) *Angular window.* The angular profile is valid on every slab. These hold for every real $m\ge1$. (d) *Action bound.* The Robin parameter of the angular problem satisfies $a\ge R_0(t)\,I^{2/3}$ with the bootstrap constant $R_0$ below.

*Proof.* (a) One computes
$$\frac{\varepsilon^3m^2}{4}=\frac{n_2(1+S)}{S^2+n_2},\qquad 1-\frac{\varepsilon^3m^2}{4}=\frac{S(S-n_2)}{S^2+n_2},$$
so the claim is equivalent to $S\ge n_2$. Now $S$ is the positive root of $q(s)=s^2+(1-u)s-n_2$, and $q(n_2)=n_2(n_2-u)\le0$ because $u\ge n_2$. Hence $S\ge n_2$. The certificate confirms the identity numerically with margin `0x1.cd2aa1c7aee64p-54`.

(b) The radial window reduces to $1+k\tau\le D\le e^{k\tau}$ on each bin, checked with minimum gap $1.0\cdot10^{-10}$; the numerator of the first comparison function $F_1$ has maximal upper bound $-1.5007\cdot10^{-6}<0$; the second, $F_2(y)=(y+1)/(2y^4)$, is decreasing since $F_2'(y)=-(3y+4)/(2y^5)$; and the Robin numerator $5s^2+sp+4s$ is nonnegative.

(c) The angular window slack factors through an identity for a quantity $U_2$, verified symbolically, and the curvature constants are enclosed slab by slab.

(d) Put $E(t)=\int_0^1\sqrt{(1-v^2)/(1-tv^2)}\,dv$ and $R_0(t)=\big[(\pi/\sqrt2)(1-t)/E(t)\big]^{2/3}$. With $\eta=s_0 v$ ($s_0=\sqrt{t_*}$, $w=\mathrm{artanh}\,\eta$, $dw=s_0(1-t_* v^2)^{-1}\,dv$) and $q_1=2s_0[m^2+c^2(1-t_*)^2]$, the inequality $1-t_* v^2\ge 1-t_*$ gives $\frac{m^2}{1-t_*}+c^2(1-t_* v^2)\le \frac{q_1}{2s_0(1-t_*)^2}(1-t_* v^2)$, whence
$$I_\theta=\frac2\pi\int_0^{w_0}\sqrt{F(w)}\,dw\le\frac{\sqrt2}{\pi(1-t_*)}\,s_0^{3/2}\sqrt{q_1}\,E(t_*)=\frac{\sqrt2}{\pi(1-t_*)}\,a^{3/2}E(t_*),$$
and therefore $a\ge R_0(t_*)\,I_\theta^{2/3}$. Because the integrand of $E(t)$ is decreasing in $v\in[0,1]$, $E(t)$ is bounded above by a left Riemann sum with $N=4096$ cells (`code/polya_4d_lemma35_windows_cert.c`). Since $R_0$ is decreasing in $t$, right endpoints suffice. This gives
$$\begin{aligned}E(\tfrac18)&\le0.798406707895031, & E(\tfrac13)&\le0.823232697788123,\\ R_0(\tfrac18)&\ge1.809724644381199, & R_0(\tfrac13)&\ge1.479156078994349,\end{aligned}$$
and with the floors of Lemma 3.7, $a\ge1.928354496374184$ for $t\le\tfrac18$ and $a\ge1.517570964165007$ for $t\le\tfrac13$. $\square$

\begin{figure}[H]
\centering
\includegraphics[width=0.90\linewidth]{figures/fig2_halfinteger.pdf}
\caption{The oscillatory defect $\nu B(\nu)$ on the half integer rows $\nu=l+\tfrac12$ against the threshold $\tfrac14$. Every row $\nu\ge\tfrac32$ is certified below the threshold and is handled by Theorems A and B; the row $\nu=\tfrac12$ lies above it and is charged by the rectangle bound of Lemma 2.2 (Section 2).}
\end{figure}

<!-- audio-description
A line plot of the oscillatory defect nu times B(nu) against nu, with a horizontal threshold line at one quarter. The points at nu equal to three halves and above sit below the line, starting near 0.237 and rising slowly toward one quarter. A single point at nu equal to one half sits above the line at about 0.338.
-->


Figure 1 plots the oscillatory defect $\nu B(\nu)$ against the threshold $\tfrac14$. On the lattice $\nu=m+\tfrac12$ with $m\ge1$ the curve stays below the threshold, starting at $0.23693$ for $\nu=\tfrac32$ and creeping up towards $\tfrac14$ as $\nu$ grows. The single point above the line is $\nu=\tfrac12$, where the defect is $0.33839$; that row is the one charged by the rectangle bound of Lemma 2.2, so the defect bound is never needed there.

## Riccati comparison and the Robin term {#sec.l36}

Let $\mathrm{Ai},\mathrm{Bi}$ be the Airy functions [DLMF, 9.2]. For $\alpha\ge0$ put
$$\mathrm{lead}(\alpha)=\frac1\pi\arctan\frac{\beta_\alpha}{a_\alpha},\qquad a_\alpha=\pi(\mathrm{Bi}'(0)+\mathrm{Bi}(0)\alpha),\quad \beta_\alpha=\pi(-\mathrm{Ai}'(0)-\mathrm{Ai}(0)\alpha). \tag{3.1}$$
Since the Wronskian of $\mathrm{Ai},\mathrm{Bi}$ is $1/\pi$, $\mathrm{lead}$ is decreasing in $\alpha$.

**Lemma 3.6.** On every certified bin the Robin coefficient $\alpha$ at the turning point (the logarithmic derivative of the regular solution in the Airy variable) satisfies $\alpha\ge\rho_{\mathrm{lb}}+\varepsilon_{\mathrm{lo}}/10$, where $\rho_{\mathrm{lb}}$ is the certified value of a piecewise linear Riccati subsolution. Consequently $\mathrm{lead}(\alpha)\le\mathrm{lead}(\rho_{\mathrm{lb}}+\varepsilon_{\mathrm{lo}}/10)$.

*Proof.* On the forbidden side the logarithmic derivative solves the Riccati equation $\rho'=P(S_{\max}-u;\varepsilon)-\rho^2$. A piecewise linear function $r$ with nodes $r_i$ on slabs of width $h$ is a subsolution if
$$\frac{r_{i+1}-r_i}{h}\le\min P(\cdot;\varepsilon_{\mathrm{hi}})-\max(r_i,r_{i+1})^2$$
on every slab. By Gronwall's comparison $\rho(S_{\max})\ge r(S_{\max})=\rho_{\mathrm{lb}}$, and the Robin correction of Lemma 3.5(b) adds $\varepsilon_{\mathrm{lo}}/10$. The profiles are, for the Bessel comparison, $P=(e^{-x}-e^{-2x})/\varepsilon$; for the prolate radial problem, $P=\min\big(g(e^{-x}),g((1+x/2)^{-2})\big)/\varepsilon$ with $g(r)=r-r^2$; and for the angular regime B2 a product lower bound $P\ge f_1f_2f_3$. The Airy values at $0$ need $\Gamma(1/3)$, which Stirling's series with remainder encloses in $[2.678938534707163,\,2.678938534707971]$. $\square$

The certified values are: $\alpha_{\mathrm{airy}}\in[0.729011132947104,\,0.729011132947546]$; the Bessel table has 31 bins with minimum $\alpha$ $0.29365$ and maximum lead $0.0767155$; the prolate table has 210 bins with minimum $\alpha$ $0.3116685$ and maximum lead $0.0724235$; both tails have lead at most $-0.008530315882378$; the B1 half leads are $0.125994$ and $0.133510$, the B2 half leads $0.042960$ and $0.011438$, and the B2 tails $0.0038068$ and $0.0023403$ (for $t\le\tfrac13$ and $t\le\tfrac18$ respectively).

## Angular action floor {#sec.l37}

**Lemma 3.7.** For every angular state with index $k\ge1$ the angular action satisfies $I_\theta\ge1.039208065619$ when $t_*\le\tfrac13$ and $I_\theta\ge1.099921171274$ when $t_*\le\tfrac18$. In particular $I_\theta$ exceeds the floors $1.03203$ and $1.09519$ used in Theorem B.

*Proof.* Put $x=\mathrm{artanh}\,\eta$, $x_*=\mathrm{artanh}\,\eta_*$ ($\eta_*=\sqrt{t_*}$), $u=x/x_*$, and $s=\eta/\eta_*=\tanh(x)/\tanh(x_*)$. Then $S_{xx}+FS=0$ with $F=F(0)(1-s^2)(1-\sigma t_* s^2)$ ($\sigma\in[0,1)$) and $a=x_*\sqrt{F(0)}$. Because $x\mapsto\tanh(x)/x$ decreases on $(0,\infty)$, we have $s\ge u$ on $[0,x_*]$, so $1-s^2\le 1-u^2$ and $x_*^2 F\le a^2(1-u^2)$.

(i) A state with $k\ge1$ has a zero or is odd, so by min max it dominates the problem with $\varphi(0)=0$, giving $\int_0^1(\varphi'^2-a^2(1-u^2)\varphi^2)\,du\le\int_0^1(\varphi'^2-x_*^2 F\varphi^2)\,du\le0$.

(ii) Let $v$ solve $v''+A^2(1-u^2)v=0$, $v(0)=0$, $v'(0)=1$. Sturm comparison gives $v>0$ on the relevant interval. A Taylor series with $N=40$ terms and explicit remainder gives $v'(1;2.262)\ge0.000733438>0$, and Picone's identity then gives $a>2.262$. (The probe at $A=2.2632$ gives $-5.9\cdot10^{-5}$, so the bound is close to sharp.)

(iii) Changing variable to $s=\tanh(x)/\tanh(x_*)$ ($dx=\frac{\eta_*}{1-t_* s^2}\,ds$) gives $I_\theta=(2/\pi)a\frac{\eta_*}{x_*}\int_0^1\frac{\sqrt{(1-s^2)(1-\sigma t_* s^2)}}{1-t_* s^2}\,ds\ge(2/\pi)A\,J(t_*,1)$ with
$$J(t,1)=\frac{\sqrt t}{\mathrm{artanh}\sqrt t}\int_0^1\sqrt{\frac{1-s^2}{1-ts^2}}\,ds,$$
and the certificate bounds $J$ below by $0.721655$ for $t\le\tfrac13$ and by $0.763816$ for $t\le\tfrac18$, on $1024\times65536$ slabs. $\square$

## Oscillatory constants {#sec.p34}

Let $z$ be the Liouville variable of a row with turning point $y_*$, defined by $\tfrac23z^{3/2}=\int_{y_*}^y\sqrt Q$, and $\dot y=dy/dz$. Olver's error functional [Olv74, Chapter 11] is
$$\Delta=\dot y^{1/2}\frac{d^2}{dz^2}\dot y^{-1/2}. \tag{3.2}$$
A direct computation (checked in SymPy) gives
$$-\Delta\, z^{-1/2}\frac{dz}{dy}=t_1-t_2,\qquad t_1=\frac{5Q'^2-4QQ''}{16Q^{5/2}},\qquad t_2=\frac{5\sqrt Q}{36\Phi^2},\quad \Phi=\int_{y_*}^y\sqrt Q. \tag{3.3}$$

**Proposition 3.4.** The phase excess $\frac1\pi\int_{y_*}^{y_0}[t_1-t_2]_+\,dy$ is at most $C/m$ for the Bessel comparison, $C_{\mathrm{rad}}/m$ for prolate radial rows, $C_{B1}/m$ in the angular regime B1, and $C_{B2}/I$ in the angular regime B2, where
$$C=0.018904497492819111,\quad C_{\mathrm{rad}}=0.074249738351366459,$$
$$C_{B2}=0.12224542628875754\ (0.05739688318316398),\quad C_{B1}=0.47651443032576174\ (0.61640423127601562),$$
the values in brackets being those for $m\ge4$ with $T=\tfrac18$.

*Proof.* In Prüfer form (Section 4.2, T3) the phase obeys $(\theta-\omega)'=-\pi\Delta M^2\sin^2\theta$, and Nicholson's formula gives $\pi\sqrt z\,M^2\le1$. So the phase excess is at most $(1/\pi)\int[t_1-t_2]_+\,dy$. The radial integrand is first compared with a model in the variable $\tau$; the identity
$$t_{1,\tau}-t_{1,y}=\frac{d(w+1)(4-3d+dw)}{4\sqrt w(1+bw)^{1/2}(1+dw)^{3/2}}\ge0$$
(checked in SymPy) shows that the model dominates. Each integral is split into an inner part, bounded by outward interval quadrature over the parameter boxes (Bessel; radial $(\beta,\gamma)\in[0,1]^2$; B2 $(t_*,\sigma)\in[0,\tfrac13]\times[0,1]$; B1 $(t_*,\lambda)\in[\tfrac13,1]\times[0,1]$), and a tail beyond $K$, bounded by Bernstein's inequality for the polynomials in the integrand: $A\le\tfrac43(1+u)^{5/2}(1+v)^{3/2}$, $B\le\tfrac{21}{4}(1+u)^{5/2}(1+v)^{3/2}$, which gives
$$\mathrm{tail}_{\mathrm{rad}}=\frac1{8\pi}\Big(2C_A(K-1)^{-1/2}+\tfrac23C_B(K-1)^{-3/2}\Big).$$
For the radial constant the inner part is $0.0536551$ and the tail $0.0205946$. $\square$

The four certificates `lemma35_windows`, `lemma36_riccati`, `lemma37_angular_floor` and `prop34_osc` report PASS. The symbolic identities are checked by five SymPy scripts listed in Section 7.

# Theorems A and B {#sec.thmAB}

## Separated equations {#sec.sep}

In the coordinates of Section 1 a row of order $m=\nu$ separates as $G=\sqrt{r}\,R(\xi)S(\eta)$. Indeed $G=\sqrt r\,H$ turns $G''-(\nu^2-\tfrac14)r^{-2}G$ into $\sqrt r\,(H_{zz}+H_{rr}+r^{-1}H_r-\nu^2r^{-2}H)$, the three dimensional axisymmetric Laplacian of azimuthal order $m=\nu$, which separates in prolate spheroidal coordinates exactly. This gives the angular equation
$$\big((1-\eta^2)S'\big)'+\Big(\Lambda-c^2\eta^2-\frac{m^2}{1-\eta^2}\Big)S=0 \tag{4.1}$$
on $(-1,1)$, regular at $\pm1$, and the radial equation
$$\big((\xi^2-1)R'\big)'+VR=0,\qquad V=c^2\xi^2-\Lambda-\frac{m^2}{\xi^2-1},\qquad R(\xi_0)=0, \tag{4.2}$$
regular at $\xi=1$ [Wat44, AVV97, DLMF 30].

*Radial normal form.* Put $\xi=\cosh\mu$, $s=\sinh^2\mu$ and $y=\ln\tanh(\mu/2)$. Then (4.2) becomes
$$R_{yy}+Q(y)R=0,\qquad Q=c^2s(1+s)-\Lambda s-m^2. \tag{4.3}$$
$Q$ is a quadratic in $s$ with $Q(0)=-m^2<0$, so there is at most one turning point $y_*$, and the radial action is $\pi J=\int_{y_*}^{y_0}\sqrt Q\,dy$.

*Angular normal form.* Put $\eta=\tanh x$ and $w=\eta^2$. Then (4.1) becomes $S_{xx}+FS=0$ with
$$F=(\Lambda-c^2w)(1-w)-m^2=(t_*-w)\Big(\frac{m^2}{1-t_*}+c^2(1-w)\Big), \tag{4.4}$$
where $t_*\in(0,1)$ solves $c^2t+m^2/(1-t)=\Lambda$. With $x_*=\mathrm{artanh}\sqrt{t_*}$ and $E=\Lambda-m^2$, the angular action is $I_{\mathrm{cl}}=\frac2\pi\int_0^{x_*}\sqrt F\,dx$.

## Tools {#sec.tools}

**T1 (forbidden side).** On an interval where $Q<0$ a solution of (4.3) that vanishes at one end is convex away from zero and has no zero inside.

**T2 (Liouville transformation).** Define $z$ by $\tfrac23z^{3/2}=\int_{y_*}^y\sqrt Q$ (with the analytic continuation on the forbidden side) and $R=\dot y^{1/2}W$. Then $W_{zz}+zW=\Delta W$ with $\Delta$ as in (3.2), and $\pi J=\tfrac23Z^{3/2}$ at the endpoint $Z=z(y_0)$.

**T3 (Prüfer form).** Write $\mathrm{Ai}(-z)=M\sin\omega$, $\mathrm{Bi}(-z)=M\cos\omega$. Then $\omega_z=1/(\pi M^2)$ and $\omega(0)=\pi/6$. Writing $W=\rho\, M\sin\theta$, $W_z=\rho\,(M\sin\theta)'$ with the Airy pair, one gets
$$\theta_z=\frac1{\pi M^2}-\pi\Delta M^2\sin^2\theta, \tag{4.5}$$
and the number of zeros of $W$ in $(0,Z]$ is $\lfloor\theta(Z)/\pi\rfloor$.

**T4 (matching at the turning point).** If the regular solution enters $z=0$ with Robin coefficient $\alpha_R$ in the Airy variable, then $\theta(0)=\pi/6+\pi\,\mathrm{lead}(\alpha_R)$, and by Lemma 3.6 and the monotonicity of (3.1), $\theta(0)\le\pi/6+\pi\,\mathrm{lead}(\alpha_{\mathrm{lb}})$.

**T5 (Nicholson bounds).** Nicholson's formula gives $\pi\sqrt z\,M^2\le1$, $M_z/M\ge-1/(4z)$ and $\omega(z)\le\tfrac23z^{3/2}+\pi/4$ [DLMF 9.8, Olv74]. From (4.5),
$$\theta(Z)-\omega(Z)-\big(\theta(0)-\omega(0)\big)\le\int_{y_*}^{y_0}[t_1-t_2]_+\,dy\le\pi\,C_{\mathrm{rad}}/m$$
by (3.3) and Proposition 3.4.

## Theorem A: the radial count {#sec.thmA}

```{=latex}
\renewcommand{\thetheorem}{A}
\begin{theorem}[radial count]\label{thm:A}
```

For a row of order $m\ge\tfrac32$ and a fixed angular state with action $J$ defined by (4.3), the number of radial Dirichlet eigenvalues is at most
$$n_{\mathrm{rad}}\le\Big\lfloor J+\tfrac14+\mathrm{lead}(\alpha_{\mathrm{lb}})+\frac{C_{\mathrm{rad}}}{m}\Big\rfloor .$$

```{=latex}
\end{theorem}
\renewcommand{\thetheorem}{\arabic{theorem}}
```

<!-- statement
id: thm-A
label: PROVED
-->

```{=latex}
\begin{proof}
```

*Counting step.* By Hellmann Feynman, $d\Lambda/dc=2c\int\eta^2S^2/\int S^2<2c$, so as $c$ grows the zeros of the radial solution in $(1,\xi_0)$ move toward $\xi=1$ and enter only through $\xi_0$; at $c=0$ there are none. Hence $n_{\mathrm{rad}}$ equals the number of zeros of the regular solution in $(1,\xi_0]$, which by T1 all lie on the allowed side $y>y_*$. *Phase step.* By T3 the count is $\lfloor\theta(Z)/\pi\rfloor$. By T4 and T5,
$$\theta(Z)\le\omega(Z)+\theta(0)-\omega(0)+\pi C_{\mathrm{rad}}/m\le\tfrac23Z^{3/2}+\tfrac\pi4+\pi\,\mathrm{lead}(\alpha_{\mathrm{lb}})+\pi C_{\mathrm{rad}}/m ,$$
and $\tfrac23Z^{3/2}=\pi J$. Dividing by $\pi$ gives the claim. The lead used is the maximum over the bins of Lemma 3.6 whose lower end lies below $e_h=(4/m^2)^{1/3}$, and the certified safe maximum otherwise.

```{=latex}
\end{proof}
```


## Theorem B: the angular action {#sec.thmB}

```{=latex}
\renewcommand{\thetheorem}{B}
\begin{theorem}[angular action]\label{thm:B}
```

For a row of order $m\ge\tfrac32$ and the $l$th angular state, $l=0,1,2,\dots$,
$$I_{\mathrm{cl}}\ge l+\tfrac12-\mathrm{thmB}(m),$$
with the explicit allowance $\mathrm{thmB}(m)$ defined in Step 3. The row bounds use $\varepsilon_a=\mathrm{thmB}(m)+1/(4m)$.

```{=latex}
\end{theorem}
\renewcommand{\thetheorem}{\arabic{theorem}}
```

<!-- statement
id: thm-B
label: PROVED
-->

```{=latex}
\begin{proof}
```

*Step 1 (parity).* The angular problem is even in $\eta$. Apply T2 and T3 on the half line $x\ge0$ from the turning point $x_*$ inward to $x=0$, at Liouville coordinate $Z_0$. If $l$ is odd then $S(0)=0$ and $S$ has $j=(l-1)/2$ zeros in $(0,x_*)$, so $\theta(Z_0)=(j+1)\pi$. If $l$ is even then $S'(0)=0$, which in the Liouville variable reads $W_z/W=-1/(4Z_0)$ at $x=0$; with T5 this gives $\cot\theta\le0$, so $\theta(Z_0)\ge j\pi+\pi/2$ with $j=l/2$. In both cases $\theta(Z_0)\ge(l+1)\pi/2$.

*Step 2 (action).* By T4 and T5 applied on the half line, $\theta(Z_0)\le\pi I_{\mathrm{cl}}/2+\pi/4+\pi(\mathrm{lead}+\varepsilon_{\mathrm{osc}})$, so
$$I_{\mathrm{cl}}\ge l+\tfrac12-2(\mathrm{lead}+\varepsilon_{\mathrm{osc}}).$$

*Step 3 (regimes).* Let $T=\tfrac13$ for $m<4$ and $T=\tfrac18$ for $m\ge4$.

*Regime B1, $t_*\ge T$.* The forbidden side rate is $\varepsilon_A=2/\dot z$ with $\dot z=(\kappa m^2)^{1/3}$, $\kappa=2/\sqrt3$ or $2/7$. The curvature correction gives $\alpha_{\mathrm{lb}}=\rho_{\mathrm{lb}}-(\sqrt2/16)\varepsilon_{\mathrm{hi}}$, and the allowance is $b_1=2(h_{\max}+C_{B1}/m)$, with $h_{\max}$ the maximum of the certified half leads.

*Regime B2, $t_*\le T$, $l\ge1$.* Lemma 3.7 gives $I_{\mathrm{lb}}$, and Lemma 3.5(d) gives $a_{\mathrm{lb}}=\tfrac43I_{\mathrm{lb}}^{2/3}$ (or $\tfrac74I_{\mathrm{lb}}^{2/3}$). The allowance is $b_2=2(h_m+C_{B2}/I_{\mathrm{lb}})$, and the floor is improved by iterating $I_{\mathrm{lb}}\leftarrow\max(I_{\mathrm{lb}},\tfrac32-b_2)$ five times.

*Regime B2, $l=0$, $m<4$.* Here we take $\mathrm{thmB}\ge\tfrac12$, so the statement is trivial.

*Regime B2, $l=0$, $m\ge4$.* Lemma 4.1 below applies. Altogether $\mathrm{thmB}(m)=\max\big(b_1,b_2,\tfrac12-k_0(m)\big)$.

```{=latex}
\end{proof}
```


**Lemma 4.1 (bottom state).** Let $m\ge4$, $l=0$ and $t_*\le\tfrac18$. With $A=m+\tfrac32$, $K=1/(7\varphi_{\mathrm{ref}}^2)$ and $\varphi_{\mathrm{ref}}=\arcsin(1/\sqrt8)$,
$$I_{\mathrm{cl}}\ge k_0(m):=\inf_{c\ge0}\frac{\sqrt{A^2+c^2}-\tfrac32}{2\sqrt{c^2+Km^2}}\ \ge0.4537 .$$

*Proof.* (i) Put $\eta=\sin\varphi$ and $S=u\cos^{-1/2}\varphi$. Then (4.1) becomes $-u''+Vu=(\Lambda+\tfrac14)u$ on $(-\pi/2,\pi/2)$ with
$V=c^2\sin^2\varphi+(m^2-\tfrac14)/\cos^2\varphi$.

(ii) Let $\alpha=m+\tfrac12$, $\beta=\sqrt{(m+\tfrac32)^2+c^2}-(m+\tfrac32)$ and $w=\alpha\tan\varphi+\beta\sin\varphi\cos\varphi$. A direct computation (checked in SymPy) gives
$$V+w'-w^2=\alpha^2+\beta+\beta^2\sin^4\varphi\ \ge\ \alpha^2+\beta .$$

(iii) For $u$ in the form domain, $\int(u'^2+Vu^2)=\int\big((u'+wu)^2+(V+w'-w^2)u^2\big)$ after integration by parts, and the boundary terms vanish because $u=O(\cos^{m+1/2}\varphi)$. So $\Lambda+\tfrac14\ge\alpha^2+\beta$, that is $\Lambda\ge m(m+1)+\beta$, and $E=\Lambda-m^2\ge\sqrt{A^2+c^2}-\tfrac32$.

(iv) On $|\varphi|\le\varphi_{\mathrm{ref}}$ we have $\tan^2\varphi\le K\varphi^2$, since $\tan^2\varphi/\varphi^2$ is increasing and $\tan^2\varphi_{\mathrm{ref}}=\tfrac17$. As $t_*\le\tfrac18$ the classically allowed interval lies inside $|\varphi|\le\varphi_{\mathrm{ref}}$, where $\sin^2\varphi\le\varphi^2$. In the variable $\varphi$ the action is $\frac1\pi\int\sqrt{E-c^2\sin^2\varphi-m^2\tan^2\varphi}\,d\varphi$ over the allowed interval, and its integrand is at least $\sqrt{[E-a^2\varphi^2]_+}$ with $a=\sqrt{c^2+Km^2}$. The harmonic integrand vanishes first, so the action is at least $\frac1\pi\int_{-\sqrt E/a}^{\sqrt E/a}\sqrt{E-a^2\varphi^2}\,d\varphi=E/(2a)$, which with (iii) is the claim.

(v) *Numerics.* A forty term arcsine series at $0.35355339$ gives $K\le1.0939682$. Bisection over $c\in[0,40m]$, with a monotone tail for $c\ge40m$, gives the minimum $0.45373$, attained at $m=4$. The resulting allowance $\tfrac12-k_0\le0.0463$ is smaller than $b_2$. $\square$

**Integrality.** Nothing in Sections 3 and 4 uses that $m$ is an integer or a half integer. Row $\nu=\tfrac12$ is the rectangle row of Lemma 2.2, which in the certificates appears as the entry with $\varepsilon_a$ equal to that of the next row and an allowance of $2$. Dimension five, where the rows have integer order, is not claimed here.


# Assembly lemmas {#sec.assembly}

This section turns the row bounds of Theorems A and B into a bound for $N_4$. Throughout, $R=\sqrt\lambda$, $X=bR$, and the rows are $\nu\in\{\tfrac12,\tfrac32,\dots\}$ with weight $2\nu$. For a row of order $\nu\ge\tfrac32$ write $\varepsilon_r(\nu)=\mathrm{lead}(\alpha_{\mathrm{lb}})+C_{\mathrm{rad}}/\nu$ for the radial excess of Theorem A and $\varepsilon_a(\nu)=\mathrm{thmB}(\nu)+1/(4\nu)$ for the angular allowance of Theorem B. Put
$$c_\nu=\tfrac14+\varepsilon_r(\nu),\qquad \delta_\nu=\tfrac14-\varepsilon_r(\nu).$$
The certificates fix an odd integer $t_n\ge21$ and the switch row $\nu_s=t_n/2$; for $\nu\ge\nu_s$ Lemma 5.11 gives $\varepsilon_r(\nu)\le\varepsilon_r$ and $\varepsilon_a(\nu)\le\varepsilon_a$ with constants $\varepsilon_r,\varepsilon_a$ read from a table, and we write $\delta=\tfrac14-\varepsilon_r$. The constants are $C_4=1/(6\pi^2)$ and $\omega=4\pi/3$, and $\mathrm{area}_{\mathrm{lb}}$ denotes a certified lower bound for the area $|\partial E|$ of the boundary of $E$.

The row counts are controlled by two functions of the separation constant: the radial action $J$ and the angular action $I$. Their precise definitions, and the identity that ties them to the classically allowed area
$$A(\nu)=\frac1{4\pi}\int_M\Big(R^2-\frac{\nu^2}{r^2}\Big)_+\,dz\,dr, \tag{5.0}$$
are given in Section 5.3 (Lemmas 5.9 and 5.10), whose proofs do not use Sections 5.1 and 5.2.

## Finiteness, rows and the action area {#sec.as1}

**Lemma 5.1 (finiteness and Abel summation).** For every $\lambda$ only finitely many rows have $n_3(\nu;\lambda)\ge1$, each $n_3(\nu;\lambda)$ is finite, and for any numbers $c_\nu$ and any half integer $N$,
$$\sum_{\nu=1/2}^{N}2\nu\,c_\nu=(N+\tfrac12)^2c_N-\sum_{\nu=1/2}^{N-1}(\nu+\tfrac12)^2\,(c_{\nu+1}-c_\nu).$$

*Proof.* The operator in (1.2) has compact resolvent on the bounded domain $M$, so each $n_3(\nu;\lambda)$ is finite, and by Lemma 5.2 the rows with $\nu>X+\tfrac12$ are empty. The identity is summation by parts with the partial sums $S_\nu=\sum_{\mu\le\nu}2\mu=(\nu+\tfrac12)^2$. $\square$

**Lemma 5.2 (row floor).** The lowest eigenvalue of row $\nu$ satisfies $\lambda_{\nu,1}>(\nu^2-\tfrac14)/b^2$. Hence a row with $n_3(\nu;\lambda)\ge1$ has $\nu\le\sqrt{X^2+\tfrac14}\le X+\tfrac12$.

*Proof.* The quadratic form of (1.2) is $q(G)=\int_M|\nabla G|^2+(\nu^2-\tfrac14)r^{-2}G^2$. On $M$ we have $r<b$, so $(\nu^2-\tfrac14)r^{-2}>(\nu^2-\tfrac14)b^{-2}$ when $\nu\ge\tfrac32$, while the gradient term is positive for $G\ne0$. The min max principle gives the claim; for $\nu=\tfrac12$ it is trivial. $\square$

**Lemma 5.3 (midpoint rules).** (a) Let $Q$ be an interval of length $1$ with midpoint $m$, and let $f$ be $C^1$ on $Q$ with $f'$ of bounded variation. With $K(x)=\tfrac12(\tfrac12-|x-m|)^2$, so that $0\le K\le\tfrac18$ and $K$ vanishes at the ends,
$$\int_Q f-f(m)=\int_Q K\,df', \qquad\text{hence}\qquad f(m)-\int_Q f\le\tfrac18\mathrm{Var}^-(f';Q),$$
where $\mathrm{Var}^-$ is the negative variation.

(b) Let $f\in C^2[0,n]$ with $f''$ absolutely continuous, $n$ a positive integer. Let $K_3$ be the $1$ periodic function with $K_3(t)=u/24-u^3/6$, $u=1-t$, on $[\tfrac12,1]$ and $K_3(t)=-K_3(1-t)$ on $[0,\tfrac12)$. Then $|K_3|\le1/(72\sqrt3)$ and
$$\sum_{k=0}^{n-1}f(k+\tfrac12)-\int_0^nf=\tfrac1{24}\big(f'(0)-f'(n)\big)+\int_0^nK_3f'''.$$

*Proof.* (a) On the right half $[m,m+\tfrac12]$ write $f(x)-f(m)=\int_m^xf'$ and use Fubini: $\int_m^{m+1/2}(f(x)-f(m))\,dx=\int_m^{m+1/2}(m+\tfrac12-y)f'(y)\,dy$, and $m+\tfrac12-y=-K'(y)$ there. Integration by parts in the Lebesgue Stieltjes sense moves the derivative onto $f'$; the boundary terms cancel against those of the left half because $K$ vanishes at the ends and the two halves share $f'(m)$. This gives $\int_QK\,df'$. Splitting $df'=(df')^+-(df')^-$ and using $0\le K\le\tfrac18$ gives the inequality.

(b) On one cell $[0,1]$ put $E(f)=f(\tfrac12)-\int_0^1f+\tfrac1{24}(f'(1)-f'(0))$. It vanishes on $1$, $x$ and $x^2$ (for $x^2$: $\tfrac14-\tfrac13+\tfrac1{12}=0$). Taylor's formula with integral remainder therefore gives $E(f)=\int_0^1k\,f'''$ with
$$k(t)=\tfrac12(\tfrac12-t)_+^2-\tfrac16(1-t)^3+\tfrac1{24}(1-t).$$
The function $k(t)+k(1-t)$ is a quadratic on each half that vanishes at $t=0,\tfrac14,\tfrac12$, so it is zero, and $k=K_3$. On $[\tfrac12,1]$, $K_3=u(1-4u^2)/24\ge0$ with maximum at $u=1/(2\sqrt3)$, where it equals $u/36=1/(72\sqrt3)$. Summing the cell identities, the terms $\pm f'(k)/24$ at interior nodes telescope. $\square$

**Lemma 5.4 (action area and seam).** Let $f(\nu)=2\nu A(\nu)$ on $\nu\ge0$. Then $f(\tfrac12)\ge0$ and
$$\sum_{\nu\in\mathbb N+1/2}f(\nu)\le W_4+\frac{abR^2}{96}+\frac{aR}{6\pi},\qquad\text{hence}\qquad \sum_{\nu\ge3/2}2\nu A(\nu)\le W_4+\frac{aR}{6\pi}+\frac{abR^2}{48}.$$

*Proof.* *Step 1 (closed form).* Put $g(s)=(\tfrac12+s^2)\arccos s-\tfrac32s\sqrt{1-s^2}$ on $[0,1]$ and $h(s)=s\,g(s)$. The vertical extent of $M$ at height $r$ is $2a\sqrt{1-r^2/b^2}$, so
$$A(\nu)=\frac a{2\pi}\int_{\nu/R}^b\sqrt{1-r^2/b^2}\,\Big(R^2-\frac{\nu^2}{r^2}\Big)\,dr=\frac{abR^2}{2\pi}G(s),\qquad G(s)=\int_s^1\sqrt{1-t^2}\Big(1-\frac{s^2}{t^2}\Big)dt,$$
with $s=\nu/X$, and $A=0$ for $\nu\ge X$. Differentiating, $G'(s)=-2s\int_s^1\sqrt{1-t^2}\,t^{-2}\,dt=2s\arccos s-2\sqrt{1-s^2}=g'(s)$, and $G(1)=g(1)=0$, so $G=g$. Hence $f(\nu)=C\,h(\nu/X)$ with $C=ab^2R^3/\pi$, and $f=0$ for $\nu\ge X$.

*Step 2 (derivatives).* Let $\varphi(s)=s\arccos s-\sqrt{1-s^2}\le0$. Then $g'=2\varphi$, $g''=2\arccos s\ge0$ and $g\ge0$. For $h$,
$$h'=g+sg',\quad h''=6s\arccos s-4\sqrt{1-s^2},\quad h'''=6\arccos s-\frac{2s}{\sqrt{1-s^2}},\quad h''''=-\frac6{\sqrt{1-s^2}}-\frac2{(1-s^2)^{3/2}}<0,$$
with $h'(0)=\pi/4$, $h''(0)=-4$ and $h'''(0)=3\pi$. Since $h,h',h''$ vanish at $s=1$ and $h'''$ is integrable, the extension of $f$ by zero is $C^2$ with $f''$ absolutely continuous.

*Step 3 (total variation of $h'''$).* As $h''''<0$, $h'''$ decreases and has a single zero $s_1\approx0.853$, where $h''$ is maximal. Hence $\int_0^1|h'''|=2h''(s_1)-h''(0)-h''(1)=2h''(s_1)+4$. By Jordan's inequality $\arccos s\le\tfrac\pi2\sqrt{1-s^2}$, so $h''\le6s\arccos s\le3\pi s\sqrt{1-s^2}\le\tfrac{3\pi}2$. Therefore $\int_0^1|h'''|\le3\pi+4$ (the true value is about $5.45$).

*Step 4 (exact integral).* From $g''=2\arccos s$ and $g(1)=g'(1)=0$, $g(s)=2\int_s^1(t-s)\arccos t\,dt$. By Fubini $\int_0^1sg(s)\,ds=\tfrac13\int_0^1t^3\arccos t\,dt=\tfrac13\cdot\tfrac14\cdot\tfrac{3\pi}{16}=\tfrac\pi{64}$. Therefore $\int_0^\infty f=CX\pi/64=ab^3R^4/64=W_4$.

*Step 5 (midpoint sum).* Take an integer $n\ge X$ and apply Lemma 5.3(b) to $f$ on $[0,n]$. Since $f'(n)=0$ and $f'(0)=(C/X)(\pi/4)=abR^2/4$, the boundary term is $abR^2/96$. The kernel term is at most $\frac{3\pi+4}{72\sqrt3}\cdot\frac C{X^2}$ with $C/X^2=aR/\pi$, and $(3\pi+4)/(72\sqrt3)=0.1076\ldots<\tfrac16$. Finally $f(\tfrac12)\ge0$ can be dropped and $abR^2/96\le abR^2/48$. $\square$

*Row decomposition.* For a row of order $\nu\ge\tfrac32$ let $i_\nu(y)=\sup\{s: j(s)\ge y\}$ be the inverse of the nonincreasing function $j=J\circ I^{-1}$ of Lemma 5.9, let $J_0=J(\nu^2)$ be the value at the bottom of the angular range, $I_{\max}=I(L^*)$ the largest angular action, and $N_\nu=\lfloor J_0+c_\nu\rfloor$. Lemma 5.9b gives
$$n_3(\nu)\le A(\nu)-\delta_\nu I_{\max}+D_\nu+\tfrac18V_\nu+(\tfrac12+\varepsilon_a(\nu))N_\nu, \tag{5.1}$$
with the bottom defect $D_\nu=\int_0^{\delta_\nu}(I_{\max}-i_\nu)$ and the variation $V_\nu=\mathrm{Var}^-(i_\nu';[\delta_\nu,N_\nu+\delta_\nu])$. The five terms of (5.1), weighted by $2\nu$ and summed, are bounded by Lemmas 5.4, 5.5, 5.6, 5.7 and 5.8 in turn. For $\nu\ge\nu_s$ Lemma 5.11 replaces $\varepsilon_r(\nu),\varepsilon_a(\nu)$ by $\varepsilon_r,\varepsilon_a$; for $\frac32\le\nu<\nu_s$ the excess over these constants is paid by the explicit term $\mathrm{sm}$ of Lemma 5.8.

## The boundary, bottom, variation and column terms {#sec.as2}

**Lemma 5.5 (boundary term).** With $M_{\max}=2(X+1)$,
$$\sum_{\nu\ge3/2}2\nu\,\delta\,I_{\max}(\nu)\ \ge\ C_4\,\delta\,\mathrm{area}_{\mathrm{lb}}\,R^3-2\delta aR\,M_{\max}.$$

*Proof.* By Lemma 5.10, $2\nu I_{\max}(\nu)=\frac1\pi\int_{\partial M}h_r(\nu)\,ds$ with $h_r(\nu)=2\nu\sqrt{(R^2-\nu^2/r^2)_+}$, where $\partial M$ is the curved part of the boundary and $r=r(s)$. By Tonelli we may sum over $\nu$ under the integral.

(i) For fixed $r$, $h_r$ vanishes outside $[0,Rr]$, increases on $[0,p]$ and decreases on $[p,Rr]$ with $p=Rr/\sqrt2$, has maximum $h_r(p)=R^2r$, and $\int_0^{Rr}h_r\,d\nu=\tfrac23R^3r^2$ (substitute $\nu=ru$). Extend $h_r$ by $0$ to $\nu<0$. For a node $m\le p$, $h_r(m)\ge\int_{m-1}^mh_r$; for a node $m\ge p$, $h_r(m)\ge\int_m^{m+1}h_r$. If $m_L$ is the largest node $\le p$ and $m_R=m_L+1$, these intervals cover $(-\infty,m_L]$ and $[m_R,\infty)$ without overlap, so the node sum over $\nu\ge\tfrac12$ is at least $\tfrac23R^3r^2-\int_{m_L}^{m_R}h_r\ge\tfrac23R^3r^2-R^2r$. The node $\nu=\tfrac12$ contributes at most $R^2r$, hence $\sum_{\nu\ge3/2}h_r(\nu)\ge\tfrac23R^3r^2-2R^2r$.

(ii) The boundary of $E$ is the surface of revolution of $\partial M$, so $|\partial E|=\int_{\partial M}4\pi r^2\,ds$ and $\frac1\pi\cdot\frac23R^3\int_{\partial M}r^2\,ds=C_4|\partial E|R^3$. The certificate uses for $\mathrm{area}_{\mathrm{lb}}$ a left Riemann sum of this integral evaluated at the lower corner of the parameter box; since $|\partial E|$ increases in $a$ and in $b$, it is a lower bound on the whole box.

(iii) Parametrize $\partial M$ by $z\in[-a,a]$, $r=b\sqrt{1-z^2/a^2}$. Then $r\,ds=\sqrt{r^2+(rr')^2}\,dz$ and $r^2+(rr')^2=b^2-\frac{b^2}{a^2}\big(1-\frac{b^2}{a^2}\big)z^2\le b^2$ because $b\le a$, so $\int_{\partial M}r\,ds\le2ab$. The loss is at most $\frac1\pi\cdot2R^2\cdot2ab=\frac4\pi abR^2$.

Multiplying by $\delta>0$, the left side is at least $C_4\delta\,\mathrm{area}_{\mathrm{lb}}R^3-\frac4\pi\delta abR^2$, and $\frac4\pi\delta abR^2\le4\delta aR\,X\le4\delta aR(X+1)=2\delta aR\,M_{\max}$. $\square$

**Lemma 5.6 (bottom strip and curvature defect).** Let $\mathrm{bot}$ be the outward bound computed by the certifier `iv_bot_abel_2d` on a finite rectangle $[R_{\mathrm{lo}},R_{\mathrm{hi}}]$ of a strip. Then $\sum_{\nu\ge3/2}2\nu D_\nu\le\mathrm{bot}$ there, and for every $R\ge R_0$ on the strip $\sum_{\nu\ge3/2}2\nu D_\nu\le(A_0+B_0+S_1)(R/R_0)^3$ with the constants of the tail certificate `bot_tail_scaled`.

*Setup.* Write $\xi=\cosh\mu$, so $\xi_0=\cosh\mu_0$ with $\mu_0=\mathrm{atanh}\rho$, and let $\gamma=fR$. Then $F(\cosh\mu)=\Phi(\mu)=\gamma^2\cosh^2\mu-\nu^2/\sinh^2\mu$, which is increasing on $(0,\mu_0]$, and
$$J(L)=\frac1\pi\int_0^{\mu_0}\sqrt{(\Phi(\mu)-L)_+}\,d\mu .$$
The top of the angular range is $L^*=\Phi(\mu_0)=a^2R^2(1-e_2t^2)$ with $e_2=1-\rho^2$ and $t=\nu/(bR)$. For $0\le y\le\delta_\nu$ let $L_y$ be the separation constant with $J(L_y)=y$ and put $e_y=L^*-L_y\ge0$. The bottom defect is $D_\nu=\int_0^{\delta_\nu}(I(L^*)-I(L_y))\,dy$.

*Step A (slope of $I$).* Reducing the angular integral of Lemma 5.9 to Legendre form gives
$$I'(L)=\frac{K(k^2)}{\pi\sqrt{X_L}},\qquad X_L=\tfrac12\Big(L+C+\sqrt{(L-C)^2+4\nu^2C}\Big),\quad C=\gamma^2,\quad k^2=\frac{C(L-\nu^2)}{X_L^2},$$
where $K$ is the complete elliptic integral of the first kind. Using $K(k^2)\le\pi/(2\,\mathrm{AGM}(1,\sqrt{1-k^2}))$ and the elementary bound $k^2\le1-2q'/(M_x+q')$ for the endpoints $q'\le L\le M_x$ of the interval, the certifier computes an outward upper bound $T$ of $I'$ on $[L^*-e_{\max},L^*]$ (`T_exact`). Hence $I_{\max}-i_\nu(y)\le T\,e_y$ and $D_\nu\le T\int_0^{\delta_\nu}e_y\,dy$.

*Step B (window bound for $e_y$).* Fix a window width $w>0$ and let $\Delta=\Phi(\mu_0)-\Phi(\mu_0-w)$. If $e\le\Delta$, then on the window the integrand of $J(L^*-e)$ is at least $\sqrt{(e-S(\mu_0-\mu))_+}$ with $S$ an upper bound for $\Phi'$ there, so
$$J(L^*-e)\ge\frac2{3\pi}\,\frac{e^{3/2}}S,\qquad \tfrac12S\le abR^2+\frac{\nu^2\cosh x}{\sinh^3x}\quad(x=\mu_0-w).$$
Here $\Phi'\le S$ on $[\mu_0-w,\mu_0]$ because $\gamma^2\cosh\mu\sinh\mu\le abR^2$ and $\cosh x/\sinh^3x$ decreases. Inverting, $e_y\le(3\pi y)^{2/3}G_h^{2/3}$ with $G_h$ an outward bound for $S/2$. A direct computation gives $\Delta=\sinh w\,P(\rho)\big(a^2R^2+\nu^2/(\rho^2\sinh^2(\mu_0-w))\big)$ with $P(\rho)=2\rho\cosh w-(1+\rho^2)\sinh w$, which increases in $\rho$; the certifier checks $w<\mu_{0,\mathrm{lo}}$ and $P>0$ and computes $d_\star\le\Delta$. Since $y\mapsto e_y$ is increasing and continuous, if $e_y$ exceeded $\Delta$ for some $y\le\delta$, the first such $y'$ would give $\Delta\le c_d\,\mathrm{base}<d_\star\le\Delta$, a contradiction. So $e_y\le c_d\,\mathrm{base}$ on $[0,\delta]$ and $\int_0^\delta e_y\le c_y\,\mathrm{base}$, with $\mathrm{base}$ and $c_d,c_y$ computed by `window_base` and `bot_constants`.

*Step C (alternative bound).* If $e>\Delta$, the integrand of $J(L^*-e)$ is at least $\sqrt{e-\Delta}$ on the window, so $J\ge\frac1\pi w\sqrt{e-\Delta}$ and $e_y\le\Delta+(\pi y/w)^2\le d_s+(\pi y/w)^2$ with $d_s$ an outward bound for $\Delta$. Hence $e_y\le d_l=d_s+(\pi\delta/w)^2$ and $\int_0^\delta e_y\le\delta d_s+\pi^2\delta^3/(3w^2)$ (`alt_bound`). The certifier uses the smaller of the bounds of Steps B and C.

*Step D (summation).* For $\nu$ in slab $j$ of the variable $t=\nu/(bR)$ the steps above give $2\nu D_\nu\le MB_j$ for every $R$ in the rectangle. The cells $[t_\nu-1/(bR),t_\nu]$ are disjoint, nodes are assigned to slabs closed on the left, and $MB$ is extended by $MB_0$ for $t<0$. Then $MB_{j(\nu)}$ is at most $bR$ times the integral of the step function $MB$ over the cell plus the positive increments of $MB$ over the slabs the cell meets, and these ranges are disjoint. Rows with $\nu\ge bR$ are empty. Summing,
$$\sum_\nu2\nu D_\nu\le b_{\mathrm{ub}}R_{\mathrm{hi}}\,dt\sum_jMB_j+\mathrm{tv}^++MB_0\le2\Big(b_{\mathrm{ub}}R_{\mathrm{hi}}\,dt\sum_jMB_j+\mathrm{tv}^+\Big)+2MB_0=\mathrm{bot}.$$

*Tail.* Let $s=R/R_0\ge1$, with $R_0=320$ on the strips and $R_0\in\{4000,16000,46000\}$ on the needle runs. The integrals above are homogeneous: substituting $L\mapsto L/s^2$,
$$I'_R(L;C,\nu)=\tfrac1s\,I'_{R_0}(L/s^2;C/s^2,\nu/s). \tag{H}$$
Consequently $G_h\propto s^2$, $\mathrm{base}\propto s^{4/3}$, $\Delta\propto s^2$, $T\propto1/s$ and $MB\propto s^2$ at fixed $t$, while the number of rows per slab grows like $s$. This gives $\sum_{t\ge dt}\le s^3S_1$ with $S_1=b_{\mathrm{ub}}R_0\,dt\sum_jMB_j^{(0)}+MB_{10}+\mathrm{tv}_0$. The rows with $t<dt$ split into a piece $A$, bounded by $A_0s^3$ with $A_0=\delta a_{\mathrm{ub}}R_0(t_{0,\mathrm{hi}}b_{\mathrm{ub}}R_0+\tfrac12)^2$ using $D_\nu\le\delta I_{\max}\le\delta aR$, and a piece $B$, bounded by $B_0s^3$ with $B_0=MBB_0((dt-t_{0,\mathrm{lo}})b_{\mathrm{ub}}R_0+1)$. Every other error term is a polynomial of degree at most $2$ in $R$ with nonnegative coefficients: the seam $(aR/\pi+aR\cdot bR/8)/6+2\delta aR\,M_{\max}$, the top term $2\,\mathrm{top}_{\mathrm{hi}}(bR+\tfrac12)^2$, the linear term $\mathrm{sm}$, the variation term $\mathrm{tv}=X(XI_1+I_0)/(4\rho_{\mathrm{lo}})$ and the row $\tfrac12$ term $abR^2/(2\pi)$. So $\mathrm{err}_{\mathrm{nonbot}}(R)\le s^3E_0$, and
$$N_4\le W_4-R^3\Big(\kappa-\frac{E_0+A_0+B_0+S_1}{R_0^3}\Big)\qquad(R\ge R_0).$$
The certificate field `net2` repeats this with the bottom piece doubled, as a robustness margin. $\square$

**Lemma 5.7 (variation term).** $\tfrac18\sum_{\nu\ge3/2}2\nu V_\nu\le\mathrm{tv}=X(XI_1+I_0)/(4\rho_{\mathrm{lo}})$, where the certificate supplies a function $\mathcal V(t)\ge\sup_\rho\rho\,T_\rho(t)$ and numbers $I_0\ge\int_0^1\mathcal V$, $I_1\ge\int_0^1t\,\mathcal V$, with
$$T_\rho(t)=\int_{t^2}^1\frac{2\,\mathcal J(m)\,w_+}{S}\,du .$$
Here $s=At^2$ with $A=\rho^2/(1-\rho^2)$, and for $u\in(t^2,1)$
$$m=\frac{u(1-u)}{u+s},\quad c=\frac{u^2+s}{u+s},\quad \mathcal J=\frac{K(m)-E(m)}m,\quad w=\frac u{u^2+s}-\frac1{2(u+s)},\quad S=\int_0^{c_0}\frac{dx}{\sqrt{1-x^2}\sqrt{c+mx^2}},$$
with $c_0=\rho\sqrt{(u-t^2)/u}$ and $K,E$ the complete elliptic integrals.

The lemma follows from the row estimate
$$V_\nu\le T_\rho(t_\nu),\qquad t_\nu=\nu/(bR), \tag{5.7.1}$$
since the certificate (`code/polya_4d_tv_cert.c`) takes $\mathcal V$ nonincreasing and checks that $\tfrac18\sum_\nu2\nu\,T_\rho(t_\nu)\le\mathrm{tv}$ for every $\rho$ in the strip, using $T_\rho\le\mathcal V/\rho_{\mathrm{lo}}$ and comparing the row sum with $X\int_0^1(2Xt+1)\mathcal V\,dt$; rows with $t_\nu\ge1$ are empty.

*Proof of (5.7.1).* *Step 1.* Substituting $y$ for the variable $x$ in $S$ gives $S=\tfrac12\int_0^Yd\mu$ with $d\mu=dy/\sqrt{y(1+y)(c+y)}$ and $Y=A(u-t^2)/(u+s)$; moreover $\int_0^\infty d\mu=2K(m)$.

*Step 2.* Parametrize the separation constant by $L=C(1-u+s/u)$, $C=\gamma^2$. The radial integrand factors as $\Phi-L=C(x-p)(x-q)/(x-1)$ in the variable $x=\cosh^2\mu$, which gives $-J'(L)=S/(2\pi\gamma\sqrt q)$, and the angular side gives the analogous expression with $2K$. Hence $i'=-2K/S=-r(u)$ along the row, and $V_\nu\le\int(r_u)_+\,du$ over the range of $u$ swept by $[\delta,N_\nu+\delta]$, which lies in $(t^2,1)$; the cells start at $y=\delta>0$, so $r$ is finite there.

*Step 3.* Differentiate: $K_u=w(\mathcal J-K)$ and $S_u=B-\tfrac{wc}2\int_0^Y\frac{d\mu}{c+y}$ with $B\ge0$ the boundary contribution of $Y$. If $w\ge0$, then $S_u+wS\ge0$ and $r_u\le 2w\mathcal J/S$, which is the integrand of $T_\rho$. If $w<0$, the function $F(Y)=\int_0^Y\frac{d\mu}{c+y}\big/\int_0^Yd\mu$ is nonincreasing in $Y$, and differentiating $\int_0^\infty d\mu=2K(1-c)$ with respect to $c=1-m$ gives $\int_0^\infty\frac{d\mu}{c+y}=\frac{2(E-cK)}{mc}$, hence $F_\infty=(E-cK)/(mcK)$. Using $F(Y)\ge F_\infty$, $w<0$, and $\mathcal J-K=(cK-E)/m$ gives $\frac{K_u}{K}-\frac{S_u}{S}\le w\big(\frac{\mathcal J-K}{K}+c F(Y)\big)-\frac{B}{S}\le w\big(\frac{cK-E}{mK}+\frac{E-cK}{mK}\big)-\frac{B}{S}\le 0$, so $r_u\le0$. Integrating gives (5.7.1). $\square$

*Remark.* The corresponding step in [Per26] used a positivity $P_u\ge0$ that fails in four dimensions, for example at $\rho=0.98$, $t=0.01$, $u=0.025$; Step 3 avoids it. A high precision grid of $9\times8\times79$ points found no violation of (5.7.1); the proof above does not rely on it.

**Lemma 5.8 (column term).** Let $\mathrm{der}_\nu=\max(0,\varepsilon_r(\nu)-\varepsilon_r)$ and, for odd $t$, $\mathrm{dea}_t=\max(0,\varepsilon_a(t/2)-\varepsilon_a)$ and $\mathrm{dtop}_t=\max\big(0,(\tfrac12+\varepsilon_a(t/2))(\tfrac14+\varepsilon_r(t/2))-\mathrm{top}_{\mathrm{lo}}\big)$. Let $\mathrm{top}_{\mathrm{hi}}\ge(\tfrac12+\varepsilon_a)(\tfrac14+\varepsilon_r)$, $\mathrm{top}=2\,\mathrm{top}_{\mathrm{hi}}(X+\tfrac12)^2$ and
$$\mathrm{sm}=\sum_{\text{odd }t<t_n}t\Big[2\,\mathrm{der}_{t/2}\,aR+2\,\mathrm{dea}_t\,\frac X\pi+2\,\mathrm{dtop}_t\Big].$$
Then
$$\sum_{\nu\ge3/2}2\nu(\tfrac12+\varepsilon_a(\nu))N_\nu+\sum_{3/2\le\nu<\nu_s}2\nu\,\mathrm{der}_\nu I_{\max}\le C_4(\tfrac12+\varepsilon_a)\,\omega b^3R^3+\mathrm{top}+\mathrm{sm}.$$

*Proof.* (i) In the variable $w=\sqrt{\xi^2-1}$, with $\gamma w_0=X$ at the boundary, $J_0=J(\nu^2)$ becomes an integral of $\sqrt{t^2-s^2}/t$; using the antiderivative $\sqrt{t^2-s^2}-s\arccos(s/t)$ one finds
$$J_0=\frac X\pi\,\psi(\nu/X),\qquad \psi(s)=\sqrt{1-s^2}-s\arccos s .$$
Since $\psi'=-\arccos s\le0$ and $\psi(0)=1$, $J_0\le X/\pi$.

(ii) From $\int_0^1s\sqrt{1-s^2}=\tfrac13$ and $\int_0^1s^2\arccos s=\tfrac29$ we get $\int_0^1s\psi=\tfrac19$, hence $\int_0^\infty2\nu J_0\,d\nu=2X^2\cdot\frac X\pi\cdot\frac19=\frac{2b^3R^3}{9\pi}=C_4\,\omega b^3R^3$.

(iii) Let $g=s\psi$. Then $g'=\sqrt{1-s^2}-2s\arccos s$ and $g'''=(1-s^2)^{-3/2}+2(1-s^2)^{-1/2}>0$, so $g'$ is convex and $\mathrm{Var}^-(g')\le1-\min g'$. Jordan's inequality gives $s\arccos s\le\tfrac\pi2 s\sqrt{1-s^2}$, so $\min g'\ge-\tfrac\pi2$ (the true minimum is about $-0.4297$). Lemma 5.3(a), applied cell by cell to $\nu\mapsto2\nu J_0$, gives $\sum_\nu2\nu J_0\le C_4\omega b^3R^3+(2+\pi)X/(8\pi)$.

(iv) $N_\nu\ge1$ forces $J_0+c_\nu\ge1$, hence $\nu<X$, so $\sum_{N_\nu\ge1}2\nu\le(X+\tfrac12)^2$.

(v) $N_\nu\le J_0+c_\nu$. For $\nu\ge\nu_s$ the constants give $(\tfrac12+\varepsilon_a)(J_0+\tfrac14+\varepsilon_r)$; the $J_0$ part is (ii) plus $(\tfrac12+\varepsilon_a)(2+\pi)X/(8\pi)\le(\tfrac12+\varepsilon_a)X/2\le\mathrm{top}_{\mathrm{hi}}(X+\tfrac12)^2$, and the constant part is at most $\mathrm{top}_{\mathrm{hi}}(X+\tfrac12)^2$ by (iv). For $\nu<\nu_s$ the excess of $\varepsilon_a(\nu)$ over $\varepsilon_a$ costs at most $2\nu\,\mathrm{dea}\,X/\pi$, the excess of the product over $\mathrm{top}_{\mathrm{lo}}$ at most $2\nu\,\mathrm{dtop}$, and, since the half arc length of $\partial M$ is at most $\pi a$, Lemma 5.10 gives $I_{\max}\le aR$, so the radial excess costs at most $2\nu\,\mathrm{der}_\nu aR$. Each of these is at most half of the corresponding summand of $\mathrm{sm}$. $\square$

## The action area identity {#sec.as3}

The row decomposition (5.1) rests on one exact identity: the action area $A(\nu)$ of a row equals the area under the classical action map built from the two integrals that Theorems A and B bound. It is proved below by a change of variables, Tonelli's theorem and a Beta integral, for every real $\nu>0$ and every $a>b>0$. No integrability of a flow, no invariant torus and no regularity of the potential $\nu^2/r^2$ at $r=0$ is needed.

*Setting.* Let $f=\sqrt{a^2-b^2}>0$ be the focal half distance, $\xi_0=a/f>1$ and $\gamma=fR$ (the constant $c$ of Section 4). For real $\nu>0$ put
$$F(\xi)=\gamma^2\xi^2-\frac{\nu^2}{\xi^2-1}\ (1<\xi<\xi_0),\qquad G(\eta)=\gamma^2\eta^2+\frac{\nu^2}{1-\eta^2}\ (-1<\eta<1),$$
$$J(L)=\frac1\pi\int_1^{\xi_0}\frac{\sqrt{(F(\xi)-L)_+}}{\sqrt{\xi^2-1}}\,d\xi,\qquad I(L)=\frac1\pi\int_{-1}^1\frac{\sqrt{(L-G(\eta))_+}}{\sqrt{1-\eta^2}}\,d\eta .$$
For $r\in(0,b)$ the $z$ section of $M$ has length $w(r)=2a\sqrt{1-r^2/b^2}$, so by Fubini $A(\nu)=\frac1{4\pi}\int_{\nu/R}^bw(r)(R^2-\nu^2/r^2)\,dr$, the form used in Lemma 5.4. With $\xi=\cosh\mu$, $\pi J(L)=\int\sqrt{\gamma^2\cosh^2\mu-L-\nu^2/\sinh^2\mu}\,d\mu$ over the allowed set, which is the radial action of (4.3) with $\Lambda=L$. Since $(L-\gamma^2\eta^2)(1-\eta^2)-\nu^2=(1-\eta^2)(L-G(\eta))$, $I(L)$ is the angular action $I_{\mathrm{cl}}$ of (4.4) with $\Lambda=L$.

**Step 1 (shape of $F,G,J,I$).** $F'(\xi)=2\xi\big(\gamma^2+\nu^2/(\xi^2-1)^2\big)>0$, $F\to-\infty$ as $\xi\to1^+$, and $L^*:=F(\xi_0)=\sup F$. $G$ is even, decreasing on $(-1,0]$ and increasing on $[0,1)$, with $\min G=G(0)=\nu^2$ and $G\to+\infty$ at $\eta=\pm1$. Both weights are integrable, with integrals $\mathrm{arcosh}\xi_0$ and $\pi$. Since $|\sqrt{x_+}-\sqrt{y_+}|\le\sqrt{|x-y|}$,
$$|J(L)-J(L')|\le\sqrt{|L-L'|}\,\mathrm{arcosh}(\xi_0)/\pi,\qquad |I(L)-I(L')|\le\sqrt{|L-L'|},$$
so $J$ and $I$ are continuous. $J$ is nonincreasing, positive for $L<L^*$ and zero for $L\ge L^*$. $I$ vanishes for $L\le\nu^2$ and is strictly increasing on $[\nu^2,\infty)$, because for $L'>L\ge\nu^2$ the integrand of $I(L')$ exceeds that of $I(L)$ on the nonempty open set $\{G<L'\}$.

**Step 2 ($I$ is the integral of its density).** For real $t$ put
$$i(t)=\frac1{2\pi}\int_{-1}^1(t-G(\eta))_+^{-1/2}(1-\eta^2)^{-1/2}\,d\eta,$$
with $(x)_+^{-1/2}=0$ for $x\le0$. For every $L$ and $\eta$, $\int_{-\infty}^L\tfrac12(t-G)_+^{-1/2}\,dt=\sqrt{(L-G)_+}$. The integrand is nonnegative and jointly measurable, so Tonelli gives $\int_{-\infty}^Li(t)\,dt=I(L)$. Hence $I$ is absolutely continuous, $I'=i$ almost everywhere, and $i=0$ on $(-\infty,\nu^2]$.

**Step 3 (meridian coordinates).** Let $\Phi(\xi,\eta)=(z,r)=\big(f\xi\eta,\ f\sqrt{(\xi^2-1)(1-\eta^2)}\big)$ on $Q=(1,\xi_0)\times(-1,1)$. Then $\Phi$ is a $C^1$ bijection of $Q$ onto $M$. Indeed, given $(z,r)$ with $r>0$, the function $h(\xi)=z^2/(f^2\xi^2)+r^2/(f^2(\xi^2-1))$ decreases strictly on $(1,\infty)$ from $+\infty$ to $0$, so $h(\xi)=1$ has exactly one root; then $\eta=z/(f\xi)$ is forced and $1-\eta^2=r^2/(f^2(\xi^2-1))>0$. Since $f\xi_0=a$ and $f^2(\xi_0^2-1)=b^2$, the point lies in $M$ if and only if $h(\xi_0)<1$, that is, if and only if the root is below $\xi_0$. The Jacobian is
$$|\det D\Phi|=\frac{f^2\big(\eta^2(\xi^2-1)+\xi^2(1-\eta^2)\big)}{\sqrt{(\xi^2-1)(1-\eta^2)}}=\frac{f^2(\xi^2-\eta^2)}{\sqrt{(\xi^2-1)(1-\eta^2)}}>0 .$$

**Step 4 (separation).** From $\xi^2-\eta^2=(\xi^2-1)+(1-\eta^2)$,
$$f^2(\xi^2-\eta^2)\Big(R^2-\frac{\nu^2}{r^2}\Big)=\gamma^2(\xi^2-\eta^2)-\nu^2\Big(\frac1{\xi^2-1}+\frac1{1-\eta^2}\Big)=F(\xi)-G(\eta)$$
at $(z,r)=\Phi(\xi,\eta)$. The positive parts match, and the change of variables formula for nonnegative functions gives
$$\int_M\Big(R^2-\frac{\nu^2}{r^2}\Big)_+dz\,dr=\int_Q\frac{(F(\xi)-G(\eta))_+}{\sqrt{(\xi^2-1)(1-\eta^2)}}\,d\xi\,d\eta<\infty .$$

**Step 5 (Beta integral).** For real $p<q$ the substitution $t=p+(q-p)u$ gives $\int_p^q\sqrt{q-t}/\sqrt{t-p}\,dt=(q-p)B(\tfrac12,\tfrac32)=\tfrac\pi2(q-p)$. Hence, for all real $p,q$, $\int_{\mathbb R}\sqrt{(q-t)_+}\,(t-p)_+^{-1/2}\,dt=\tfrac\pi2(q-p)_+$.

**Lemma 5.9 (action area identity).** For every real $\nu>0$ and $R>0$,
$$\int_{\mathbb R}J(t)\,i(t)\,dt=A(\nu).$$
Let $I_{\max}=I(L^*)$ and define $j(s)=J(I^{-1}(s))$ for $0<s<I_{\max}$, with $I^{-1}$ the inverse of $I$ on $[\nu^2,L^*]$, $j(s)=J(\nu^2)$ for $s\le0$ and $j(s)=0$ for $s\ge I_{\max}$. Then $j$ is continuous and nonincreasing and $A(\nu)=\int_0^{I_{\max}}j(s)\,ds$. (If $L^*\le\nu^2$ then $I_{\max}=0=A(\nu)$.)

*Proof.* All integrands are nonnegative and measurable, so by Tonelli, Step 5 and Step 4,
$$\int Ji\,dt=\frac1{2\pi^2}\int_Q\frac{\int\sqrt{(F-t)_+}\,(t-G)_+^{-1/2}dt}{\sqrt{(\xi^2-1)(1-\eta^2)}}\,d\xi\,d\eta=\frac1{4\pi}\int_Q\frac{(F-G)_+}{\sqrt{(\xi^2-1)(1-\eta^2)}}\,d\xi\,d\eta=A(\nu).$$
For the second form, $i=0$ on $(-\infty,\nu^2]$ and $J=0$ on $[L^*,\infty)$, so $\int Ji\,dt=\int_{\nu^2}^{L^*}J\,I'\,dt$. On $[\nu^2,L^*]$ the function $I$ is absolutely continuous and strictly increasing from $0$ to $I_{\max}$, and $j$ is continuous and bounded, so the change of variables formula for absolutely continuous monotone maps gives $\int_{\nu^2}^{L^*}j(I(t))I'(t)\,dt=\int_0^{I_{\max}}j(s)\,ds$, with $j(I(t))=J(t)$. Finally $j$ is nonincreasing as the composition of $J$ with the increasing $I^{-1}$, and continuous at $0$ and at $I_{\max}$ because $J(L^*)=0$. $\square$

**Corollary 5.9a (transfer to the action map).** For every real $\nu\ge\tfrac32$ and every $l\ge0$, with $s_l=l+\tfrac12-\varepsilon_a(\nu)$ and $\Lambda_{\nu,l}$ the $l$th angular eigenvalue,
$$J(\Lambda_{\nu,l})\le j(s_l)\qquad\text{and}\qquad n_{\mathrm{rad}}(\nu,l)\le\big\lfloor j(s_l)+c_\nu\big\rfloor .$$

*Proof.* The angular quadratic form $\int(1-\eta^2)S'^2+GS^2$ is at least $\nu^2\int S^2$, so $\Lambda_{\nu,l}\ge\nu^2$ and $J(\Lambda_{\nu,l})\le J(\nu^2)=j(s)$ for $s\le0$; this settles $s_l\le0$. Let $s_l>0$. Theorem B gives $I(\Lambda_{\nu,l})\ge l+\tfrac12-\mathrm{thmB}(\nu)\ge s_l$. If $s_l\ge I_{\max}$, strict monotonicity of $I$ on $[\nu^2,\infty)$ gives $\Lambda_{\nu,l}\ge L^*$, so $J(\Lambda_{\nu,l})=0=j(s_l)$. If $0<s_l<I_{\max}$, put $t_l=I^{-1}(s_l)\in(\nu^2,L^*)$; then $I(\Lambda_{\nu,l})\ge I(t_l)$ forces $\Lambda_{\nu,l}\ge t_l$, and $J(\Lambda_{\nu,l})\le J(t_l)=j(s_l)$. The second inequality is Theorem A, whose radial action is $J(\Lambda_{\nu,l})$, together with the monotonicity of the floor. $\square$

**Lemma 5.9b (row decomposition).** Let $\nu\ge\tfrac32$ with $c_\nu\in(0,1)$ and $\delta_\nu>0$. Let $i_\nu(y)=\sup\{s:j(s)\ge y\}$ for $0<y\le J_0=J(\nu^2)$ and $i_\nu=0$ above $J_0$, and $N_\nu=\lfloor J_0+c_\nu\rfloor$. Then
$$n_3(\nu)\le\sum_{n=1}^{N_\nu}i_\nu(n-c_\nu)+(\tfrac12+\varepsilon_a(\nu))N_\nu\le A(\nu)-\delta_\nu I_{\max}+D_\nu+\tfrac18V_\nu+(\tfrac12+\varepsilon_a(\nu))N_\nu,$$
with $D_\nu$ and $V_\nu$ as in (5.1). In particular (5.1) holds.

*Proof.* By Corollary 5.9a, $n_3(\nu)=\sum_ln_{\mathrm{rad}}(\nu,l)\le\sum_{l\ge0}\lfloor j(s_l)+c_\nu\rfloor$. As $j\ge0$, $\lfloor j(s_l)+c_\nu\rfloor=\#\{n\ge1:j(s_l)\ge n-c_\nu\}$, and $n-c_\nu>0$. Since $j$ is continuous, nonincreasing, equal to $J_0$ on $(-\infty,0]$ and to $0$ on $[I_{\max},\infty)$, for $0<y\le J_0$ the set $\{s:j(s)\ge y\}$ is $(-\infty,i_\nu(y)]$ with $0\le i_\nu(y)\le I_{\max}$, and for $y>J_0$ it is empty. Exchanging the two finite sums,
$$n_3(\nu)\le\sum_{n=1}^{N_\nu}\#\{l\ge0:\ l+\tfrac12-\varepsilon_a(\nu)\le i_\nu(n-c_\nu)\},$$
and each count is at most $i_\nu(n-c_\nu)+\tfrac12+\varepsilon_a(\nu)$. This is the first inequality. For the second, the node $n-c_\nu$ is the midpoint of the cell $[n-1+\delta_\nu,n+\delta_\nu]$, and the cells $n=1,\dots,N_\nu$ tile $[\delta_\nu,N_\nu+\delta_\nu]$. Because $i_\nu$ is extended by $0$ above $J_0$, its derivative $i_\nu'$ jumps upward from $i_\nu'(J_0^-)<0$ to $0$ at $J_0$; this positive point mass in $i_\nu''$ adds zero negative variation. Applying the BV midpoint formula of Lemma 5.3(a) on each cell $[n-1+\delta_\nu,n+\delta_\nu]$ therefore gives $i_\nu(m)-\int_{\mathrm{cell}}i_\nu\le\tfrac18\mathrm{Var}^-(i_\nu';\mathrm{cell})$ whenever $i_\nu'$ has bounded variation there (otherwise the right side is $+\infty$). Summing and using
$$\int_{\delta_\nu}^{N_\nu+\delta_\nu}i_\nu\le\int_0^{J_0}i_\nu-\int_0^{\delta_\nu}i_\nu,\qquad\int_0^{J_0}i_\nu=\int_0^{I_{\max}}j=A(\nu),\qquad\int_0^{\delta_\nu}i_\nu=\delta_\nu I_{\max}-D_\nu,$$
where the middle identity is the layer cake formula and Lemma 5.9, gives the second inequality. When $N_\nu=0$ the bound reads $n_3(\nu)=0$. $\square$

**Lemma 5.10 (boundary action).** For real $\nu>0$,
$$I_{\max}=\frac1\pi\int_{\partial M,\,r>0}\sqrt{\Big(R^2-\frac{\nu^2}{r^2}\Big)_+}\,ds,$$
with $ds$ the Euclidean arclength of the elliptic arc $\partial M$ in the $(z,r)$ half plane.

*Proof.* The arc is $\eta\mapsto\Phi(\xi_0,\eta)$, $\eta\in(-1,1)$, with speed squared $f^2\xi_0^2+f^2(\xi_0^2-1)\eta^2/(1-\eta^2)=f^2(\xi_0^2-\eta^2)/(1-\eta^2)$. Step 4 at $\xi=\xi_0$ gives $L^*-G(\eta)=f^2(\xi_0^2-\eta^2)(R^2-\nu^2/r^2)$, so $\sqrt{(L^*-G)_+}\,(1-\eta^2)^{-1/2}d\eta=\sqrt{(R^2-\nu^2/r^2)_+}\,ds$. Integrate and divide by $\pi$. $\square$

Summed with weight $2\nu$, the leading order of $\sum_\nu2\nu I_{\max}(\nu)$ is $\frac1\pi\int_{\partial M}\int_0^{Rr}2\nu\sqrt{R^2-\nu^2/r^2}\,d\nu\,ds=\frac2{3\pi}R^3\int_{\partial M}r^2ds=C_4|\partial E|R^3$, since $|\partial E|=\int_{\partial M}4\pi r^2ds$. This is the source of the gain $C_4\delta\,\mathrm{area}_{\mathrm{lb}}R^3$ in Lemma 5.5.

## The envelope of the allowances {#sec.as4}

**Lemma 5.11 (monotone envelope).** Let $t_n$ be the split index of the certificates. For every half integer $\nu\ge t_n/2$, including every $\nu>100$ beyond the tables, Theorem A holds at order $\nu$ with $\varepsilon_r=\mathrm{EPS\_R}[t_n]$ in place of $\varepsilon_r(\nu)$, and Theorem B holds with $\varepsilon_a=\mathrm{EPS\_A}[t_n]$ in place of $\varepsilon_a(\nu)$. The bound of Lemma 5.9b is nondecreasing in $\varepsilon_r(\nu)$ and $\varepsilon_a(\nu)$ (a larger $\varepsilon_r(\nu)$ raises $c_\nu$ and $N_\nu$ and lowers $\delta_\nu$; a larger $\varepsilon_a(\nu)$ raises the column term), so the replacement keeps (5.1) valid.

*Notation.* The C99 functions `eps_r(j)`, `thmB(j)` and `eps_a(j)` of `code/polya_4d5d_eps_c99.c` evaluate the allowances of Theorems A and B at $m=j/2$ with outward rounding, and the header `code/polya_4d5d_hf_eps_c99.h` stores $\mathrm{EPS\_R}[j]=\texttt{eps\_r}(j)(1+2^{-50})$ and $\mathrm{EPS\_A}[j]=\texttt{eps\_a}(j)(1+2^{-50})$.

- *Radial.* $e(m)=(4/m^2)^{1/3}$. The bins of Theorem A are $[C_i,C_{i+1}]/1000$, $i=0,\dots,N_{\mathrm{pro}}-1$, with integers $0=C_0<C_1<\dots<C_{N_{\mathrm{pro}}}=8000$. The proof of Theorem A at order $m$ bounds the lead by the largest certified lead over the bins with $C_i/1000<e(m)$, and by the certified safe maximum on any part of $[0,e(m)]$ these bins leave uncovered; the remainder is $C_{\mathrm{rad}}/m$.
- *Angular, $m\ge4$.* $e_B(m)=2/((2/7)m^2)^{1/3}$. $b_1$ uses the largest certified half lead over the B1 bins with lower end at most $e_B(m)$, plus $C_{B1}/m$, doubled. $b_2$ is the bootstrap of Regime B2 started from the floor $I_{\mathrm{lb}}$ of Lemma 3.7 with $a_{\mathrm{lb}}=\tfrac74I_{\mathrm{lb}}^{2/3}$. The bottom state uses $\tfrac12-k_0(m)$ from Lemma 4.1. The allowance is $\max(b_1,b_2,\tfrac12-k_0(m))+1/(4m)$.

*Proof.* Fix $t_n$ and a half integer $\nu\ge m_0:=t_n/2$.

(a) *Regime.* The certificates take $t_n$ odd and at least $21$, so $m_0\ge10>4$ and both $m_0$ and $\nu$ lie in the branch $m\ge4$ of Theorem B.

(b) *Radial term.* $e(m)$ is decreasing, so $e(\nu)\le e(m_0)\le e_h$, the computed upper end of $e(m_0)$. The code at $j=t_n$ selects a bin when $C_i=0$ or when it is not certain that $C_i/1000\ge e_h$, so every bin needed at $\nu$ is selected at $t_n$. If the bins with $C_i/1000<e(\nu)$ do not cover $[0,e(\nu)]$, they are all the bins, $C_{N_{\mathrm{pro}}}/1000<e_h$, and the code also adds the safe maximum. Finally $C_{\mathrm{rad}}/\nu\le C_{\mathrm{rad}}/m_0$, which the code rounds up. Hence the radial allowance at $\nu$ is at most $\mathrm{EPS\_R}[t_n]$.

(c) *Term $b_1$.* $e_B$ is decreasing, so $e_B(\nu)\le e_B(m_0)$, and the code at $t_n$ selects every bin whose lower end is not certainly above the computed upper end of $e_B(m_0)$; it also checks that the selected bins cover $[0,e_B(m_0)]$. With $C_{B1}/\nu\le C_{B1}/m_0$ this gives $b_1(\nu)\le b_1(m_0)$.

(d) *Term $b_2$.* The bootstrap for $m\ge4$ uses only $I_{\mathrm{lb}}$, $a_{\mathrm{lb}}$, the tables of Lemma 3.5 and the constant $C_{B2}$. None of these depends on $m$, so $b_2$ is the same number at every $m\ge4$.

(e) *Bottom state.* Put $c=ms$ and $\alpha=3/(2m)$ in the quotient of Lemma 4.1. It becomes $h(\alpha,s)/(2\sqrt{s^2+K})$ with $h=\sqrt{(1+\alpha)^2+s^2}-\alpha$, and $\partial h/\partial\alpha=(1+\alpha)/\sqrt{(1+\alpha)^2+s^2}-1\le0$. As $\alpha$ decreases in $m$, the quotient is nondecreasing in $m$ for each $s\ge0$, hence so is its infimum $k_0(m)$, and $\tfrac12-k_0(\nu)\le\tfrac12-k_0(m_0)$. The code computes a lower bound for $k_0(m_0)$ and checks that $b_2\ge\tfrac12-k_0(m_0)$. The infimum is taken over a compact set because for $c\ge\tfrac32$ the factor $(c-\tfrac32)/\sqrt{c^2+Km^2}$ is increasing in $c$, its derivative having numerator $Km^2+\tfrac32c>0$.

(f) $1/(4\nu)\le1/(4m_0)$.

By (c) to (f) the angular allowance at $\nu$ is at most $\mathrm{EPS\_A}[t_n]$. No step uses an upper limit on $\nu$. $\square$

*Checks.* The script `code/polya_4d_eps_envelope_check.py` (exit $0$, about $0.3$ s) verifies, from the source of the C99 file: E1, the bin predicates, the coverage lines, the formulas for $e(m)$, $e_B(m)$ and $b_1$, that no identifier of the B2 loop depends on $m$, and the bottom state check; E2 and E3, the two derivative signs, the substitution identity and the formula for $\partial h/\partial\alpha$, in SymPy; E4, the lower bound $t_n\ge21$; E5, as an independent sanity check, that the stored tables satisfy $\mathrm{EPS\_R}[j+2]\le\mathrm{EPS\_R}[j]$ and $\mathrm{EPS\_A}[j+2]\le\mathrm{EPS\_A}[j]$ for $20\le j\le198$, by exact rational comparison.

# Master inequality and regime cover {#sec.master}

Since $N_4$ and $W_4$ are both invariant under $(a,b,\lambda)\mapsto(sa,sb,s^{-2}\lambda)$, it suffices to treat the normalisation $ab^3=1$, in which $|E|=\omega_4$, $W_4(\lambda)=\lambda^2/64$, $a=\rho^{-3/4}$ and $b=\rho^{1/4}$ with $\rho=b/a\in(0,1]$. The parameter plane is $(\rho,\lambda)\in(0,1]\times[0,\infty)$.

## The master inequality {#sec.thm61}

For a rectangle $[R_{\mathrm{lo}},R_{\mathrm{hi}}]$ in $R$ at fixed $\rho$ band, let $\kappa_{\mathrm{lo}}$ be the certified lower bound of the boundary gain of Lemma 5.5, $\mathrm{err}_{\mathrm{nonbot}}$ the sum of the outward bounds of Lemmas 5.4, 5.7, 5.8, 2.2 and of the top and linear terms of Lemma 5.3, and $\mathrm{bot}$ the bound of Lemma 5.6. Put
$$\mathrm{net}=\kappa_{\mathrm{lo}}R_{\mathrm{lo}}^3-(\mathrm{err}_{\mathrm{nonbot}}+\mathrm{bot}).$$

```{=latex}
\renewcommand{\thetheorem}{6.1}
\begin{theorem}[master inequality]\label{thm:6-1}
```

On every certified high frequency rectangle $[R_{\mathrm{lo}},R_{\mathrm{hi}}]$ of the 992 strips and of the needle runs, $N_4(R^2)\le W_4(R^2)-\mathrm{net}$ with $\mathrm{net}>0$. For every $R\ge R_0$ on a strip or needle run,
$$N_4(R^2)\le W_4(R^2)-R^3\Big(\kappa-\frac{E_0+A_0+B_0+S_1}{R_0^3}\Big),$$
and the bracket is certified positive. Hence $N_4\le W_4$ on the whole high frequency range.

```{=latex}
\end{theorem}
\renewcommand{\thetheorem}{\arabic{theorem}}
```

<!-- statement
id: thm-6-1
label: PROVED
-->

```{=latex}
\begin{proof}
```

Fix a rectangle. By Lemma 5.1 the count is a finite sum over rows; split it at $\nu_s=t_n/2$ and apply Abel summation. The row $\nu=\tfrac12$ is bounded by Lemma 2.2. Each row $\nu\ge\tfrac32$ is bounded by Theorems A and B, with the allowances of Lemma 5.11 above $\nu_s$, and Lemma 5.9b writes the result as $2\nu A(\nu)$ plus the boundary action of Lemma 5.10 plus explicit remainders. Lemma 5.4 replaces the sum of $2\nu A(\nu)$ by the Weyl term $W_4$ minus the seam correction, and Lemma 5.5 extracts the gain $\kappa R^3$ from the boundary action. The remainders are the bottom strip and curvature defect (Lemma 5.6), the variation term (Lemma 5.7), the column term (Lemma 5.8) and the midpoint and row floor errors (Lemmas 5.2 and 5.3). Every bound is monotone in $R$ in the direction used, so evaluating gains at $R_{\mathrm{lo}}$ and losses at $R_{\mathrm{hi}}$, with outward rounding, gives $N_4\le W_4-\mathrm{net}$ on the rectangle. The certifier performs exactly this evaluation. For $R\ge R_0$ the tail part of Lemma 5.6 bounds every error term by $s^3$ times its value at $R_0$, $s=R/R_0$, which gives the second display.

```{=latex}
\end{proof}
```


\begin{figure}[H]
\centering
\includegraphics[width=0.95\linewidth]{figures/fig1_regimes.pdf}
\caption{The regime cover of the $(\rho,\lambda)$ plane in the normalisation $ab^3=1$. Left: the thin needle range $\rho\le\frac1{50}$, closed by the needle stack below $\sqrt\rho\,\lambda=3000$ and by the uniform needle tail above $\sqrt\rho\,\lambda=2992.09$. Right: $\frac1{50}<\rho\le1$, closed by the Faber Krahn floor, the near ball transfer, the compact grid and the high frequency strips.}
\end{figure}

<!-- audio-description
Two panels in the plane of the shape ratio rho and the energy lambda. The left panel shows thin needles, rho up to one fiftieth, split by a curve near square root of rho times lambda equal to 3000 into the needle stack below and the uniform needle tail above. The right panel shows rho from one fiftieth to one, stacked from the bottom into the Faber Krahn floor, the near ball transfer, the compact grid and the high frequency strips, with no gaps.
-->


*Constants of the tail.* On the strips $R_0=320$, $R_0^3=32768000$ and $t_0=\tfrac1{600}$, and over all strips $A_0\le689.24$, $B_0\le54.23$, $S_1\le354174.62$ and $E_0=\mathrm{err}_{\mathrm{nonbot}}(R_0)\le977519.94$. The bottom pieces $A_0+B_0+S_1$ are at most $36.1\%$ of the error. Write $\mathrm{hf2\_net}$ for the bracket of Theorem 6.1 and $\mathrm{hf2\_net2}$ for the same bracket with the bottom pieces doubled, a robustness margin that is not needed for the proof.

| Certificate | Items | Min net | Min `hf2_net` | Min `hf2_net2` |
|:-------------------------------|------:|-----------:|--------------:|---------------:|
| `hf_cert_d4` (strips) | 31 | 12.45706848 | 0.02941854 | 0.02636071 |
| `hf_sub_d4` (sub-strips) | 992 | 0.27924194 | 0.02888968 | 0.02611282 |
| `hf_sub_d4_c99eps` (C99) | 992 | 0.27924194 | 0.02888968 | 0.02611282 |
| `needle_hf_d4` (25 runs) | 400 | 34.26227456 | 0.16565245 | 0.16368715 |

: Certified high-frequency margins of Theorem 6.1 across the 31 strips, 992 rational sub-strips, and 400 needle sub-strips (standalone zero-`libm` C99 certificates using `code/polya_4d5d_hf_eps_c99.h`).

The $25$ needle runs take $\rho_{\mathrm{lo}}$ from $\tfrac1{100}$ down to $\tfrac1{1677721600}$, and every sub-strip uses the zero-`libm` C99 allowance tables directly.

## The regime cover {#sec.cover}

The plane $(0,1]\times[0,\infty)$ is the union of the following regions. Each is closed by a certificate, and the verifier of Section 8 checks in exact rational arithmetic that the regions overlap.

- *Faber Krahn floor (P0).* For every $\rho$ and $\lambda<20.3615$, $N_4(\lambda)\le W_4(\lambda)$ (with equality at $\lambda=0$ and strict inequality for $0<\lambda<20.3615$). By the Faber Krahn inequality the first Dirichlet eigenvalue of a domain of volume $\omega_4$ is at least that of the unit ball, $j_{1,1}^2\ge14.3977$ with $j_{1,1}$ bounded below as in [FLPS23], and by the Krahn Szegő inequality the second is at least $2^{2/4}j_{1,1}^2\ge20.3615$. So $N_4(\lambda)=0$ below the first eigenvalue, and $N_4(\lambda)\le1<3.23\le W_4(j_{1,1}^2)\le W_4(\lambda)$ between the first and $20.3615$.
- *Near ball transfer (P1).* $E\subset B_a$, so by domain monotonicity $N_4(\lambda;E)\le N_4(a^2\lambda;B_1)$. The certificate bounds $N_4(\mu;B_1)$ above row by row with the Bessel zero bounds of [FLPS23] and checks $N_4(\mu;B_1)<\rho_t^3W_4(\mu)$ on a geometric grid of $\mu=X^2\le X_{\mathrm{cov}}^2$. For $\rho\ge\rho_t$ this gives $N_4(\lambda;E)<W_4(\lambda)$ for $\lambda\le X_{\mathrm{cov}}^2\rho_t^{3/2}=\mathrm{lam\_cov\_E}(\rho_t)$, for thirteen tiers $\rho_t\in\{0.70,0.75,\dots,0.99,0.995,0.999\}$.
- *Needle stack (P2).* For $\rho\le\tfrac1{50}$ and $\sqrt\rho\,\lambda\le3000$. Cut $E$ by $24$ hyperplanes $x_1=\pm a s_j$, $s_j=\sin(\pi j/48)$, and impose Neumann conditions on the cuts. Each piece lies in a cylinder of length $a(s_{j+1}-s_j)$ over a three dimensional ball of radius $b\sqrt{1-s_j^2}$, with Neumann conditions on the flat ends, so its count is at most $\sum_i m_i\big(L\sqrt{\lambda-\sigma_i}/\pi+1\big)$ over the Dirichlet eigenvalues $\sigma_i$ of the cross section ball. The certificate checks that the sum over pieces is below $W_4$ on a grid of $\sqrt\rho\,\lambda$, outward in every step.
- *Uniform needle tail (HF3).* For $\rho\le\tfrac1{50}$ and $\sqrt\rho\,\lambda\ge2992.09$; see Section 6.3.
- *Compact grid (P4).* For $\tfrac1{50}\le\rho\le\tfrac{99}{100}$ up to a ceiling that depends on the $\rho$ cell and is never below $5000$, and up to the start of the high frequency strips. The certificate `compact_cert` counts the eigenvalues of every row from the separated equations on rational $\rho$ cells, with outward bounds. Together with P0, P1 and P2 this gives $N_4\le W_4$ for $\lambda\le5000$ and every $\rho$.
- *High frequency strips (P3, P3s).* Above the start of the strips, Theorem 6.1 on the $31$ strips and on the $992$ rational sub strips, and on the $25$ needle runs that mesh with P2 (the largest value of $\sqrt\rho\,\lambda_{\mathrm{hi}}$ on the needle runs is at most $2036\le3000$).

Every neighbouring pair of regimes overlaps strictly in $\rho$ or $\lambda$, and the exact rational verifier of Section 8 confirms that all $109$ induced shape bands are closed with zero gaps.

## The uniform needle tail and the band edge {#sec.hf3}

The certificate `code/polya_4d_hf3_needle_cert.c` closes the corner $\rho\to0$, $\lambda\to\infty$ with one inequality. Put $x=X^2=\sqrt\rho\,\lambda$ and scale every term of Theorem 6.1 by $s=\rho/X^3$. The gain becomes $\kappa_{\mathrm{sc}}\ge(8\delta-2(\tfrac12+\varepsilon_a)\rho)/(9\pi)$; the top and linear terms become affine in $\rho$; and the constants $c_j$ of the bottom slabs are bounded over boxes in $\rho$ covering $[0,\rho_{\max}]$ with $\rho_{\max}=\mathrm{fl}(0.02)$. After scaling every term is nonincreasing in $X$, so the single check $\mathrm{net}_{\mathrm{lo}}>0$ at $X=X_0$ covers every $\rho\in(0,\tfrac1{50}]$ and every $X\ge X_0$. The certified value is $\mathrm{net}_{\mathrm{lo}}=0.024379$ at $x_0\le2992.09$, which meets the needle stack at $3000$. The variation integrals $I_0$ and $I_1$ it uses are those of the certificate `tv_cert_d4` (Lemma 5.7).

*Band edge.* The binary64 number $\mathrm{fl}(0.02)=5764607523034235/2^{58}$ is slightly larger than $\tfrac1{50}$. The tail and the needle stack therefore close $(0,\tfrac1{50}]$ with room to spare, and the sliver $(\tfrac1{50},\mathrm{fl}(0.02)]$ is covered by sub strips of P3s. The verifier checks in exact rationals that these sub strips cover the sliver and that each of their lower energy limits lies below the ceiling reached by P2 and P4 there.

## The Lean kernel {#sec.lean}

The file `lean/Polya4D/RegimeAssembly.lean`, written in Lean 4 [dMU21] without Mathlib and without `sorry`, proves the case split over an arbitrary ordered field. The counting function, the Weyl term and all thresholds are free variables; the high frequency bound, the needle tail and the ball transfer enter as hypotheses, and one theorem derives $N_4\le W_4$ at every point of the plane from them. A witness shows that the hypotheses are jointly satisfiable, through the trivial instance $N_4=W_4=0$ over $\mathbb Q$. The names are:

- `polya_4d_prolate_master_assembly`, the theorem;
- `concreteRatWitness4D`, the witness;
- `concrete_rat_consistency_witness_4d`, which checks the witness.

The file builds with `lake build` under Lean v4.36.0, both compiled modules pass independent kernel re-checking via `lake env leanchecker Polya4D.OrderedField` and `lake env leanchecker Polya4D.RegimeAssembly` with exit status $0$, and `#print axioms` lists only `propext`, `Classical.choice` and `Quot.sound`. Lean proves the bookkeeping of the cover, not the analysis: the analytic hypotheses are the written proofs of Sections 2 to 6.

# Numerics {#sec.numerics}

Every certificate is a standalone zero-`libm` C99 program in binary64 arithmetic built on the shared header `code/iv_zerolibm.h`. Hardware upward rounding is set directly via x86_64 SSE MXCSR and x87 control-word instructions (`iv_set_upward()`), with inline `sqrtsd` and `iv_op` optimization barriers preventing constant folding or motion across rounding-mode switches; a lower end is computed as $-(-x)$, so every enclosure is outward. All twelve programs are compiled without `-lm` using
`-std=c99`, `-frounding-math`, `-fno-fast-math`, `-ffp-contract=off`, `-mno-fma` and `-fno-builtin`
(plus `-fopenmp` where parallelized), at `-O0` and at `-O2`. Across all twelve binaries, `readelf -d` confirms zero `libm.so.6` linkage (`libc.so.6` and, where parallelized, `libgomp.so.1` only), `objdump -d` finds zero fused multiply-add instructions (`vfmadd`, `vfmsub`, `vfnmadd`, `vfnmsub`), and the `-O0` and `-O2` outputs are byte identical (`cmp -s` and `sha256sum`).

The script `code/build_certs.sh <out> --quick` builds all twelve certifier sources without `-lm`, checks `FMA = 0` and `libm = 0` on every binary, and runs all twelve certifiers at `-O0` and `-O2` in under two minutes; `--all` adds the full oscillation certificate of Proposition 3.4, the $31$ high frequency strips with the $992$ sub strips and the $25$ needle runs, and compares the parsed output with `results/`. The verification manifest is recorded in `code/c99_zerolibm_cert.json` and the quick-build transcript in `results/build_certs_quick.txt`. The source files are pinned by SHA-256, for instance `iv_zerolibm.h` $\texttt{8a5e1238e1d09a4f}$, `lemma35_windows` $\texttt{a7ddbb9ad458c57b}$, `lemma36_riccati` $\texttt{03a0cddcd562ee68}$, `lemma37_angular_floor` $\texttt{ea6df0065177d88f}$, `prop34_osc` $\texttt{911092997c149080}$, the high frequency certifier $\texttt{d6e60d8cdad6291b}$ and the needle certifier $\texttt{da4c45679e8beb61}$ (first sixteen hex digits; full digests are in `code/polya_4d5d_seam_verify.py`).

## Zero-libm arithmetic and reproducibility {#sec.libm}

Basic arithmetic and `sqrtsd` are correctly rounded by IEEE 754 in hardware directed rounding mode. Every transcendental function used by the twelve certifiers (`exp`, `log`, `sinh`, `cosh`, `tanh`, `sin`, `cos`, `atan`, `atan2`, `atanh`, `asinh`, `acos`) is implemented in `code/iv_zerolibm.h` via range-reduced Taylor series with explicit outward-rounded analytic remainders, and every integer root (`sqrt`, `cbrt`, $d$-th root) is verified outward by integer powering. No binary links `libm.so.6` and no host `libm` trust assumption remains.

| Certificate | Zero-`libm` ops | `libm` | FMA | `-O0=-O2` |
|:---------------------------------------|:----------------------------------|:------:|:------:|:---------:|
| `prop34_osc` | `exp`, `log`, `tanh`, `atanh` series | 0 | 0 | yes |
| `eps_c99` | `exp`, `log`, `atan`, `tanh` series | 0 | 0 | yes |
| `tv_cert` | `exp`, `log`, `asinh` series | 0 | 0 | yes |
| `defect_cert` | exact dyadic arithmetic and `sqrtsd` | 0 | 0 | yes |
| `lemma37_angular_floor` | $+,-,\times,/,\sqrt{\ }$ | 0 | 0 | yes |
| `lemma35_windows`, `lemma36_riccati` | `exp`, `tanh`, `atan`, verified $n$-th roots | 0 | 0 | yes |
| `hf3_needle_cert` | `log`, verified cube root (`cbrt`) | 0 | 0 | yes |
| `hf_cert`, `needle_hf_cert` | `log`, `atanh`, `sin`, `cos`, `sinh`, `cosh`, roots | 0 | 0 | yes |
| `compact_cert` | `sin`, `cos`, `sinh`, `cosh`, `asinh`, `atan2`, roots | 0 | 0 | yes |
| `pillars_cert` | `acos`, `sin`, verified $d$-th roots | 0 | 0 | yes |

: Standalone zero-`libm` verification summary across all twelve C99 certifiers (`code/c99_zerolibm_cert.json`).

Because every elementary function is evaluated from self-contained directed-rounding interval code rather than `libm`, the earlier glibc-version differences observed in version 1.0.1 disappear completely: every certificate depends only on IEEE 754 binary64 hardware arithmetic. All four-dimensional high-frequency certifiers (`polya_4d5d_hf_cert.c`, `polya_4d_needle_hf_cert.c` and `polya_4d_hf3_needle_cert.c`) include the C99 zero-`libm` allowance tables `code/polya_4d5d_hf_eps_c99.h` directly.

*Symbolic checks.* Five SymPy scripts check the symbolic identities used in the written proofs and exit with status $0$:

- `polya_3d_prolate_osc_tail_proof.py` (Proposition 3.4);
- `polya_3d_prolate_tau_y_identity_proof.py` (Proposition 3.4);
- `polya_4d_prop34_delta_identity_proof.py` (the $\Delta$ identity of Proposition 3.4);
- `polya_4d_bottom_state_identity_proof.py` (Lemma 4.1);
- `polya_4d_eps_envelope_check.py` (Lemma 5.11).

Figure 3 displays the certified positive margins produced by the high-frequency sub-strip and needle certifiers across the full shape range.

\begin{figure}[H]
\centering
\includegraphics[width=0.95\linewidth]{figures/fig3_margins.pdf}
\caption{Certified margins of the master inequality. Left: the 992 high frequency sub strips for $\frac1{50}<\rho\le1$. Right: the needle runs and the uniform needle tail for $\rho\le\frac1{50}$. Every margin is positive.}
\end{figure}

<!-- audio-description
Two scatter panels of certified margins, all above zero. The left panel shows the margins of the 992 high frequency sub strips against rho, falling from about 0.12 at the thin end to just above a dashed line at 0.0261 as rho approaches one. The right panel shows the 400 needle strips with margins between about 0.16 and 10 on a log scale, and a horizontal line at 0.0244 for the uniform needle tail.
-->


In the left panel of Figure 3 the refined tail margins of the $992$ sub strips lie above the dashed line at the smallest value $0.0261$, and the margins shrink as the spheroid becomes rounder, from about $0.12$ for the thinnest strips to the minimum near the ball. In the right panel the $400$ needle strips have margins between about $0.16$ and $10$, while the horizontal line is the single margin $0.0244$ of the uniform needle tail, valid for every $\rho\le\tfrac1{50}$ at once.

# Verifier and status {#sec.status}

The script `code/polya_4d5d_seam_verify.py` reads every certificate, checks every SHA-256 pin (including `code/iv_zerolibm.h`, `code/c99_zerolibm_cert.json` and `code/build_certs.sh`), re-checks each coverage claim in exact rational arithmetic (`fractions.Fraction`), assembles the covered set in the $(\rho,\lambda)$ plane across all $109$ induced four-dimensional $\rho$-bands and runs all five SymPy scripts. It fails closed on any mismatch. Its output is `results/seam_verify.txt`; the key lines are:

- `zero_libm_c99_12_binaries` is true ($12/12$ binaries, `libm = 0`, `FMA = 0`, `-O0 == -O2`);
- the four certificates of Section 3 and the uniform needle tail report PASS with their pinned constants;
- low and moderate energies $\lambda\le5000$ are certified for every $\rho\in(0,1]$;
- all $109$ of $109$ four-dimensional $\rho$-bands are closed in exact rational arithmetic by $P0\cup P1\cup P2\cup P4\cup P3s\cup HF3$ (`complete_modulo_assembly_4d` is true, $0$ open bands), with $P3n$ independently closing $[1/1677721600,1/50]$;
- `complete_proof_4d` is true ($109/109$ bands closed with $0$ gaps, zero-`libm` $12/12$, Section 3 certified, all five SymPy scripts exit $0$);
- the C99 zero-`libm` tables of allowances (`code/polya_4d5d_hf_eps_c99.h`, consumed directly by all four-dimensional high-frequency certifiers) agree with an independent Python computation to a relative difference of $2.00\cdot10^{-11}$, with the C99 values larger everywhere;
- `ALL SEAM CHECKS PASS`.

*Status and verification boundary.* Pólya's conjecture holds on every four-dimensional prolate spheroid. The machine-certified layer covers every numerical enclosure with zero `libm` dependency (`12/12` C99 binaries), every exact rational seam across all $109$ shape bands (`0` gaps), five symbolic identity checks, and the Lean 4 regime-cover kernel audited by `leanchecker`. The analytic layer checked by hand (not formalized in Lean) consists of (i) the written proofs of Sections 2 to 6 (separation of variables, Theorems A and B, Lemmas 5.1 to 5.11 and Theorem 6.1) and (ii) the Euclidean ball counts and Bessel zero bounds of [FLPS23] used in the floor and in the near-ball transfer.

# Concluding remarks {#sec.concluding}

The four-dimensional prolate spheroid family is now closed completely with standalone zero-`libm` certificates and zero open seam bands, while preserving an explicit boundary between the machine-checked cover and the written analytic estimates.

Three natural directions remain open. First, in dimension five the angular orders return to integers and the same numerical certificates leave $53$ energy bands open above the compact grid (`d5_auxiliary_status: partial`); a written five-dimensional assembly and refined high-frequency strips would settle that family. Second, formalizing the analytic turning-point comparison of Theorems A and B inside Lean 4 would move the spectral bounds into the proof assistant. Third, machine-checking the Section 5 action-area and Abel-summation assembly would close the remaining gap between the written proof and end-to-end formal verification.

# Reproducibility {#sec.repro .unnumbered}

The five commands below, run from the repository root, do the following in order: build and run all twelve zero-`libm` certifiers in quick mode (under two minutes); repeat the full runs and compare them with `results/`; check all $109$ seams and SHA-256 pins in exact rationals; build the Lean proof of the regime cover; and audit the compiled Lean modules with `leanchecker`.

```{=latex}
\vspace{-1.0\baselineskip}
```

```
bash code/build_certs.sh build --quick
bash code/build_certs.sh build --all
python3 code/polya_4d5d_seam_verify.py
cd lean && lake build
lake env leanchecker Polya4D.OrderedField Polya4D.RegimeAssembly
```

```{=latex}
\vspace{-1.6\baselineskip}
```

# Prior work {#sec.prior .unnumbered}

Pólya conjectured $N(\lambda)\le W(\lambda)$ for every bounded domain [Pol54] and proved it for tiling domains [Pol61]. Filonov, Levitin, Polterovich and Sher proved it for the disk and for balls in every dimension [FLPS23]; their Bessel zero bounds are used here. The three dimensional prolate spheroid was treated in [Per26], whose separation of variables and Airy comparison this paper extends to half integer orders. The uniform asymptotics of the separated equations rest on Olver's theory of turning points with error bounds [Olv74] and on the Bessel function facts in [Wat44] and [DLMF].

# Code and data {#sec.code .unnumbered}

The code and data are archived at https://github.com/mik-tf/polya-4d-prolate-spheroids (DOI: 10.5281/zenodo.25105974). The code is MIT licensed and the paper CC BY 4.0.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Nikolay Filonov, Michael Levitin, Iosif Polterovich and David Sher, whose proof for the ball supplies the ball counts and the Bessel zero bounds used here, and to the memory of Frank Olver, whose error controlled turning point theory is the analytic backbone of Theorems A and B.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for orchestration, proof exploration, drafting, figures, and verification checks.

# References {#sec.refs .unnumbered}

[AVV97] G. D. Anderson, M. K. Vamanamurthy, M. Vuorinen, "Conformal Invariants, Inequalities, and Quasiconformal Maps", Wiley, New York, 1997.

[DLMF] NIST Digital Library of Mathematical Functions, F. W. J. Olver et al., eds. https://dlmf.nist.gov/

[dMU21] L. de Moura, S. Ullrich, "The Lean 4 theorem prover and programming language", in: Automated Deduction, CADE 28, Lecture Notes in Computer Science 12699, Springer, 2021, 625-635. https://doi.org/10.1007/978-3-030-79876-5_37

[FLPS23] N. Filonov, M. Levitin, I. Polterovich, D. A. Sher, "Pólya's conjecture for Euclidean balls", Invent. Math. 234 (2023), 129-169. https://doi.org/10.1007/s00222-023-01198-1

[Olv74] F. W. J. Olver, "Asymptotics and Special Functions", Academic Press, New York, 1974.

[Per26] M. Perreault, "Pólya's Conjecture for the Dirichlet Laplacian on Three-Dimensional Prolate Spheroids", Zenodo, 2026. https://doi.org/10.5281/zenodo.25026359

[Pol54] G. Pólya, "Mathematics and Plausible Reasoning", Princeton University Press, Princeton, 1954.

[Pol61] G. Pólya, "On the eigenvalues of vibrating membranes", Proc. London Math. Soc. (3) 11 (1961), 419-433. https://doi.org/10.1112/plms/s3-11.1.419

[Wat44] G. N. Watson, "A Treatise on the Theory of Bessel Functions", 2nd ed., Cambridge University Press, Cambridge, 1944.

# Version history {#sec.history .unnumbered}

**Version 2.0 (20 December 2026).** Two statement corrections of version 1.0.1 and a full standalone zero-`libm` upgrade of the C99 certificate suite: (1) all twelve C99 certifiers (`compact_cert`, `eps_c99`, `hf_cert`, `pillars_cert`, `defect_cert`, `hf3_needle_cert`, `lemma35_windows`, `lemma36_riccati`, `lemma37_angular_floor`, `needle_hf_cert`, `prop34_osc`, `tv_cert`) are upgraded to standalone zero-`libm` IEEE-754 hardware directed-rounding arithmetic via `code/iv_zerolibm.h`, removing the glibc `libm` trust assumption stated in version 1.0.1 (Section 7.1, Abstract and proof of the main theorem) and switching `polya_4d5d_hf_cert.c` directly to the zero-`libm` C99 allowance tables `code/polya_4d5d_hf_eps_c99.h`; every binary is verified for `libm = 0` (`readelf -d`), `FMA = 0` (`objdump -d`) and byte-identical `-O0 == -O2` transcripts recorded in `code/c99_zerolibm_cert.json`, and all four-dimensional high-frequency certificates (`hf_cert_d4.json`, `hf_sub_d4.json`, `needle_hf_d4.json`, `hf3_needle_cert_d4.json`) together with `pillars_cert`, `defect_cert`, `prop34_osc_cert` and Lemmas 3.5 to 3.7 are regenerated under zero-`libm` arithmetic; (2) Section 8 and `code/polya_4d5d_seam_verify.py` replace the legacy `complete_proof_4d = false` / `conditional = true` status reporting of version 1.0.1 with the complete exact-rational seam closure across all $109$ four-dimensional shape bands (`0` open bands, `complete_proof_4d = true`, while keeping the hand-checked written proofs of Sections 2 to 6 and [FLPS23] explicitly distinguished from the machine-certified layer), and stamp the minted Concept DOI `10.5281/zenodo.25105974` and version `2.0` onto page 1 of both manuscripts. A Concluding remarks section is added, roadmap telegraphing is removed, Markdown tables carry Pandoc captions, and the Lean 4 modules are additionally audited with `lake env leanchecker Polya4D.OrderedField Polya4D.RegimeAssembly`. No main theorem, threshold or regime boundary of version 1.0.1 changed.

**Version 1.0.1 (11 December 2026).** Concept DOI `10.5281/zenodo.25105974` added to repository metadata.

**Version 1.0 (11 December 2026).** First public version.
