#!/usr/bin/env python3
"""Build every figure of the manuscript and the intro from the certificate data.

The figures are drawn with TikZ/pgfplots. This script reads the pinned JSON
certificates in results/ and the verifier transcript results/seam_verify.txt,
writes one standalone .tex file per figure and compiles it with pdflatex.

Usage (from the repository root):  python3 code/make_figures.py
Outputs: figures/fig{1,2,3}_*.pdf and intro/figures/fig{1,2,3}_*.pdf
"""
import json
import math
import os
import re
import subprocess
from fractions import Fraction

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")

PREAMBLE = r"""\documentclass[border=4pt]{standalone}
\usepackage{lmodern}
\usepackage[T1]{fontenc}
\usepackage{amsmath,amssymb}
\usepackage{pgfplots}
\pgfplotsset{compat=1.17}
\usetikzlibrary{arrows.meta,calc,patterns,decorations.pathreplacing}
\usepgfplotslibrary{fillbetween}
\definecolor{cA}{RGB}{31,119,180}
\definecolor{cB}{RGB}{214,39,40}
\definecolor{cC}{RGB}{44,160,44}
\definecolor{cD}{RGB}{148,103,189}
\definecolor{cE}{RGB}{255,127,14}
\definecolor{cG}{RGB}{127,127,127}
\begin{document}
"""
END = "\\end{document}\n"


def load(name):
    with open(os.path.join(RES, name)) as f:
        return json.load(f)


def frac(s):
    return float(Fraction(s))


def coords(pts):
    return " ".join("(%.6g,%.6g)" % p for p in pts)


def compile_tex(outdir, stem, body):
    os.makedirs(outdir, exist_ok=True)
    tex = os.path.join(outdir, stem + ".tex")
    with open(tex, "w") as f:
        f.write(PREAMBLE + body + END)
    r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", stem + ".tex"],
                       cwd=outdir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if r.returncode != 0:
        print(r.stdout[-3000:])
        raise SystemExit("pdflatex failed on %s" % stem)
    for ext in (".aux", ".log", ".tex"):
        p = os.path.join(outdir, stem + ext)
        if os.path.exists(p):
            os.remove(p)
    print("wrote", os.path.relpath(os.path.join(outdir, stem + ".pdf"), ROOT))


# ---------------------------------------------------------------- data readers

def band_ceilings():
    """Rigorous covered lambda ceiling per rho band for d = 4 (P0 u P1 u P2 u P4)."""
    out = []
    with open(os.path.join(RES, "seam_verify.txt")) as f:
        lines = f.read().splitlines()
    on = False
    pat = re.compile(r"rho in \(([\d.]+), ([\d.]+)\]\s+lam <= ([\d.]+)")
    for ln in lines:
        if ln.startswith("d=4"):
            on = True
            continue
        if on and "m=0 row" in ln:
            break
        m = pat.search(ln) if on else None
        if m:
            lo, hi, c = map(float, m.groups())
            if hi > lo:
                out.append((lo, hi, c))
    return out


def hf_subs():
    return load("hf_sub_d4.json")["sub"]


def needle_subs():
    out = []
    for run in load("needle_hf_d4.json")["runs"]:
        for s in run["sub"]:
            out.append(s)
    return out


# ---------------------------------------------------------------- manuscript

def fig1_regimes():
    bands = band_ceilings()
    p0 = load("pillars_cert_d4.json")["P0"]["lam_floor"]
    hf3 = load("hf3_needle_cert_d4.json")
    x0 = float.fromhex(hf3["x0_hi"])
    subs = hf_subs()
    nd = needle_subs()
    ymin, ymax = 10.0, 1.0e10
    # right panel: rho in [1/50, 1], certified finite range (step) and HF strip starts
    step = []
    for lo, hi, c in bands:
        if lo >= 0.0199:
            step += [(lo, c), (hi, c)]
    hfst = []
    for s in subs:
        hfst += [(frac(s["rho_lo"]), s["lam_hi"]), (frac(s["rho_hi"]), s["lam_hi"])]
    # left panel: rho in [1e-10, 1/50], log-log
    rl = [1e-10 * (10 ** (k / 10.0)) for k in range(0, 84)] + [0.02]
    rl = [r for r in rl if r <= 0.02]
    p2c = [(r, 3000.0 / math.sqrt(r)) for r in rl]
    hf3c = [(r, x0 / math.sqrt(r)) for r in rl]
    ndst = []
    for s in nd:
        ndst += [(frac(s["rho_lo"]), s["lam_hi"]), (frac(s["rho_hi"]), s["lam_hi"])]
    ndst.sort()
    body = r"""\begin{tikzpicture}
\begin{axis}[name=L,width=6.4cm,height=8.4cm,xmode=log,ymode=log,xmin=1e-10,xmax=0.02,ymin=%(ymin)g,ymax=%(ymax)g,
  xlabel={$\rho$ (log scale)},ylabel={eigenvalue parameter $\lambda$},title={\small thin needle, $\rho\le\frac1{50}$},
  axis on top,tick label style={font=\scriptsize},label style={font=\small},xtick={1e-10,1e-8,1e-6,1e-4,1e-2}]
\addplot[name path=Lt,draw=none,forget plot] coordinates {(1e-10,%(ymax)g) (0.02,%(ymax)g)};
\addplot[name path=Lf,draw=none,forget plot] coordinates {(1e-10,%(p0)g) (0.02,%(p0)g)};
\addplot[name path=Lb,draw=none,forget plot] coordinates {(1e-10,%(ymin)g) (0.02,%(ymin)g)};
\addplot[name path=Lp2,draw=none,forget plot] coordinates {%(p2c)s};
\addplot[name path=Lh3,draw=cD,line width=2.4pt] coordinates {%(hf3c)s};
\addplot[cG!25,forget plot] fill between[of=Lf and Lb];
\addplot[cA!18,forget plot] fill between[of=Lp2 and Lf];
\addplot[cD!16,forget plot] fill between[of=Lt and Lh3];
\addplot[draw=cB,thick,densely dashed,forget plot] coordinates {%(ndst)s};
\addplot[draw=cC,line width=1.1pt,dash pattern=on 5pt off 3pt,forget plot] coordinates {%(p2c)s};
\node[font=\scriptsize,align=center] at (axis cs:1e-7,300) {needle stack P2\\$\sqrt\rho\,\lambda\le3000$};
\node[font=\scriptsize,align=center] at (axis cs:1e-6,3e8) {uniform tail\\$\sqrt\rho\,\lambda\ge%(x0).2f$};
\end{axis}
\begin{axis}[at={($(L.east)+(0.25cm,0)$)},anchor=west,width=10.6cm,height=8.4cm,ymode=log,xmin=0.02,xmax=1,ymin=%(ymin)g,ymax=%(ymax)g,
  xlabel={aspect ratio $\rho=b/a$},yticklabels={},title={\small $\frac1{50}<\rho\le1$},
  axis on top,tick label style={font=\scriptsize},label style={font=\small},
  legend style={font=\scriptsize,at={(-0.62,-0.2)},anchor=north west,legend columns=2,column sep=6pt,draw=none,legend cell align=left,row sep=-3pt,inner sep=1pt}]
\addplot[name path=top,draw=none,forget plot] coordinates {(0.02,%(ymax)g) (1,%(ymax)g)};
\addplot[name path=cov,const plot,draw=black,thick] coordinates {%(step)s};
\addlegendentry{top of the certified finite range}
\addplot[name path=flo,draw=none,forget plot] coordinates {(0.02,%(p0)g) (1,%(p0)g)};
\addplot[name path=bot,draw=none,forget plot] coordinates {(0.02,%(ymin)g) (1,%(ymin)g)};
\addplot[cG!25,forget plot] fill between[of=flo and bot];
\addplot[cA!18,forget plot] fill between[of=cov and flo];
\addplot[cE!14,forget plot] fill between[of=top and cov];
\addplot[const plot,draw=cB,thick,densely dashed] coordinates {%(hfst)s};
\addlegendentry{start $\lambda=R_{\mathrm{start}}^2$ of the high frequency and needle strips}
\addlegendimage{draw=cD,line width=2.4pt}
\addlegendentry{$\sqrt\rho\,\lambda=%(x0).2f$ (uniform needle tail)}
\addlegendimage{draw=cC,line width=1.1pt,dash pattern=on 5pt off 3pt}
\addlegendentry{$\sqrt\rho\,\lambda=3000$ (needle stack)}
\node[font=\scriptsize,fill=white,inner sep=1pt] (fk) at (axis cs:0.5,60) {$\lambda<%(p0).2f$: Faber and Krahn};
\draw[-{Stealth},thin] (fk.south) -- (axis cs:0.5,%(p0f)g);
\node[font=\small,align=center] at (axis cs:0.55,1200) {compact grid (P4)};
\node[font=\small,align=center] at (axis cs:0.55,1e7) {high frequency strips (Section 6)};
\node[font=\scriptsize,align=center,anchor=east] at (axis cs:0.93,2e5) {near ball transfer\\(P1)};
\draw[-{Stealth},thin] (axis cs:0.93,2e5) -- (axis cs:0.997,1.4e5);
\end{axis}
\end{tikzpicture}
""" % dict(ymin=ymin, ymax=ymax, p0=p0, p0f=p0*0.7, x0=x0, p2c=coords(p2c), hf3c=coords(hf3c), ndst=coords(ndst),
           step=coords(step), hfst=coords(hfst))
    compile_tex(os.path.join(ROOT, "figures"), "fig1_regimes", body)


def nuB(nu):
    return nu * (nu - math.sqrt(nu * nu - 0.25)) + nu / (8.0 * math.sqrt(nu * nu + nu / 2.0))


def fig2_halfinteger():
    d = load("defect_cert_d4.json")
    curve = [(0.5 + 0.02 * k, nuB(0.5 + 0.02 * k)) for k in range(0, 476)]
    lat = [(m + 0.5, nuB(m + 0.5)) for m in range(1, 10)]
    v12 = d["nuB_at_nu_1_2_lower"]
    v32 = d["nuB_at_nu_3_2_upper"]
    lim = 0.125 + 0.125  # limit 1/8 + 1/8 as nu -> infinity is 1/4 from below
    body = r"""\begin{tikzpicture}
\begin{axis}[width=12cm,height=7cm,xmin=0.3,xmax=10.2,ymin=0.20,ymax=0.36,
  xlabel={Bessel order $\nu=l+\tfrac12$},ylabel={$\nu B(\nu)$},
  xtick={0.5,1.5,2.5,3.5,4.5,5.5,6.5,7.5,8.5,9.5},
  xticklabels={$\tfrac12$,$\tfrac32$,$\tfrac52$,$\tfrac72$,$\tfrac92$,$\tfrac{11}2$,$\tfrac{13}2$,$\tfrac{15}2$,$\tfrac{17}2$,$\tfrac{19}2$},
  legend style={font=\scriptsize,at={(0.98,0.98)},anchor=north east},
  tick label style={font=\small},label style={font=\small}]
\addplot[cB,thick,dashed,domain=0.3:10.2] {0.25};
\addlegendentry{threshold $\tfrac14$}
\addplot[cA,thick] coordinates {%s};
\addlegendentry{$\nu B(\nu)$, real $\nu\ge\tfrac12$}
\addplot[only marks,mark=*,mark size=1.8pt,cA] coordinates {%s};
\addlegendentry{lattice $\nu=m+\tfrac12$, $m\ge1$: certified $<\tfrac14$}
\addplot[only marks,mark=x,mark size=3.5pt,very thick,cB] coordinates {(0.5,%.6f)};
\addlegendentry{$\nu=\tfrac12$: excluded, charged by the rectangle bound}
\node[font=\scriptsize,anchor=west] at (axis cs:0.62,%.4f) {$%.5f$};
\node[font=\scriptsize,anchor=north west] at (axis cs:1.55,%.4f) {$%.5f$};
\end{axis}
\end{tikzpicture}
""" % (coords(curve), coords(lat), v12, v12, v12, v32, v32)
    del lim
    compile_tex(os.path.join(ROOT, "figures"), "fig2_halfinteger", body)


def fig3_margins():
    subs = hf_subs()
    pts1 = [((frac(s["rho_lo"]) + frac(s["rho_hi"])) / 2, s["hf2_net2"]) for s in subs]
    pts1b = [((frac(s["rho_lo"]) + frac(s["rho_hi"])) / 2, s["hf2_net"]) for s in subs]
    nd = needle_subs()
    pts2 = [(math.sqrt(frac(s["rho_lo"]) * frac(s["rho_hi"])), s["hf2_net2"]) for s in nd]
    hf3 = load("hf3_needle_cert_d4.json")
    net3 = float(hf3["net_lo_dec"])
    m1 = min(p[1] for p in pts1)
    body = r"""\begin{tikzpicture}
\begin{axis}[name=L,width=8.6cm,height=6.0cm,xmin=0.02,xmax=1,ymin=0,ymax=0.14,
  xlabel={$\rho$ (strip midpoint)},ylabel={certified margin $\kappa_\ast$},
  title={\small 992 high frequency strips, $\tfrac1{50}<\rho\le1$},
  legend style={font=\scriptsize,at={(0.98,0.98)},anchor=north east},
  tick label style={font=\small},label style={font=\small},
  yticklabel style={/pgf/number format/fixed,/pgf/number format/precision=2}]
\addplot[only marks,mark=*,mark size=0.6pt,cA!45] coordinates {%s};
\addlegendentry{tail margin, first pass}
\addplot[only marks,mark=*,mark size=0.6pt,cA] coordinates {%s};
\addlegendentry{tail margin, refined}
\addplot[cB,dashed,domain=0.02:1] {%.6f};
\addlegendentry{minimum $%.4f$}
\end{axis}
\begin{axis}[at={($(L.east)+(1.6cm,0)$)},anchor=west,width=8.6cm,height=6.0cm,xmode=log,
  xmin=4e-10,xmax=0.03,ymode=log,ymin=0.01,ymax=20,
  xlabel={$\rho$ (geometric midpoint)},
  title={\small needle strips and thin tail, $\rho\le\tfrac1{50}$},
  legend style={font=\scriptsize,at={(0.03,0.19)},anchor=south west,legend cell align=left},
  tick label style={font=\small},label style={font=\small}]
\addplot[only marks,mark=*,mark size=0.7pt,cD] coordinates {%s};
\addlegendentry{400 needle strips}
\addplot[cE,very thick,domain=4e-10:0.02] {%.6f};
\addlegendentry{uniform tail net $%.4f$ for all $\rho\le\tfrac1{50}$}
\end{axis}
\end{tikzpicture}
""" % (coords(pts1b), coords(pts1), m1, m1, coords(pts2), net3, net3)
    compile_tex(os.path.join(ROOT, "figures"), "fig3_margins", body)


# ---------------------------------------------------------------- intro

def ifig1_spheroids():
    rows = []
    cols = ["cA", "cC", "cE", "cB"]
    for i, rho in enumerate([1.0, 0.5, 0.25, 0.1]):
        a = rho ** (-0.75)
        b = rho ** 0.25
        rows.append(r"\draw[%s,very thick] plot[domain=0:180,samples=90] ({%.5f*cos(\x)},{%.5f*sin(\x)});"
                    % (cols[i], a, b))
        ly = 1.55 - 0.32 * i
        rows.append(r"\draw[%s,thin] (%.4f,0) -- (%.4f,%.3f) node[right,font=\small] {$\rho=%s$, $a=%.2f$, $b=%.2f$};"
                    % (cols[i], a, a, ly, ("%g" % rho), a, b))
    body = r"""\begin{tikzpicture}[scale=1.25]
\draw[-{Stealth}] (-6.0,0) -- (9.6,0) node[right] {$x_1$};
\draw[-{Stealth}] (0,0) -- (0,1.7) node[left] {$r=|(x_2,x_3,x_4)|$};
%s
\node[font=\small,align=left,anchor=north west] at (-5.8,-0.25) {half sections $\{x_1^2/a^2+r^2/b^2<1,\ r\ge0\}$ with $ab^3=1$:\\ every spheroid has the volume of the unit ball of $\mathbb R^4$};
\end{tikzpicture}
""" % "\n".join(rows)
    compile_tex(os.path.join(ROOT, "intro", "figures"), "fig1_4d_spheroids", body)


def ifig2_waves():
    from scipy.special import jn_zeros
    lam_max = 400.0
    ev = []
    l = 0
    while True:
        nu = l + 1
        z = [j for j in jn_zeros(nu, 40) if j * j <= lam_max]
        if not z:
            break
        mult = (l + 1) ** 2
        ev += [(j * j, mult) for j in z]
        l += 1
    ev.sort()
    pts, n = [(0.0, 0)], 0
    for e, m in ev:
        pts.append((e, n))
        n += m
        pts.append((e, n))
    pts.append((lam_max, n))
    W = [(x, x * x / 64.0) for x in [k * 4.0 for k in range(101)]]
    body = r"""\begin{tikzpicture}
\begin{axis}[width=12cm,height=7.4cm,xmin=0,xmax=%g,ymin=0,ymax=2600,
  xlabel={$\lambda$},ylabel={count},legend style={font=\small,at={(0.03,0.97)},anchor=north west},
  tick label style={font=\small},label style={font=\small}]
\addplot[cA,thick] coordinates {%s};
\addlegendentry{$N(\lambda)$: standing waves of the unit 4D ball below $\lambda$}
\addplot[cB,very thick,dashed] coordinates {%s};
\addlegendentry{volume term $W(\lambda)=\lambda^2/64$}
\end{axis}
\end{tikzpicture}
""" % (lam_max, coords(pts), coords(W))
    compile_tex(os.path.join(ROOT, "intro", "figures"), "fig2_waves_vs_volume", body)


def ifig3_lock():
    body = r"""\begin{tikzpicture}[font=\small,box/.style={draw,rounded corners=3pt,thick,align=center,inner sep=5pt,minimum height=1.0cm}]
\fill[cG!25] (0,0) rectangle (12,0.6);
\node at (6,0.3) {low $\lambda$: Faber and Krahn};
\fill[cA!18] (0,0.6) -- (12,0.6) -- (12,3.2) -- (9.6,3.2) -- (9.6,2.4) -- (2.4,2.4) -- (2.4,4.4) -- (0,4.4) -- cycle;
\node[align=center] at (6,1.15) {finite range: exact interval\\arithmetic on a grid};
\fill[cE!14] (2.4,2.4) -- (9.6,2.4) -- (9.6,3.2) -- (12,3.2) -- (12,6) -- (2.4,6) -- cycle;
\node[align=center] at (7.2,4.6) {high frequency: the master\\inequality strip by strip};
\fill[cD!20] (0,4.4) -- (2.4,4.4) -- (2.4,6) -- (0,6) -- cycle;
\node[align=center] at (1.2,5.2) {thin needle:\\one uniform\\bound};
\draw[very thick] (0,0) rectangle (12,6);
\draw[-{Stealth}] (0,-0.4) -- (12.4,-0.4) node[right] {$\rho$};
\node[below] at (0,-0.4) {$0$}; \node[below] at (12,-0.4) {$1$ (ball)};
\draw[-{Stealth}] (-0.4,0) -- (-0.4,6.4) node[above] {$\lambda$};
\draw[cB,thick,densely dashed] (2.4,2.1) -- (9.6,2.1) -- (9.6,2.9) -- (12,2.9);
\node[cB,font=\scriptsize,anchor=north] at (7.2,2.1) {high frequency strips start below the grid's top: overlap};
\node[font=\scriptsize,align=center] at (10.8,4.0) {near the ball:\\transfer from\\the ball theorem};
\end{tikzpicture}
"""
    compile_tex(os.path.join(ROOT, "intro", "figures"), "fig3_regimes_lock", body)


if __name__ == "__main__":
    fig1_regimes()
    fig2_halfinteger()
    fig3_margins()
    ifig1_spheroids()
    ifig2_waves()
    ifig3_lock()
