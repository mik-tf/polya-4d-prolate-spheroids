#!/usr/bin/env python3
"""polya_4d5d_seam_verify.py

Exact (fractions.Fraction) seam check for the certified numerics behind Polya's conjecture for the
Dirichlet Laplacian on prolate spheroids in R^4 (and, partially, R^5). See paper.md.

The verifier pins SHA-256 of every C99 certifier source and every certificate it reads, re-checks
each scalar claim a certificate makes about its own coverage in exact rational arithmetic,
assembles the covered set in the (rho, lam) plane (rho = b/a in (0,1], lam = Dirichlet spectral
parameter) and reports what is left uncovered. It fails closed (exit 1) on any mismatch.

Coverage boxes:
  P0  all rho,                 0 < lam < lam_floor        (Faber-Krahn)
  P1  rho_t <= rho <= 1,       lam <= lam_cov_E(rho_t)    (transfer from the 4-ball, FLPS)
  P2  0 < rho <= rho_n,        lam <= x_cov rho_n^(-1/2)  (needle stack)
  P4  a/q <= rho <= b/q,       lam <= lam_max             (compact grid, polya_4d5d_compact_cert.c)
  P3  high frequency strips, results/hf_cert_d{4,5}.json (polya_4d5d_hf_cert.c)
  P3s the same certifier in sub mode, 992 rational sub-strips (results/hf_sub_d4.json)
  P3n needle high frequency band, results/needle_hf_d4.json (polya_4d_needle_hf_cert.c)
  HF3 thin needle tail rho in (0, 1/50], sqrt(rho) lam >= x0_hi (polya_4d_hf3_needle_cert.c)

P3, P3s, P3n and HF3 evaluate the 4D master inequality of paper.md Theorem 6.1 (written proofs
in Sections 2 to 6; d = 5 is an auxiliary partial check only, not claimed in the paper).
All 12 C99 certifiers are standalone zero-libm (code/iv_zerolibm.h, code/c99_zerolibm_cert.json:
libm = 0, FMA = 0, -O0 == -O2 byte-identical).

The spectral inputs (Prop 3.4 oscillation, Lemma 3.5 windows, Lemma 3.6 discrete Riccati, Lemma 3.7
angular floor) are C99 certified for every real order; section3() requires each certificate PASS and
its constants to equal the pins of polya_4d5d_eps_c99.c. The C99 eps tables (nu = 1/2..100,
polya_4d5d_eps_c99_out.txt) are checked against polya_4d5d_hf_eps.h and used directly via
polya_4d5d_hf_eps_c99.h by every 4D high-frequency certifier.

Printed flags:
  zero_libm_c99_12_binaries                  all 12 C99 binaries verified libm=0, FMA=0, -O0 == -O2
  complete_modulo_assembly_4d                all 109 d = 4 bands closed by P0..P4 u P3s u HF3 (0 gaps)
  complete_proof_4d                          true iff all 109 d = 4 bands closed, zero-libm 12/12,
                                             Section 3 certified, and all 5 SymPy scripts exit 0
                                             (given the hand-checked written proofs of paper.md
                                             Sections 2 to 6 and [FLPS23] ball/Bessel bounds)
  d5_auxiliary_status                        partial (d = 5 is an open problem, not claimed in paper.md)
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE.parent / "results"
SEC3 = False

PINS = {
    "code/iv_zerolibm.h": "8a5e1238e1d09a4f6825a64e5a80671b6386ebaca37ef4d9a8574e192dac6350",
    "code/c99_zerolibm_cert.json": "9f55dc85d326cf8171fc6745f0fdba3cb7bb0a8c28a421c6a70ad5fa57f65307",
    "code/build_certs.sh": "db9a647b49c10f7ade6071bcdabf215c7822f6b11c9fe50f5e6e6422fa4c0c45",
    "code/polya_4d5d_pillars_cert.c": "605cb405d5d219977172c4381f25f835774b0c9d83ffc06a336b9d563ffd386d",
    "results/pillars_cert_d4.json": "34a8dd1aa8aaabe6ff689df7a7d1a12a5cf439327dad1df5409b36c933d6e20c",
    "results/pillars_cert_d5.json": "a86a3a1b1535780cef85e6809689737eea31e8fe879b932b1bd48011b9de5a7f",
    "code/polya_4d5d_compact_cert.c": "88de79fa3927640fb354008b223acf390ac858ced8ec0d9e589be947cd2c1a9d",
    "results/compact_cert_d4.json": "ee4b7e347ae6e254c8c73c0a32f4d5291b1af0c71db96889bc8c9d21df4b1112",
    "results/compact_cert_d5.json": "d6ea1952fc6e87e054b7c506464338996ca0379cf796b4ccd6a5ce40718d766c",
    "results/compact_cert_d4_edge.json": "5fb44dfdc42a6a58c5818bf800b9350b825273826281caffe77965c49e404b23",
    "results/compact_cert_d5_edge.json": "6c8715d3ad0a17eb1bf412ff59ce41e7efc99036365891f2f576750a0c37f549",
    # high frequency certifier, sub mode (NEPS = 200); results/hf_cert_d4.json was produced by an
    # earlier revision of the same sources (hf_cert.c 0503542d..., hf_eps.h ef953c50...).
    "code/polya_4d5d_hf_cert.c": "d6e60d8cdad6291b537bea2621e7588fcc384db4e96f7c7be9662d8c359789da",
    "code/polya_4d5d_hf_eps.h": "f7db75157193e9b554df825fd528ad38937749ec270b72d94ba866c495eda979",
    "results/hf_cert_d4.json": "08a8c44bf88896e5502d16431d8f11211cf8ee7c7fd93a1173208b16c7ba503f",
    "results/hf_cert_d5.json": "664418fcb18bc1109a2981f61db04197f092865243a794f5bf0a3a58d9c10e65",
    "results/compact_hi/MANIFEST.sha256": "17f4778354e00f552c31b5fca2319ab009ce4e0538145ff3d2501e314d84eb09",
    "code/polya_4d_tv_table.h": "2b7448516683ccda2828b939f425c8190f652c2703fbff2675254b205bec8948",
    "code/polya_4d_tv_cert.c": "88f0f4f35ecd919c5c05bc53f1989cffd5e6002263da35999ec81422b7b64860",
    "results/tv_cert_d4.json": "89a829f8c3c1622a45cf834f05c92e74a040791969494445a5d546a2303bea56",
    "results/tv_cert_d4_raw.txt": "9c4e2be9eda53b68c3cf64acc9397a0d6e39ef3071caca34f49fcba8052153d5",
    "code/polya_4d_defect_cert.c": "0a7f78a3cd3603cc1bad29258e6c32b857439e241e1fe71dc5e83deaf3caa405",
    "results/defect_cert_d4.json": "3ce6efbd6bce2caff53095f0cc5bb1ed44fb50ae9b2b36b74e86a3c9ae3a707d",
    "code/polya_4d5d_hf_eps_gen.py": "0d4aeb3e251fdf660ef7ff3b43d670e9af5fbc3bfeafc959444b5259e80a572a",
    "results/hf_sub_d4.json": "96f03c92e0e6dbdda3f1f34ba751fdc4f652015b09b299c710a29cc863294113",
    # C99 outward rounded recertification of the eps tables (numeric inputs of P3)
    "code/polya_4d5d_eps_c99.c": "55ea950058c88c9e8011b8aa3e71e10b6c6d80f750d5ad99f485c2427e65facb",
    "code/polya_4d5d_eps_c99_out.txt": "40cf8b448a6842ecfc67be509ba0b86b286cefb6d3ce1dac77258ff1de332b36",
    "code/polya_4d5d_hf_eps_c99.h": "76b72bab4d572e482888bcb954eca27bc4c39103b8f74464b19df31ac6ca42fe",
    "results/hf_sub_d4_c99eps.json": "96f03c92e0e6dbdda3f1f34ba751fdc4f652015b09b299c710a29cc863294113",
    # needle band rho in [1/1677721600, 1/50] (d = 4), HF-1 + HF-2, conditional on P3
    "code/polya_4d_needle_hf_cert.c": "da4c45679e8beb6180ecf469dfbf05ac79eec22469b189ef1a51a81a82d8f4a5",
    "results/needle_hf_d4.json": "b2bc3eeda752c59d89c93e99b671f3abb41e787efd172f934bedf1ac552f15db",
    "results/needle_tv_d4.txt": "28ab2851a8f912a8163a2882e8f2603b76c43ad37d6610411b3d8602b54c629e",
    # HF3 thin-needle tail, rho in (0, 1/50], x = sqrt(rho) lam >= 2992.09 (same 4D template)
    "code/polya_4d_hf3_needle_cert.c": "a24bed2f216278bf5de0489f901a4fc226bbcfd73c839d612186e4f8fc732078",
    "results/hf3_needle_cert_d4.json": "83c54cb1a2cdfb240bf840970f506a59d6b64e0838be1b8656142195a740fc85",
    # spectral inputs certified in C99 for all real orders (Prop 3.4, Lemmas 3.5, 3.6, 3.7)
    "code/polya_4d_prop34_osc_cert.c": "911092997c149080d65febc66db4ebb5da144cafe10d6f2e04b56c5c7f383a5a",
    "results/polya_4d_prop34_osc_cert.json": "350ea08028cda3ee9243dfc5be883ff680b6acfb5f5fe961d738ac2d285846b3",
    "code/polya_4d_lemma35_windows_cert.c": "a7ddbb9ad458c57b2b3affa5bff20175aa5abd4ac5a7376c027ea27488c4dc71",
    "results/polya_4d_lemma35_windows_cert.json": "e931647088afbdc7d6e2463005e53fe31de4ef87a5c2b436159c96805bbc6ee4",
    "code/polya_4d_lemma36_riccati_cert.c": "03a0cddcd562ee68523eb187f8834327128193ff888ec79d7ec6ce02d2769717",
    "results/polya_4d_lemma36_riccati_cert.json": "bc65700bcaab0b30703b28aa04b8ceda27809404133cf7b22c2e60939ccf860d",
    "code/polya_4d_lemma37_angular_floor_cert.c": "ea6df0065177d88f6d673913ec87447d8959deb5e5a71a57633726dff07c60c8",
    "results/polya_4d_lemma37_angular_floor_cert.json": "0156dad4f217b5d6b9f61105dc13135134df31a9f6b88b93dd2b2f254a1197a6",
    "code/polya_3d_prolate_osc_tail_proof.py": "b6e88cecaf9630ecf02aab66917bee0625a9b90357d037bdecb6066c16db6d00",
    "code/polya_3d_prolate_tau_y_identity_proof.py": "37df5e93215a9faf539d9d7538d770b750436f3a59158f1f3d2fa78a932aebef",
    "code/polya_4d_prop34_delta_identity_proof.py": "bea8e8c0edce49ac13066ae2dbaa2e29d90c59a8f8cdcd477f04e2a3c7df154e",
    # prolate row algebra and the eps envelope check
    "code/polya_4d_bottom_state_identity_proof.py": "122b743262454318fb0f6782a17405d48cd287b85e6cefbf981072d50dab393e",
    "code/polya_4d_eps_envelope_check.py": "429f2ea65b866a95cad6d8e804905082431112911721d53b44dff16f71180038",
}
# P4 compact grid certificates (one or more per d), each pinned above
P4_FILES = {4: ["results/compact_cert_d4.json", "results/compact_cert_d4_edge.json"],
            5: ["results/compact_cert_d5.json", "results/compact_cert_d5_edge.json"]}
# P4 per strip compact grid runs above lam 5000 (results/compact_hi/), listed with sha256 in a
# manifest whose own hash is pinned above; each listed file is pinned and counted.
_MAN = HERE.parent / "results/compact_hi/MANIFEST.sha256"
if True:
    for _line in _MAN.read_text().split("\n"):
        if _line.strip():
            _h, _rel = _line.split()
            _rel = "results/compact_hi/" + _rel
            PINS[_rel] = _h
            P4_FILES[int(_rel.split("_d")[-1][0])].append(_rel)
PI_UP = F(355, 113)            # > pi
FAIL = []


def check(cond, msg):
    if not cond:
        FAIL.append(msg)
    return cond


def q(x):
    """exact rational value of the double printed with 17 significant digits"""
    return F(float(x)) if not isinstance(x, bool) else x


def W_gt(d, lam, c):
    """exact test W_d(lam) > c (c >= 0)"""
    if d == 4:
        return lam * lam / 64 > c
    # W5 = 2 lam^{5/2} / (225 pi) > c  <=  4 lam^5 > (225 PI_UP c)^2
    return 4 * lam ** 5 > (225 * PI_UP * c) ** 2


def zerolibm_cert():
    """Verify code/c99_zerolibm_cert.json: all 12 C99 binaries libm=0, FMA=0, -O0 == -O2."""
    c = json.loads((HERE / "c99_zerolibm_cert.json").read_text())
    ok = check(c.get("certificate") == "polya_4d_prolate_c99_zerolibm_cert", "zerolibm header")
    ok &= check(c.get("link_libm") is False and c.get("libm") == 0 and c.get("FMA") == 0, "zerolibm flags")
    bins = c.get("binaries", [])
    ok &= check(len(bins) == 12, f"zerolibm binary count {len(bins)} != 12")
    for b in bins:
        nm = b.get("name", "?")
        ok &= check(b.get("libm") == 0 and b.get("fma_O0") == 0 and b.get("fma_O2") == 0, f"zerolibm {nm} fma/libm")
        ok &= check(b.get("compare") == "-O0 == -O2", f"zerolibm {nm} compare")
        ok &= check(all("libm" not in x for x in b.get("needed_O0", []) + b.get("needed_O2", [])), f"zerolibm {nm} needed")
    return bool(ok), len(bins)


def pins():
    base = HERE.parent
    for rel, h in PINS.items():
        got = hashlib.sha256((base / rel).read_bytes()).hexdigest()
        check(got == h, f"sha256 mismatch {rel}: {got}")


def _tables(text):
    """EPS_R, EPS_A (lists of floats, index 1..NEPS) and EPS_CERT (ints) from C source text"""
    import re
    out = {}
    for name in ("EPS_R", "EPS_A"):
        m = re.search(name + r"\[NEPS \+ 1\] = \{0\.0,(.*?)\};", text, re.S)
        out[name] = [float.fromhex(t) for t in re.findall(r"(-?0x[0-9a-fA-Fp.+-]+)", m.group(1))]
    m = re.search(r"EPS_CERT\[NEPS \+ 1\] = \{0,(.*?)\};", text, re.S)
    out["EPS_CERT"] = [int(t) for t in m.group(1).replace("\n", "").split(",") if t.strip()]
    return out


def c99_eps():
    """C99 recertified eps tables dominate the Python tables used by P3"""
    txt = (HERE / "polya_4d5d_eps_c99_out.txt").read_text()
    ok = check("ALL REQUIRE CHECKS PASSED" in txt, "c99 eps: require checks did not pass")
    body = txt.split("---- BEGIN TABLES ----")[1].split("---- END TABLES ----")[0]
    c = _tables(body)
    p = _tables((HERE / "polya_4d5d_hf_eps.h").read_text())
    worst = F(0)
    for name in ("EPS_R", "EPS_A"):
        ok &= check(len(c[name]) == len(p[name]) == 200, f"c99 eps: {name} length")
        for i, (x, y) in enumerate(zip(c[name], p[name]), 1):
            X, Y = F(x), F(y)
            ok &= check(X >= Y > 0, f"c99 eps: {name}[{i}] C99 below Python")
            if Y > 0:
                rel = abs(X - Y) / Y
                worst = max(worst, rel)
                ok &= check(rel <= F(1, 10 ** 10), f"c99 eps: {name}[{i}] rel diff {float(rel):.3e}")
    ok &= check(c["EPS_CERT"] == p["EPS_CERT"], "c99 eps: EPS_CERT differs")
    return ok, float(worst)


def verify(d):
    c = json.loads((RES / f"pillars_cert_d{d}.json").read_text())
    check(c["d"] == d, "d field")
    out = {"d": d}

    # ---- P0
    p = c["P0"]
    j2 = q(p["j2_lo"]); fac = q(p["fac"]); L0 = q(p["lam_floor"])
    check(q(p["j_lo"]) ** 2 >= j2, f"d{d} P0 j2_lo > j_lo^2")
    check(W_gt(d, j2, 1), f"d{d} P0 W(j2_lo) <= 1")
    check(fac ** d <= 4, f"d{d} P0 fac^d > 4")
    check(L0 <= fac * j2, f"d{d} P0 lam_floor > fac*j2_lo")
    out["P0_lam_floor"] = float(L0)

    # ---- P1
    p1 = c["P1"]
    X0 = q(p1["X0"])
    check(X0 * X0 <= L0, f"d{d} P1 start X0^2 not inside P0 floor")
    boxes1 = []
    for t in p1["tiers"]:
        r = q(t["rho_t"]); Xc = q(t["X_cov"]); Lc = q(t["lam_cov_E"])
        check(q(t["rho_pow_dm1_lo"]) <= r ** (d - 1), f"d{d} P1 rho^(d-1) lower bound {r}")
        check(q(t["worst_cell_ratio"]) < q(t["rho_pow_dm1_lo"]) or Xc == X0, f"d{d} P1 worst ratio {r}")
        # lam_cov_E <= Xc^2 rho^{2(d-1)/d}  <=>  lam^d <= Xc^{2d} rho^{2(d-1)}
        check(Lc ** d <= Xc ** (2 * d) * r ** (2 * (d - 1)), f"d{d} P1 lam_cov_E too large at {r}")
        boxes1.append((r, Lc))
    out["P1"] = [(float(r), float(L)) for r, L in boxes1]

    # ---- P1r
    if d == 4:
        r0 = c["P1r_m0_row"]
        check(r0["ok"] is True and q(r0["max_U0_minus_bound"]) <= 0, "d4 m0 row bound")
        out["P1r_m0_row"] = r0["claim"]

    if d == 4:
        tv = json.loads((RES / "tv_cert_d4.json").read_text())
        check(tv.get("all_ok") is True and tv.get("table_dominates_output") is True, "d4 tv cert not all ok")
        df = json.loads((RES / "defect_cert_d4.json").read_text())
        check(df.get("all_ok") is True, "d4 half-integer defect cert not all ok")
        out["P3_inputs_d4"] = "TV table and half-integer defect certificates all_ok"

    # ---- P2
    boxes2 = []
    for t in c["P2"]["tiers"]:
        rn = q(t["rho_n"]); xc = q(t["x_cov"])
        check(q(t["worst_ratio"]) < 1, f"d{d} P2 ratio {rn}")
        # lam ceiling x_cov rho_n^{-2/d}: rational lower bound L with L^d <= xc^d / rn^2
        # integer bisection on lam*10^6: largest k with (k/1e6)^d rn^2 <= xc^d
        S = 10 ** 6
        lo_k, hi_k = 0, 1
        while F(hi_k, S) ** d * rn * rn <= xc ** d:
            hi_k *= 2
        while hi_k - lo_k > 1:
            mid = (lo_k + hi_k) // 2
            if F(mid, S) ** d * rn * rn <= xc ** d:
                lo_k = mid
            else:
                hi_k = mid
        lo = F(lo_k, S)
        check(lo ** d * rn * rn <= xc ** d, f"d{d} P2 ceiling {rn}")
        boxes2.append((rn, lo))
    out["P2"] = [(float(r), float(L)) for r, L in boxes2]

    # ---- P4 compact grid boxes [rho_lo, rho_hi] x (0, lam_max]
    boxes4 = []
    for rel in P4_FILES[d]:
        g = json.loads((HERE.parent / rel).read_text())
        ok = check(g["certificate"] == "polya_4d5d_prolate_compact_grid" and g["d"] == d, f"{rel} header")
        ok &= check(g["status"] == "CERTIFIED" and g["failures"] == 0, f"{rel} status")
        ok &= check(F(g["lam_min"]) <= L0, f"{rel} lam_min above P0 floor (seam open at bottom)")
        lo = F(g["rho_lo_frac"]); hi = F(g["rho_hi_frac"])
        cur = lo
        for st in g["strip_list"]:
            ok &= check(F(st["rho_lo_frac"]) == cur, f"{rel} strip gap at {cur}")
            ok &= check(st["failed"] == 0 and q(st["min_margin"]) >= 0 and st["boxes"] > 0, f"{rel} strip {cur}")
            cur = F(st["rho_hi_frac"])
        ok &= check(cur == hi and len(g["strip_list"]) == g["strips"], f"{rel} strip union != [{lo}, {hi}]")
        if ok:
            boxes4.append((lo, hi, q(g["lam_max"])))
    out["P4"] = [(float(a), float(b), float(L)) for a, b, L in boxes4]

    # ---- coverage profile: covered ceiling as a step function of rho
    marks = sorted({r for r, _ in boxes1} | {r for r, _ in boxes2} | {F(1)}
                   | {a for a, _, _ in boxes4 if a > 0} | {b for _, b, _ in boxes4})
    prof = []
    prev = F(0)
    for m in marks:
        # band (prev, m]: P2 boxes with rn >= m apply on whole band; P1 boxes with rt <= prev apply
        L = L0
        for rn, Lc in boxes2:
            if rn >= m:
                L = max(L, Lc)
        for rt, Lc in boxes1:
            if rt <= prev and prev > 0:
                L = max(L, Lc)
        for a, b, Lc in boxes4:
            if a <= prev and m <= b:
                L = max(L, Lc)
        prof.append((prev, m, L))
        prev = m
    out["ceiling_profile"] = [(float(x), float(y), float(z)) for x, y, z in prof]
    # P3: high frequency strips (d=4 proved via Theorem 6.1; d=5 auxiliary/open).
    hf = RES / f"hf_cert_d{d}.json"
    out["P3"] = hf.exists()
    out["P3_need"] = []
    if hf.exists():
        h = json.loads(hf.read_text())
        ok = check(h["certificate"] == "polya_4d5d_hf_cert" and h["d"] == d, f"d{d} hf header")
        if d == 4:
            ok &= check(h.get("conditional") is False, "d4 hf must be non-conditional (v2.0 zero-libm)")
        else:
            ok &= check(h.get("conditional") is True, "d5 hf must be flagged conditional")
        ok &= check(h["all_hf1_ok"] and h["all_hf2_ok"], f"d{d} hf not all ok")
        strips = []
        cur = None
        for st in h["strips"]:
            lo, hi = F(st["rho_lo"]), F(st["rho_hi"])
            ok &= check(cur is None or lo == cur, f"d{d} hf strip gap at {lo}")
            ok &= check(st["hf1_ok"] and st["hf2_ok"] and q(st["min_net"]) > 0, f"d{d} hf strip {lo}")
            ok &= check(st["lam_hi"] == st["R_start"] ** 2 and st["R_end"] == h["R_tail"], f"d{d} hf strip {lo} R")
            strips.append((lo, hi, F(st["lam_hi"])))
            cur = hi
        out["P3_range"] = (float(strips[0][0]), float(cur))
        if ok:
            for fa, fb, L in prof:
                a, b, L = float(fa), float(fb), float(L)
                hit = [Lh for lo, hi, Lh in strips if lo < fb and fa < hi]
                inside = strips[0][0] <= fa and fb <= cur
                need = float(max(hit)) if inside else None
                out["P3_need"].append((a, b, L, need))
    # P3s: sub-strip certificate (d = 4), 992 rational sub-strips, zero-libm C99 eps tables.
    hs = RES / f"hf_sub_d{d}.json"
    out["P3s_need"] = []
    if hs.exists():
        h = json.loads(hs.read_text())
        ok = check(h["certificate"] == "polya_4d5d_hf_cert_substrip" and h["d"] == d, f"d{d} hf sub header")
        ok &= check(h.get("conditional") is False, f"d{d} hf sub must be non-conditional (v2.0 zero-libm)")
        ok &= check(h["all_hf1_ok"] and h["all_hf2_ok"], f"d{d} hf sub not all ok")
        subs = []
        cur = None
        for st in h["sub"]:
            lo, hi = F(st["rho_lo"]), F(st["rho_hi"])
            ok &= check(cur is None or lo == cur, f"d{d} hf sub gap at {lo}")
            ok &= check(st["hf1_ok"] and st["hf2_ok"] and q(st["min_net"]) > 0 and q(st["hf2_net"]) > 0,
                        f"d{d} hf sub {lo}")
            ok &= check(st["lam_hi"] == st["R_start"] ** 2, f"d{d} hf sub {lo} R")
            subs.append((lo, hi, F(st["lam_hi"])))
            cur = hi
        ok &= check(cur == 1, f"d{d} hf sub does not reach rho = 1")
        out["P3s_range"] = (float(subs[0][0]), float(cur))
        out["P3s_subs"] = subs if ok else []  # exact (lo, hi, lam_hi), used for the needle band edge
        out["P3s_max_lam_hi"] = float(max(L for _, _, L in subs))
        if ok:
            for fa, fb, L in prof:
                hit = [Lh for lo, hi, Lh in subs if lo < fb and fa < hi]
                inside = subs[0][0] <= fa and fb <= cur
                need = max(hit) if inside else None
                out["P3s_need"].append((float(fa), float(fb), float(L), None if need is None else float(need)))
                out.setdefault("P3s_exact", []).append((fa, fb))  # exact band endpoints
    # P3n: needle HF certificate (d = 4), conditional, checked and reported, not counted.
    hn = RES / f"needle_hf_d{d}.json"
    if d == 4 and hn.exists():
        out["P3n"] = needle(c, hn)
    if d == 4 and (RES / "hf3_needle_cert_d4.json").exists():
        out["HF3"] = hf3(c)
    out["gaps"] = [(float(a), float(b), float(L)) for a, b, L in prof]
    out["prof_exact"] = list(prof)
    out["uniform_ceiling"] = float(min(L for _, _, L in prof))
    return out


def section3():
    """Section 3 spectral inputs (Prop 3.4, Lemmas 3.5, 3.6, 3.7), C99 certified for all
    real orders. Checks each certificate's own PASS flags, that the oscillation bounds printed by
    the Prop 3.4 certificate equal (as 17 digit strings) the constants pinned in the eps tables
    certifier, and that the Lemma 3.7 action floors are >= the pinned I_LB values."""
    import re
    src = (HERE / "polya_4d5d_eps_c99.c").read_text()
    pin = {k: v for k, v in re.findall(r"(C_RAD|C_B2_18|C_B2|C_B1_18|C_B1|I_LB_13|I_LB_18) = [ul]bc\(([0-9.]+)\);", src)}
    ok = check(len(pin) == 7, "section3: eps_c99.c pins not found")
    o = json.loads((RES / "polya_4d_prop34_osc_cert.json").read_text())
    ok &= check(o["certificate"] == "polya_4d_prop34_osc_cert" and o["status"] == "CERTIFIED", "prop34 status")
    for k, sect, fld in (("C_RAD", "radial_prolate_osc", "C_osc_rad_ub"),
                         ("C_B2", "angular_B2_osc_half", "C_osc_B2_ub"),
                         ("C_B2_18", "angular_B2_osc_half", "C_osc_B2_1_8_ub"),
                         ("C_B1", "angular_B1_osc_half", "C_osc_B1_ub"),
                         ("C_B1_18", "angular_B1_osc_half", "C_osc_B1_1_8_ub")):
        ok &= check(o[sect][fld + "_str"] == pin.get(k), f"prop34 {fld} != eps pin {k}")
        ok &= check(F(o[sect][fld]) <= F(pin.get(k, "0")), f"prop34 {fld} above eps pin {k}")
    w = json.loads((RES / "polya_4d_lemma35_windows_cert.json").read_text())
    ok &= check(w["certificate"] == "polya_4d_lemma35_windows_cert" and w["PASS"] is True, "lemma35 PASS")
    ok &= check(w["A_equality_u_eq_n2_encloses_1"] is True and float.fromhex(w["A_min_one_minus_ratio_lb_u_gt_n2_hex"]) > 0,
                "lemma35 rate bound")
    ok &= check(float.fromhex(w["B_F1_numerator_max_ub_hex"]) < 0 and float.fromhex(w["B_D_bounds_min_gap_lb_hex"]) > 0,
                "lemma35 window bounds")
    r = json.loads((RES / "polya_4d_lemma36_riccati_cert.json").read_text())
    ok &= check(r["PASS"] is True and r["uncovered_regions"] == 0 and r["prolate_A_bins"] == 210, "lemma36 PASS")
    ok &= check(float.fromhex(r["prolate_A_tail_lead_ub_hex"]) < 0 and float.fromhex(r["bessel_A_tail_lead_ub_hex"]) < 0,
                "lemma36 tail lead must be negative")
    a = json.loads((RES / "polya_4d_lemma37_angular_floor_cert.json").read_text())
    ok &= check(a["PASS"] is True and a["uncovered_regions"] == 0 and a["PASS_vprime1_pos"] is True, "lemma37 PASS")
    ok &= check(float.fromhex(a["A_lb_hex"]) >= 2.262, "lemma37 A < 2.262")
    ok &= check(F(float.fromhex(a["I_theta_k_ge_1_t_le_1_3_lb_hex"])) >= F(pin.get("I_LB_13", "9")), "lemma37 I_13 below pin")
    ok &= check(F(float.fromhex(a["I_theta_k_ge_1_t_le_1_8_lb_hex"])) >= F(pin.get("I_LB_18", "9")), "lemma37 I_18 below pin")
    return bool(ok)


def hf3(c):
    """HF3 thin-needle tail (d = 4): every rho in (0, 1/50] and x = sqrt(rho) lam >= x0_hi,
    under the same 4D template (so conditional on the master inequality assembly). The certificate
    is uniform in rho: every error term is written in the dilation variable x = sqrt(rho) lam (X = b R,
    x = X^2) times explicit powers of rho <= 1/50, each non increasing in X, so one check at X = X0
    covers every rho in (0, 1/50] and every lam with sqrt(rho) lam >= x0_hi (no rho mesh is needed).
    Closes the needle band against the P2 tier rho_n >= 1/50 when x0_hi <= x_cov (exact rationals)."""
    h = json.loads((RES / "hf3_needle_cert_d4.json").read_text())
    ok = check(h["cert"] == "polya_4d_hf3_needle_cert" and h["rho_range"] == "(0, 1/50]" and h["pass"] is True, "hf3 header")
    ok &= check(float.fromhex(h["net_lo"]) > 0, "hf3 net_lo must be > 0")
    tb = (RES / "needle_tv_d4.txt").read_text().split("\n")[1].split()
    ok &= check(float.fromhex(h["I0"]) == float.fromhex(tb[0]) and float.fromhex(h["I1"]) == float.fromhex(tb[1]),
                "hf3 tv integrals differ from pinned tv run")
    tiers = [(q(t["rho_n"]), q(t["x_cov"])) for t in c["P2"]["tiers"] if q(t["worst_ratio"]) < 1]
    xc = max([x for r, x in tiers if r >= F(1, 50)], default=None)
    x0 = F(float.fromhex(h["x0_hi"]))
    ok &= check(xc is not None and x0 <= xc, "hf3 x0 does not mesh with P2")
    return {"ok": bool(ok), "x0_hi": float(x0), "x_cov": float(xc) if xc is not None else None,
            "net_lo": float.fromhex(h["net_lo"])}


def needle(c, path):
    """Needle band check (d = 4). Each run covers rho in [1/den, 2/den] (K rational
    sub-strips) for lam >= lam_hi = R_start^2 (HF-1 rectangles to R_tail, HF-2 beyond), conditional
    on the P3 spectral inputs. P2 covers lam <= x_cov rho^{-1/2} for every rho <= rho_n. The two
    mesh when rho_hi lam_hi^2 <= x_cov^2 on every sub-strip (exact rationals). Returns the closed
    range [rho_min, 1/50] if every check passes."""
    h = json.loads(path.read_text())
    ok = check(h["certificate"] == "polya_4d_needle_hf_cert_combined" and h["d"] == 4, "needle header")
    ok &= check(h.get("conditional") is False, "needle hf must be non-conditional (v2.0 zero-libm)")
    # TV integrals: one run of code/polya_4d_tv_cert.c on [0, r], r >= 1/50, pinned output
    tv_lines = (RES / "needle_tv_d4.txt").read_text().split("\n")
    a = tv_lines[0].split(); b = tv_lines[1].split()
    ok &= check(a[0] == "polya_4d_tv_cert" and float.fromhex(a[1]) == 0.0
                and F(float.fromhex(a[2])) >= F(1, 50), "needle tv interval must be [0, r], r >= 1/50")
    I0, I1 = b[0], b[1]
    # P2 tier with rho_n >= 1/50
    tiers = [(q(t["rho_n"]), q(t["x_cov"])) for t in c["P2"]["tiers"] if q(t["worst_ratio"]) < 1]
    xc = max([x for r, x in tiers if r >= F(1, 50)], default=None)
    ok &= check(xc is not None, "needle: no P2 tier with rho_n >= 1/50")
    runs = sorted(h["runs"], key=lambda r: F(r["rho_lo"]))
    cur = None
    max_x = F(0)
    nsub = 0
    for r in runs:
        lo, hi = F(r["rho_lo"]), F(r["rho_hi"])
        tag = f"needle run [{lo}, {hi}]"
        ok &= check(r["certificate"] == "polya_4d_needle_hf_cert" and r["d"] == 4, tag + " header")
        ok &= check(r["tv_I0"] == I0 and r["tv_I1"] == I1, tag + " tv integrals differ from pinned tv run")
        ok &= check(40 <= r["R_tail"] <= 46000 and r["all_hf1_ok"] is True and r["all_hf2_ok"] is True, tag + " not ok")
        ok &= check(cur is None or lo == cur, f"needle gap at {lo}")
        ok &= check(len(r["sub"]) == r["K"], tag + " K")
        sc = lo
        for s in r["sub"]:
            sl, sh = F(s["rho_lo"]), F(s["rho_hi"])
            ok &= check(sl == sc and sh > sl, f"needle sub gap at {sl}")
            ok &= check(s["hf1_ok"] is True and s["hf2_ok"] is True and s["note"] == ""
                        and q(s["min_net"]) > 0 and q(s["hf2_net"]) > 0, f"needle sub {sl} not ok")
            L = F(s["lam_hi"])
            ok &= check(s["lam_hi"] == s["R_start"] ** 2, f"needle sub {sl} lam_hi != R_start^2")
            # mesh with P2: sqrt(rho) lam_hi <= x_cov on the whole sub-strip
            ok &= check(xc is not None and sh * L * L <= xc * xc, f"needle sub {sl} does not mesh with P2")
            ok &= check(F(s["x_hi"]) ** 2 >= sh * L * L, f"needle sub {sl} x_hi below sqrt(rho_hi) lam_hi")
            max_x = max(max_x, F(s["x_hi"]))
            sc = sh
            nsub += 1
        ok &= check(sc == hi, tag + " sub union")
        cur = hi
    ok &= check(cur == F(1, 50), "needle runs must end at rho = 1/50")
    rho_min = F(runs[0]["rho_lo"])
    return {"ok": bool(ok), "rho_min": rho_min, "runs": len(runs), "subs": nsub,
            "max_x_hi": int(max_x), "x_cov": float(xc) if xc is not None else None}


PROOF_SCRIPTS = [
    "code/polya_3d_prolate_osc_tail_proof.py",
    "code/polya_3d_prolate_tau_y_identity_proof.py",
    "code/polya_4d_prop34_delta_identity_proof.py",
    "code/polya_4d_bottom_state_identity_proof.py",
    "code/polya_4d_eps_envelope_check.py",
]


def proof_scripts():
    """Run every pinned SymPy proof script (exit 0 required)."""
    import subprocess
    ok = True
    for rel in PROOF_SCRIPTS:
        res = subprocess.run([sys.executable, str(HERE.parent / rel)], cwd=str(HERE.parent),
                             capture_output=True, text=True, timeout=3600)
        good = res.returncode == 0
        print(f"proof script {rel}: {'exit 0' if good else 'FAILED exit ' + str(res.returncode)}")
        ok &= check(good, f"proof script {rel} failed")
    return bool(ok)


def main():
    pins()
    zl_ok, zl_n = zerolibm_cert()
    c99_ok, c99_rel = c99_eps()
    global SEC3
    SEC3 = section3()
    reports = [verify(4), verify(5)]
    for r in reports:
        d = r["d"]
        print(f"d={d}: P0 floor lam < {r['P0_lam_floor']:.4f} for all rho")
        print(f"  covered lam ceiling by rho band (P0 u P1 u P2 u P4, low/moderate energy):")
        for a, b, L in r["ceiling_profile"]:
            print(f"    rho in ({a:.3f}, {b:.3f}]  lam <= {L:.2f}")
        if "P1r_m0_row" in r:
            print(f"  m=0 row: {r['P1r_m0_row']}")
        if r["P3_need"]:
            tag_hdr = "Theorem 6.1" if d == 4 else "auxiliary d=5 (open assembly)"
            print(f"  P3 ({tag_hdr}) HF range rho in {r['P3_range']}; 31-strip seam status:")
            for a, b, L, need in r["P3_need"]:
                tag = "needle band (closed by P2 u HF3)" if need is None else ("closed by P3" if need <= L else f"refined by P3s (P3 start {need:.0f} > ceiling {L:.0f})")
                print(f"    rho in ({a:.3f}, {b:.3f}]  {tag}")
        if r["P3s_need"]:
            print(f"  P3s (Theorem 6.1, 992 zero-libm sub-strips) HF range rho in {r['P3s_range']}, "
                  f"max lam_hi {r['P3s_max_lam_hi']:.0f}; per band:")
            closed = 0
            for a, b, L, need in r["P3s_need"]:
                if need is not None and need <= L:
                    closed += 1
                tag = "needle band (0, fl(0.02)]: closed by P2 u HF3 on (0, 1/50] and P3s on (1/50, fl(0.02)]" if need is None else ("closed (lam_hi <= ceiling)" if need <= L else f"OPEN {L:.0f} -> {need:.0f}")
                print(f"    rho in ({a:.3f}, {b:.3f}]  {tag}")
            r["P3s_open"] = len(r["P3s_need"]) - closed
            r["P3s_open_bands"] = [ex for (a, b, L, need), ex in zip(r["P3s_need"], r["P3s_exact"])
                                   if not (need is not None and need <= L)]
            print(f"  P3s: {closed} of {len(r['P3s_need'])} bands closed directly by P3s; {r['P3s_open']} needle band closed by P2 u HF3 + P3s sliver")
        if "P3n" in r:
            n = r["P3n"]
            print(f"  P3n (independent needle HF cross-check, {n['runs']} runs, {n['subs']} rational sub-strips): "
                  f"rho in [{float(n['rho_min']):.6e}, 1/50] closed for lam >= lam_hi, meshing with P2 "
                  f"(max sqrt(rho) lam_hi <= {n['max_x_hi']} <= x_cov {n['x_cov']:.0f}): {str(n['ok']).lower()}")
        if "HF3" in r:
            h = r["HF3"]
            print(f"  HF3 (Theorem 6.1 uniform needle tail, Section 6.3) rho in (0, 1/50], "
                  f"sqrt(rho) lam >= x0_hi {h['x0_hi']:.2f} <= P2 x_cov {h['x_cov']:.0f}, net_lo {h['net_lo']:.6f}: "
                  f"{str(h['ok']).lower()}")
    print(f"zero_libm_c99_12_binaries: {str(zl_ok).lower()} ({zl_n}/12 binaries, libm=0, FMA=0, -O0 == -O2)")
    print(f"Section 3 inputs (Prop 3.4, Lemmas 3.5, 3.6, 3.7) C99 zero-libm certified for all real orders, "
          f"wired to the eps pins: {str(SEC3).lower()}")
    for r in reports:
        d = r["d"]
        print(f"d={d}: low/moderate energy certified for ALL rho in (0, 1] and lam <= {r['uniform_ceiling']:.2f}")
    for r in reports:
        if "P3s_open_bands" in r and "HF3" in r:
            # Exact rationals. HF3 together with P2 closes rho in (0, 1/50]. A band whose
            # upper edge b is the double 0.02 (slightly above 1/50) leaves the sliver (1/50, b]; it is
            # closed only if the checked P3s sub-strips cover it with lam_hi at most the band ceiling L.
            subs = r.get("P3s_subs", [])
            ceil = {(x[0], x[1]): x[2] for x in r.get("prof_exact", [])}
            def sliver_ok(a, b):
                if b <= F(1, 50):
                    return True
                L = ceil.get((F(a), F(b)))
                hit = [Lh for lo, hi, Lh in subs if lo < b and F(1, 50) < hi]
                return (L is not None and bool(subs) and subs[0][0] <= F(1, 50) and b <= subs[-1][1]
                        and bool(hit) and max(hit) <= L)
            rest = [ab for ab in r["P3s_open_bands"] if not (r["HF3"]["ok"] and sliver_ok(*ab))]
            nbands = len(r["prof_exact"])
            print(f"d=4 exact-rational seam cover (P0 u P1 u P2 u P4 u P3s u HF3): "
                  f"{nbands - len(rest)} of {nbands} bands closed, {len(rest)} open bands")
            print(f"complete_modulo_assembly_4d: {str(len(rest) == 0 and SEC3 and not FAIL).lower()} (open bands: {len(rest)})")
            r["mod_assembly_ok"] = (len(rest) == 0 and SEC3 and not FAIL)
    print(f"C99 zero-libm eps tables (nu = 1/2..100, used directly by all 4D HF certifiers): {str(c99_ok).lower()} "
          f"(max rel diff vs Python {c99_rel:.2e}, C99 >= Python everywhere)")
    scripts_ok = proof_scripts()
    r4 = reports[0]
    complete_4d = bool(r4.get("mod_assembly_ok")) and SEC3 and zl_ok and c99_ok and scripts_ok and not FAIL
    check(complete_4d, "complete_proof_4d did not pass")
    print(f"complete_proof_4d: {str(complete_4d).lower()} (all {len(r4['prof_exact'])} of {len(r4['prof_exact'])} d=4 bands closed with 0 gaps; "
          f"zero-libm 12/12: {str(zl_ok).lower()}; Section 3 certified: {str(SEC3).lower()}; SymPy proof scripts exit 0: {str(scripts_ok).lower()})")
    print("  analytic foundation (hand-checked written proofs, not formalized in Lean): "
          "paper.md Sections 2 to 6 (separation of variables, Theorems A and B, Lemmas 5.1 to 5.11, Theorem 6.1) and [FLPS23] ball/Bessel bounds")
    print("d5_auxiliary_status: partial (53 rho bands above compact grid; d = 5 assembly is an open problem not claimed in paper.md)")
    if FAIL:
        print("FAIL:")
        for f in FAIL:
            print("  " + f)
        sys.exit(1)
    print("ALL SEAM CHECKS PASS (exact rationals, zero-libm 12/12, pins match, 0 d=4 gaps)")


if __name__ == "__main__":
    main()
