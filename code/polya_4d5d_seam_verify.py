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

P3, P3s, P3n and HF3 are valid only given the written master inequality of the paper, so they are
checked and reported but never counted toward the machine-only flag complete_proof_{d}d.

The spectral inputs (Prop 3.4 oscillation, Lemma 3.5 windows, Lemma 3.6 discrete Riccati, Lemma 3.7
angular floor) are C99 certified for every real order; section3() requires each certificate PASS and
its constants to equal the pins of polya_4d5d_eps_c99.c. The C99 eps tables (nu = 1/2..100,
polya_4d5d_eps_c99_out.txt) are checked against polya_4d5d_hf_eps.h.

Printed flags:
  complete_proof_{d}d                        machine checks alone (false for d = 4 and d = 5)
  complete_modulo_assembly_4d                every d = 4 band closed by checked P3/P3s/HF3 bands
  complete_proof_4d_assuming_written_proofs  the previous flag, Section 3 inputs certified, and every
                                             SymPy proof script run here to exit 0. It is true only
                                             given the written proofs of paper.md, which are checked
                                             by hand, not by machine.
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
    "code/polya_4d5d_pillars_cert.c": "85209154a8782288e8f9e05fea7fbfb5015b28640c5198414405c797c8b8425c",
    "results/pillars_cert_d4.json": "19806b6c5c872db644d73dee2147ab77d633f4678126bf18681f4569977a407c",
    "results/pillars_cert_d5.json": "953a136e51c3cc3cb6d2f4863b8c101c62042b5579ecd5d8682d06943c717f45",
    "code/polya_4d5d_compact_cert.c": "ab83a723dcbc8312c104f8225bab39b85a0dd3127897caf766018beaf23f062a",
    "results/compact_cert_d4.json": "ee4b7e347ae6e254c8c73c0a32f4d5291b1af0c71db96889bc8c9d21df4b1112",
    "results/compact_cert_d5.json": "d6ea1952fc6e87e054b7c506464338996ca0379cf796b4ccd6a5ce40718d766c",
    "results/compact_cert_d4_edge.json": "5fb44dfdc42a6a58c5818bf800b9350b825273826281caffe77965c49e404b23",
    "results/compact_cert_d5_edge.json": "6c8715d3ad0a17eb1bf412ff59ce41e7efc99036365891f2f576750a0c37f549",
    # high frequency certifier, sub mode (NEPS = 200); results/hf_cert_d4.json was produced by an
    # earlier revision of the same sources (hf_cert.c 0503542d..., hf_eps.h ef953c50...).
    "code/polya_4d5d_hf_cert.c": "00e57344ee63ad7c5cf1ac1c65c4c08906cd208a08a951babb3d5d43d8c43a86",
    "code/polya_4d5d_hf_eps.h": "f7db75157193e9b554df825fd528ad38937749ec270b72d94ba866c495eda979",
    "results/hf_cert_d4.json": "b88837ced4e898db712455a7f2058f4ff0d41f76cbd96b23f6af30a02291c91d",
    "results/hf_cert_d5.json": "5e29c6df4c9e81b568eed66e4051cb0bd1a94eb9687c6c6abc6c3272ea88e50d",
    "results/compact_hi/MANIFEST.sha256": "17f4778354e00f552c31b5fca2319ab009ce4e0538145ff3d2501e314d84eb09",
    "code/polya_4d_tv_table.h": "2b7448516683ccda2828b939f425c8190f652c2703fbff2675254b205bec8948",
    "code/polya_4d_tv_cert.c": "3ff35954a32247eb6294838d28f3a3fd1d823b21d24b176ba39ceb6bc4bcfa65",
    "results/tv_cert_d4.json": "89a829f8c3c1622a45cf834f05c92e74a040791969494445a5d546a2303bea56",
    "results/tv_cert_d4_raw.txt": "9c4e2be9eda53b68c3cf64acc9397a0d6e39ef3071caca34f49fcba8052153d5",
    "code/polya_4d_defect_cert.c": "9c30b72dcce7ce99174edb16b9f5189e8282e220117d337f41915f535c5c6781",
    "results/defect_cert_d4.json": "7b155b0460b38741c2dccf03533a71f23259cd44028fd31981c567782c1820ea",
    "code/polya_4d5d_hf_eps_gen.py": "0d4aeb3e251fdf660ef7ff3b43d670e9af5fbc3bfeafc959444b5259e80a572a",
    "results/hf_sub_d4.json": "9ab75121bffba32501c43ccc09c75e83ff5be520c9b28353cea2dca6ab7ef42d",
    # C99 outward rounded recertification of the eps tables (numeric inputs of P3)
    "code/polya_4d5d_eps_c99.c": "cba63e1adde7ca36590a64443264950df2046fbcba9fba27686eb1852bcc442d",
    "code/polya_4d5d_eps_c99_out.txt": "40cf8b448a6842ecfc67be509ba0b86b286cefb6d3ce1dac77258ff1de332b36",
    "code/polya_4d5d_hf_eps_c99.h": "76b72bab4d572e482888bcb954eca27bc4c39103b8f74464b19df31ac6ca42fe",
    "results/hf_sub_d4_c99eps.json": "145df6a9917f564a970210405b0deca8871bbcf99188b02ff9a303350f9f8752",
    # needle band rho in [1/1677721600, 1/50] (d = 4), HF-1 + HF-2, conditional on P3
    "code/polya_4d_needle_hf_cert.c": "8a1d3b6f7d82961acbcbbd41ab445f4a2083dcaef7ba91501dc1f5f1cfa7c509",
    "results/needle_hf_d4.json": "65ccac793029fa5619c5ab05a80068e099bf9f0f6e0204c6887d7adb58290bc9",
    "results/needle_tv_d4.txt": "28ab2851a8f912a8163a2882e8f2603b76c43ad37d6610411b3d8602b54c629e",
    # HF3 thin-needle tail, rho in (0, 1/50], x = sqrt(rho) lam >= 2992.09 (same 4D template)
    "code/polya_4d_hf3_needle_cert.c": "9c2182805838d5aebe51280f18374f02e0d6e3d902735ac6b1a7120c97226389",
    "results/hf3_needle_cert_d4.json": "1020df71f5f5d3fdc8a495c1b2db6ecd29444d279a05f55dd197578bfe481f4f",
    # spectral inputs certified in C99 for all real orders (Prop 3.4, Lemmas 3.5, 3.6, 3.7)
    "code/polya_4d_prop34_osc_cert.c": "7d2dd098986dc822bae0cf8c6d7dd7e33f406d97fab40b29ba1dedc2a5134530",
    "results/polya_4d_prop34_osc_cert.json": "350ea08028cda3ee9243dfc5be883ff680b6acfb5f5fe961d738ac2d285846b3",
    "code/polya_4d_lemma35_windows_cert.c": "49df7409c9d8c9d2b75bdd2be3f1a78fe313be89e4964ffa00fdc09469d3a61f",
    "results/polya_4d_lemma35_windows_cert.json": "e931647088afbdc7d6e2463005e53fe31de4ef87a5c2b436159c96805bbc6ee4",
    "code/polya_4d_lemma36_riccati_cert.c": "26d1ba44ef3aaf447b018c532a29412afb6976d6dd53fee8c60ab7a2608e2a79",
    "results/polya_4d_lemma36_riccati_cert.json": "13ad5e52a53792a120e5da821a94ec79c1f1d866bf698ad4d44b70bdc7ce9132",
    "code/polya_4d_lemma37_angular_floor_cert.c": "244d250ece455ca7911c081f5abd715c308fa87c64c955ab5148fddfa50c728b",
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
    # P3: conditional high frequency certificate, checked and reported, not counted.
    hf = RES / f"hf_cert_d{d}.json"
    out["P3"] = hf.exists()
    out["P3_need"] = []
    if hf.exists():
        h = json.loads(hf.read_text())
        ok = check(h["certificate"] == "polya_4d5d_hf_cert" and h["d"] == d, f"d{d} hf header")
        ok &= check(h["conditional"] is True, f"d{d} hf must be flagged conditional")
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
    # P3s: sub-strip certificate (d = 4), conditional, checked and reported, not counted.
    hs = RES / f"hf_sub_d{d}.json"
    out["P3s_need"] = []
    if hs.exists():
        h = json.loads(hs.read_text())
        ok = check(h["certificate"] == "polya_4d5d_hf_cert_substrip" and h["d"] == d, f"d{d} hf sub header")
        ok &= check(h["conditional"] is True, f"d{d} hf sub must be flagged conditional")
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
    ok &= check(h["conditional"] is True, "needle hf must be flagged conditional")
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
    c99_ok, c99_rel = c99_eps()
    global SEC3
    SEC3 = section3()
    reports = [verify(4), verify(5)]
    for r in reports:
        d = r["d"]
        print(f"d={d}: P0 floor lam < {r['P0_lam_floor']:.4f} for all rho")
        print(f"  covered lam ceiling by rho band (P0 u P1 u P2 u P4, rigorous):")
        for a, b, L in r["ceiling_profile"]:
            print(f"    rho in ({a:.3f}, {b:.3f}]  lam <= {L:.2f}")
        if "P1r_m0_row" in r:
            print(f"  m=0 row: {r['P1r_m0_row']}")
        if r["P3_need"]:
            print(f"  P3 (CONDITIONAL, not counted) HF range rho in {r['P3_range']}; lam a grid must reach per band:")
            for a, b, L, need in r["P3_need"]:
                tag = "outside HF range" if need is None else ("closed if P3 holds" if need <= L else f"needs grid {L:.0f} -> {need:.0f}")
                print(f"    rho in ({a:.3f}, {b:.3f}]  {tag}")
        if r["P3s_need"]:
            print(f"  P3s (CONDITIONAL, not counted) sub-strip HF range rho in {r['P3s_range']}, "
                  f"max lam_hi {r['P3s_max_lam_hi']:.0f}; per band:")
            closed = 0
            for a, b, L, need in r["P3s_need"]:
                if need is not None and need <= L:
                    closed += 1
                tag = "outside HF range" if need is None else ("closed if P3 holds" if need <= L else f"needs grid {L:.0f} -> {need:.0f}")
                print(f"    rho in ({a:.3f}, {b:.3f}]  {tag}")
            r["P3s_open"] = len(r["P3s_need"]) - closed
            r["P3s_open_bands"] = [ex for (a, b, L, need), ex in zip(r["P3s_need"], r["P3s_exact"])
                                   if not (need is not None and need <= L)]
            print(f"  P3s: {closed} of {len(r['P3s_need'])} bands closed if P3 holds, {r['P3s_open']} open")
        if "P3n" in r:
            n = r["P3n"]
            print(f"  P3n (CONDITIONAL, not counted) needle HF, {n['runs']} runs, {n['subs']} rational sub-strips: "
                  f"rho in [{float(n['rho_min']):.6e}, 1/50] covered for lam >= lam_hi, meshing with P2 "
                  f"(max sqrt(rho) lam_hi <= {n['max_x_hi']} <= x_cov {n['x_cov']:.0f}): {str(n['ok']).lower()}")
            if n["ok"]:
                print(f"  needle band (0, 1/50]: closed if P3 holds on [{n['rho_min']}, 1/50]; "
                      f"OPEN on (0, {n['rho_min']}) for sqrt(rho) lam > {n['x_cov']:.0f}")
        if "HF3" in r:
            h = r["HF3"]
            print(f"  HF3 (relies on the written Section 8 assembly) needle tail rho in (0, 1/50], "
                  f"sqrt(rho) lam >= x0_hi {h['x0_hi']:.2f} <= P2 x_cov {h['x_cov']:.0f}, net_lo {h['net_lo']:.6f}: "
                  f"{str(h['ok']).lower()}")
    print(f"Section 3 inputs (Prop 3.4, Lemmas 3.5, 3.6, 3.7) C99 certified for all real orders, "
          f"wired to the eps pins: {str(SEC3).lower()}")
    total_gaps = 0
    for r in reports:
        d = r["d"]
        print(f"d={d}: certified for ALL rho in (0, 1] and lam <= {r['uniform_ceiling']:.2f}")
        print(f"d={d}: P3 high frequency certificate present: {r['P3']} (conditional, not counted)")
        print(f"d={d}: gaps left by P0 to P4 alone (rho band, lam above ceiling): {len(r['gaps'])}")
        total_gaps += len(r["gaps"])
    for r in reports:
        if "P3s_open" in r:
            print(f"conditional_complete_{r['d']}d (every band closed if P3 holds): "
                  f"{str(r['P3s_open'] == 0 and not FAIL).lower()} (open bands: {r['P3s_open']}"
                  + (f"; the needle band is open only on rho < {r['P3n']['rho_min']}"
                     if r.get("P3n", {}).get("ok") else "") + ")")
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
            print(f"complete_modulo_assembly_{r['d']}d (Section 3 inputs certified; every band closed by P3/P3s/HF3 "
                  f"given the written master inequality): "
                  f"{str(len(rest) == 0 and SEC3 and not FAIL).lower()} (open bands: {len(rest)})")
            r["mod_assembly_ok"] = (len(rest) == 0 and SEC3 and not FAIL)
    print(f"C99-recertified numerics (eps tables nu = 1/2..100, inputs of P3 only): {str(c99_ok).lower()} "
          f"(max rel diff vs Python {c99_rel:.2e}, C99 >= Python everywhere)")
    # complete_proof_{d}d counts the machine checks alone. complete_proof_4d_assuming_written_proofs
    # additionally counts the HF bands, whose validity rests on the written proofs of paper.md.
    scripts_ok = proof_scripts()
    all_done = True
    for r in reports:
        done, left = (len(r["gaps"]) == 0 and not FAIL), len(r["gaps"])
        all_done = all_done and done
        print(f"complete_proof_{r['d']}d (machine checks alone, HF certificates not counted): "
              f"{str(done).lower()} (uncovered d={r['d']} gaps: {left})")
    for r in reports:
        if r["d"] != 4:
            continue
        assum = bool(r.get("mod_assembly_ok")) and SEC3 and scripts_ok and not FAIL
        print(f"complete_proof_4d_assuming_written_proofs: {str(assum).lower()} (all {len(r['gaps'])} d=4 gaps closed by "
              f"checked P3/P3s/HF3 bands: {str(bool(r.get('mod_assembly_ok'))).lower()}; Section 3 certified: "
              f"{str(SEC3).lower()}; SymPy proof scripts exit 0: {str(scripts_ok).lower()})")
        print("  relies on the written proofs of paper.md Sections 3 to 7 "
              "(spectral inputs, prolate row counts, assembly lemmas, master inequality); these are not machine checked")
    complete = all_done and not FAIL
    print(f"complete_proof (d = 4 and d = 5, machine checks alone): {str(complete).lower()}")
    if FAIL:
        print("FAIL:")
        for f in FAIL:
            print("  " + f)
        sys.exit(1)
    print("ALL SEAM CHECKS PASS (exact rationals, pins match)")


if __name__ == "__main__":
    main()
