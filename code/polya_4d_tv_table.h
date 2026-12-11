/*
 * polya_4d_tv_table.h  (Piece 2 output, used by polya_4d5d_hf_cert.c for d = 4)
 *
 * Certified upper bounds I0 >= int_0^1 V(t) dt and I1 >= int_0^1 t V(t) dt for the 4D Abel
 * total-variation term, produced by code/polya_4d_tv_cert.c on the build host (FE_UPWARD, FMA 0,
 * -O2 output byte identical to -O0, 814 boxes per strip), see results/tv_cert_d4.json.
 * Indexed by the hf cert run strip 0..30: 0..28 are the [Per26] strips, 29 = [99/100, 199/200]
 * (sub-strip [0.99, 0.995]), 30 = [199/200, 1] (max over the sub-strips [0.995, 0.999],
 * [0.999, 0.9999], [0.9999, 1]).  The TV bound is applied pointwise in rho: a rho in the
 * strip lies in one sub-strip c, so err_tv(rho) <= (N/(4 rl_c))(N I1_c + I0_c), and rl_c >= 199/200
 * together with I0_c <= max_c I0_c, I1_c <= max_c I1_c gives the strip 30 entries below.
 *
 * Signed-by: mik-tf <mik-tf@noreply.invalid>
 */
#ifndef POLYA_4D_TV_TABLE_H
#define POLYA_4D_TV_TABLE_H
#define NTV4 31
static const double TV_I0_D4[NTV4] = {
    0x1.f075553cc4f8fp+0, 0x1.ef51215b8fc9ap+0, 0x1.eeb9d6f24bea8p+0, 0x1.ebe75fc2d9cf7p+0,
    0x1.e8b54c1698001p+0, 0x1.e713370cedff3p+0, 0x1.df84d19d8ccbbp+0, 0x1.d742ea39224a3p+0,
    0x1.d0d66636ee078p+0, 0x1.c86c9ca803cd4p+0, 0x1.b10a7e3cff4b5p+0, 0x1.9951188990607p+0,
    0x1.81c594b83724dp+0, 0x1.6aaa2d03a9677p+0, 0x1.54243556fdb2bp+0, 0x1.3e3e58098067dp+0,
    0x1.28f7f7541a994p+0, 0x1.1444dde5089c2p+0, 0x1.fff992c9a4ac3p-1, 0x1.d62c0614cdbf3p-1,
    0x1.ab058e2e8f2fcp-1, 0x1.8008dd888361dp-1, 0x1.55204757b1e35p-1, 0x1.2a78da8bc9ae6p-1,
    0x1.de77d850312b2p-2, 0x1.499d5e7c3e1ccp-2, 0x1.2166f43d83d41p-2, 0x1.46f8477755678p-3,
    0x1.24bd25c1f8fccp-3, 0x1.0427c8d85d008p-3, 0x1.c41fef5c19766p-4
};
static const double TV_I1_D4[NTV4] = {
    0x1.7b6e50a94c4f6p-1, 0x1.7b1b453132e38p-1, 0x1.7af3e46733238p-1, 0x1.7a03c33a40916p-1,
    0x1.78d28e28c52bfp-1, 0x1.784211edd4f79p-1, 0x1.74ed74bef7df2p-1, 0x1.70d3154f6f77cp-1,
    0x1.6d7738d5f67e3p-1, 0x1.68e66f9e13b44p-1, 0x1.59ca35a2e131ep-1, 0x1.489be73b328cdp-1,
    0x1.36127e9ae169bp-1, 0x1.22b2d9840b446p-1, 0x1.0ee25968ee58p-1, 0x1.f5d310a0820a5p-2,
    0x1.cdfe30e64c7e1p-2, 0x1.a692fb695ff1p-2, 0x1.7fca2448a3b4fp-2, 0x1.597ba1de9855fp-2,
    0x1.3358d3fc70532p-2, 0x1.0e0b5f226d312p-2, 0x1.d2f012d9be45fp-3, 0x1.8b800ded98459p-3,
    0x1.286f72767816cp-3, 0x1.62939370edfbfp-4, 0x1.25908b031343ep-4, 0x1.f44fa1e99e0b5p-6,
    0x1.a84ea9689b9e8p-6, 0x1.5de514b098302p-6, 0x1.ee7f9b09912ebp-7
};
#endif
