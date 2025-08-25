#include "lanes_rqhat.h"
#include "lanes_mod.h"

static const uint64_t l_inv = 1292252848315686915ULL;

static const uint64_t zeta_rqhat[LANES_L] = {0,
                                             15309534452918227473ULL,
                                             1441476195723759768ULL,
                                             15473133325820291195ULL,
                                             6969354039420396171ULL,
                                             8156019709824759973ULL,
                                             6998183151042788213ULL,
                                             4065494866158964331ULL,
                                             8315332943953142396ULL,
                                             3801024337331293016ULL,
                                             12475140448717527248ULL,
                                             2641183489302420022ULL,
                                             1871746687454754416ULL,
                                             4953568989795301330ULL,
                                             1823101169147695433ULL,
                                             8159293308964994983ULL,
                                             3815745638452354887ULL,
                                             15496350592468193045ULL,
                                             7040801783678316293ULL,
                                             11541889832361780809ULL,
                                             6720234794016844547ULL,
                                             7488226374682364421ULL,
                                             4457846305279597834ULL,
                                             15096133444985166152ULL,
                                             9330993326473681556ULL,
                                             12272275702400135836ULL,
                                             595693894531704885ULL,
                                             2514763192429374614ULL,
                                             6299926103598993263ULL,
                                             5686780160048809646ULL,
                                             4859135961901600127ULL,
                                             241382721893879515ULL};
static const uint64_t zeta_rqhat_inv[LANES_L] = {0,
                                                 16078040574103522320ULL,
                                                 2973610747889260422ULL,
                                                 17005267877985791849ULL,
                                                 14381249207550587286ULL,
                                                 11448560922666763404ULL,
                                                 10290724363884791644ULL,
                                                 11477390034289155446ULL,
                                                 10287450764744556634ULL,
                                                 16623642904561856184ULL,
                                                 13493175083914250287ULL,
                                                 16574997386254797201ULL,
                                                 15805560584407131595ULL,
                                                 5971603624992024369ULL,
                                                 14645719736378258601ULL,
                                                 10131411129756409221ULL,
                                                 18205361351815672102ULL,
                                                 13587608111807951490ULL,
                                                 12759963913660741971ULL,
                                                 12146817970110558354ULL,
                                                 15931980881280177003ULL,
                                                 17851050179177846732ULL,
                                                 6174468371309415781ULL,
                                                 9115750747235870061ULL,
                                                 3350610628724385465ULL,
                                                 13988897768429953783ULL,
                                                 10958517699027187196ULL,
                                                 11726509279692707070ULL,
                                                 6904854241347770808ULL,
                                                 11405942290031235324ULL,
                                                 2950393481241358572ULL,
                                                 14630998435257196730ULL};

void lanes_rqhat_ntt(LANES_Rqhat *a) {
  size_t t = LANES_DHAT >> 1, m, i, j, j_first, j_last;
  uint64_t u, v;

  for (i = 0; i < LANES_DHAT >> 1; i++) {
    u = lanes_modqhat_plantard_convert(a->poly[i]);
    v = lanes_modqhat_plantard_const(a->poly[i + (LANES_DHAT >> 1)],
                                     zeta_rqhat[1]);

    a->poly[i] = con_sub(u + v, lanes_qhat);
    a->poly[i + (LANES_DHAT >> 1)] = con_add(u - v, lanes_qhat);
  }

  for (m = 2; m < LANES_L; m <<= 1) {
    t >>= 1;
    for (i = 0; i < m; i++) {
      j_first = 2 * i * t;
      j_last = j_first + t;
      /* butterfly: (u,v)-->(u+v*omega,u-v*omega) */
      for (j = j_first; j < j_last; j++) {
        u = a->poly[j];
        v = lanes_modqhat_plantard_const(a->poly[j + t], zeta_rqhat[m + i]);

        a->poly[j] = con_sub(u + v, lanes_qhat);
        a->poly[j + t] = con_add(u - v, lanes_qhat);
      }
    }
  }
}

void lanes_rqhat_intt(LANES_Rqhat *a) {
  size_t t = lanes_subring_size, m, i, j, j_first, j_last, h;
  uint64_t u, v;

  for (m = LANES_L; m > 2; m >>= 1) {
    j_first = 0;
    h = m >> 1;
    for (i = 0; i < h; i++) {
      j_last = j_first + t;
      for (j = j_first; j < j_last; j++) {
        /* butterfly: (u,v)-->(u+v, (u-v)*omega) */
        u = a->poly[j];
        v = a->poly[j + t];

        a->poly[j] = con_sub(u + v, lanes_qhat);
        a->poly[j + t] = lanes_modqhat_plantard_const(
            con_add(u - v, lanes_qhat), zeta_rqhat_inv[h + i]);
      }
      j_first += (t << 1);
    }
    t <<= 1;
  }

  for (j = 0; j < (LANES_DHAT >> 1); j++) {
    u = a->poly[j];
    v = a->poly[j + (LANES_DHAT >> 1)];

    a->poly[j] =
        lanes_modqhat_plantard_const(con_sub(u + v, lanes_qhat), l_inv);
    a->poly[j + (LANES_DHAT >> 1)] = lanes_modqhat_plantard_const(
        con_add(u - v, lanes_qhat), zeta_rqhat_inv[1]);
  }
}

static inline void mul_4_plus(int64_t *out, const int64_t *a, const int64_t *b,
                              const uint64_t zeta) {
  out[0] = lanes_modqhat(lanes_modqhat_plantard(a[0], b[0]) +
                         lanes_modqhat_plantard_const(
                             lanes_modqhat(lanes_modqhat_plantard(a[1], b[3]) +
                                           lanes_modqhat_plantard(a[2], b[2]) +
                                           lanes_modqhat_plantard(a[3], b[1])),
                             zeta));
  out[1] = lanes_modqhat(lanes_modqhat_plantard(a[0], b[1]) +
                         lanes_modqhat_plantard(a[1], b[0]) +
                         lanes_modqhat_plantard_const(
                             lanes_modqhat(lanes_modqhat_plantard(a[2], b[3]) +
                                           lanes_modqhat_plantard(a[3], b[2])),
                             zeta));
  out[2] = lanes_modqhat(
      lanes_modqhat_plantard(a[0], b[2]) + lanes_modqhat_plantard(a[1], b[1]) +
      lanes_modqhat_plantard(a[2], b[0]) +
      lanes_modqhat_plantard_const(lanes_modqhat_plantard(a[3], b[3]), zeta));
  out[3] = lanes_modqhat(
      lanes_modqhat_plantard(a[0], b[3]) + lanes_modqhat_plantard(a[1], b[2]) +
      lanes_modqhat_plantard(a[2], b[1]) + lanes_modqhat_plantard(a[3], b[0]));
}

static inline void mul_4_minus(int64_t *out, const int64_t *a, const int64_t *b,
                               const uint64_t zeta) {
  out[0] = lanes_modqhat(lanes_modqhat_plantard(a[0], b[0]) + lanes_qhat -
                         lanes_modqhat_plantard_const(
                             lanes_modqhat(lanes_modqhat_plantard(a[1], b[3]) +
                                           lanes_modqhat_plantard(a[2], b[2]) +
                                           lanes_modqhat_plantard(a[3], b[1])),
                             zeta));
  out[1] = lanes_modqhat(lanes_modqhat_plantard(a[0], b[1]) +
                         lanes_modqhat_plantard(a[1], b[0]) + lanes_qhat -
                         lanes_modqhat_plantard_const(
                             lanes_modqhat(lanes_modqhat_plantard(a[2], b[3]) +
                                           lanes_modqhat_plantard(a[3], b[2])),
                             zeta));
  out[2] = lanes_modqhat(
      lanes_modqhat_plantard(a[0], b[2]) + lanes_modqhat_plantard(a[1], b[1]) +
      lanes_modqhat_plantard(a[2], b[0]) + lanes_qhat -
      lanes_modqhat_plantard_const(lanes_modqhat_plantard(a[3], b[3]), zeta));
  out[3] = lanes_modqhat(
      lanes_modqhat_plantard(a[0], b[3]) + lanes_modqhat_plantard(a[1], b[2]) +
      lanes_modqhat_plantard(a[2], b[1]) + lanes_modqhat_plantard(a[3], b[0]));
}

void lanes_rqhat_mul(LANES_Rqhat *out, const LANES_Rqhat *a,
                     const LANES_Rqhat *b) {
  size_t i;
  int64_t buf[LANES_DHAT];

  for (i = 0; i < (LANES_L >> 1); i++) {
    mul_4_plus(
        buf + i * lanes_subring_size * 2, a->poly + i * lanes_subring_size * 2,
        b->poly + i * lanes_subring_size * 2, zeta_rqhat[(LANES_L >> 1) + i]);
    mul_4_minus(buf + i * lanes_subring_size * 2 + lanes_subring_size,
                a->poly + i * lanes_subring_size * 2 + lanes_subring_size,
                b->poly + i * lanes_subring_size * 2 + lanes_subring_size,
                zeta_rqhat[(LANES_L >> 1) + i]);
  }
  for (i = 0; i < LANES_DHAT; i++) {
    out->poly[i] = buf[i];
  }
}

void lanes_rqhat_add_nomodqhat(LANES_Rqhat *out, const LANES_Rqhat *a,
                               const LANES_Rqhat *b) {
  size_t i;

  for (i = 0; i < LANES_DHAT; i++) {
    out->poly[i] = a->poly[i] + b->poly[i];
  }
}

void lanes_rqhat_sub_nomodqhat(LANES_Rqhat *out, const LANES_Rqhat *a,
                               const LANES_Rqhat *b) {
  size_t i;

  for (i = 0; i < LANES_DHAT; i++) {
    out->poly[i] = a->poly[i] - b->poly[i] + lanes_qhat;
  }
}

static void lanes_rqhat_inner_product_nomodqhat(LANES_Rqhat *out,
                                                const LANES_Rqhat *a,
                                                const LANES_Rqhat *b,
                                                const size_t len) {
  size_t i;
  LANES_Rqhat buf;

  lanes_rqhat_mul(out, a, b);

  for (i = 1; i < len; i++) {
    lanes_rqhat_mul(&buf, a + i, b + i);
    lanes_rqhat_add_nomodqhat(out, out, &buf);
  }
}

void lanes_rqhat_modqhat(LANES_Rqhat *a) {
  size_t i;
  for (i = 0; i < LANES_DHAT; i++) {
    a->poly[i] = lanes_modqhat(a->poly[i]);
  }
}

void lanes_rqhat_add(LANES_Rqhat *out, const LANES_Rqhat *a,
                     const LANES_Rqhat *b) {
  lanes_rqhat_add_nomodqhat(out, a, b);
  lanes_rqhat_modqhat(out);
}

void lanes_rqhat_sub(LANES_Rqhat *out, const LANES_Rqhat *a,
                     const LANES_Rqhat *b) {
  lanes_rqhat_sub_nomodqhat(out, a, b);
  lanes_rqhat_modqhat(out);
}

void lanes_rqhat_inner_product_nomodqhat_B0(LANES_Rqhat *out,
                                            const LANES_Rqhat *B0vec,
                                            const LANES_Rqhat *x,
                                            const size_t index) {
  lanes_rqhat_inner_product_nomodqhat(out, B0vec + LANES_LHAT, x + LANES_LHAT,
                                      LANES_SECRET_DIM - LANES_LHAT);
  lanes_rqhat_add_nomodqhat(out, x + index, out);
}

void lanes_rqhat_inner_product_B0(LANES_Rqhat *out, const LANES_Rqhat *B0vec,
                                  const LANES_Rqhat *x, const size_t index) {
  lanes_rqhat_inner_product_nomodqhat_B0(out, B0vec, x, index);
  lanes_rqhat_modqhat(out);
}

void lanes_rqhat_inner_product_nomodqhat_b(LANES_Rqhat *out,
                                           const LANES_Rqhat *bvec,
                                           const LANES_Rqhat *x,
                                           const size_t index) {
  lanes_rqhat_inner_product_nomodqhat(out, bvec + LANES_SECRET_DIM - LANES_NHAT,
                                      x + LANES_SECRET_DIM - LANES_NHAT,
                                      LANES_NHAT);
  lanes_rqhat_add_nomodqhat(out, x + LANES_LHAT + index, out);
}

void lanes_rqhat_inner_product_b(LANES_Rqhat *out, const LANES_Rqhat *bvec,
                                 const LANES_Rqhat *x, const size_t index) {
  lanes_rqhat_inner_product_nomodqhat_b(out, bvec, x, index);
  lanes_rqhat_modqhat(out);
}

/* Algorithm 5 in: Jieyu Zheng, Feng He, Shiyu Shen, Chenxi Xue, & Yunlei Zhao.
 * (2022). Parallel Small Polynomial Multiplication for Dilithium: A Faster
 * Design and Implementation. ACSAC 2022. */
void lanes_r_pspm(LANES_Rqhat_16 *u, const LANES_Rqhat_16 *c,
                  const LANES_Rqhat_16 *a) {
  int16_t w[LANES_DHAT * 2] = {0};
  size_t i, j;

  for (i = 0; i < LANES_DHAT; i++) {
    if (c->poly[i] == 1) {
      for (j = 0; j < LANES_DHAT; j++) {
        w[i + j] += a->poly[j];
      }
    }
    if (c->poly[i] == -1) {
      for (j = 0; j < LANES_DHAT; j++) {
        w[i + j] -= a->poly[j];
      }
    }
  }
  for (i = 0; i < LANES_DHAT; i++) {
    u->poly[i] = w[i] - w[i + LANES_DHAT];
  }
}

void lanes_r_add(LANES_Rqhat_16 *out, const LANES_Rqhat_16 *a,
                 const LANES_Rqhat_16 *b) {
  size_t i;

  for (i = 0; i < LANES_DHAT; i++) {
    out->poly[i] = a->poly[i] + b->poly[i];
  }
}
