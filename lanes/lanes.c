#include "lanes.h"
#include "gaussian_avx.h"
#include "lanes_mod.h"
#include "lanes_mp.h"
#include "lanes_sampler.h"
#include <stdlib.h>
#include <string.h>

/* LANES.Gen
 *
 * Input:
 * ctx: PRG
 *
 * Output:
 * out: LANES_PP */
void lanes_gen(LANES_PP *out, aes256ctr_ctx *ctx) {
  size_t i, j, k;

  /* B_0, b_i are set similarly to the Appendix C of [ENS20] */
  for (i = 0; i < LANES_LHAT; i++) {
    for (j = 0; j < LANES_LHAT; j++) {
      for (k = 0; k < LANES_DHAT; k++) {
        out->B0[i][j].poly[k] = 0;
      }
    }
    for (j = 0; j < LANES_DHAT; j += LANES_DELTA) {
      out->B0[i][i].poly[j] = lanes_plantard_factor;
    }
    lanes_sampler_rqhat_1d(out->B0[i] + LANES_LHAT,
                           LANES_SECRET_DIM - LANES_LHAT, ctx);
  }

  for (i = 0; i < LANES_N + 3; i++) {
    for (j = 0; j < LANES_SECRET_DIM - LANES_NHAT; j++) {
      for (k = 0; k < LANES_DHAT; k++) {
        out->b[i][j].poly[k] = 0;
      }
    }
    for (j = 0; j < LANES_DHAT; j += LANES_DELTA) {
      out->b[i][LANES_LHAT + i].poly[j] = lanes_plantard_factor;
    }
    lanes_sampler_rqhat_1d(out->b[i] + LANES_SECRET_DIM - LANES_NHAT,
                           LANES_NHAT, ctx);
  }
}

/* LANES.Com
 *
 * Input:
 * pp: LANES_PP
 * m: the message
 * ctx: PRG
 *
 * Output:
 * pub: LANES_COM_PUB
 * sec: LANES_COM_SEC */
void lanes_com(LANES_COM_PUB *pub, LANES_COM_SEC *sec, const LANES_PP *pp,
               const int64_t *m, aes256ctr_ctx *ctx) {
  size_t i, j;
  LANES_Rqhat r_ntt[LANES_SECRET_DIM];

  /* Sample r */
  for (i = 0; i < LANES_SECRET_DIM; i++) {
    gaussian_sampler_s1(sec->r[i].poly, LANES_DHAT, ctx);
    for (j = 0; j < LANES_DHAT; j++) {
      r_ntt[i].poly[j] = con_add(sec->r[i].poly[j], lanes_qhat);
    }
    lanes_rqhat_ntt(r_ntt + i);
  }
  /* t_0 = B_0 * r */
  for (i = 0; i < LANES_LHAT; i++) {
    lanes_rqhat_inner_product_B0(pub->t0 + i, pp->B0[i], r_ntt, i);
  }
  /* t_j = <b_j, r> + s_j */
  for (i = 0; i < LANES_N; i++) {
    lanes_rqhat_inner_product_nomodqhat_b(pub->t + i, pp->b[i], r_ntt, i);
    for (j = 0; j < LANES_L; j++) {
      pub->t[i].poly[j * LANES_DELTA] += lanes_modqhat_plantard_convert(
          con_add(m[i * LANES_L + j], lanes_qhat));
    }
    lanes_rqhat_modqhat(pub->t + i);
  }
}

/* LANES.Prove
 *
 * Input:
 * pp: LANES_PP
 * lanes_mp_prove: the linear proof algorithm
 * ulp: LANES_ULP
 * com_sec: LANES_COM_SEC
 * m: the message
 * m_alpha1, m_alpha2: the (m_alpha1)-th,...,(m_alpha2-1)-th NTT slots in the
 * message are ternary ctx: PRG
 *
 * Output:
 * out: LANES_PROOF */
void lanes_prove(LANES_PROOF *out, const LANES_PP *pp,
                 const void (*lanes_mp_prove)(void *, const void *),
                 const LANES_ULP *ulp, const LANES_COM_SEC *com_sec,
                 const int64_t *m, const size_t m_alpha1, const size_t m_alpha2,
                 aes256ctr_ctx *ctx) {
  LANES_Rqhat g;
  LANES_Rqhat r_ntt[LANES_SECRET_DIM];
  LANES_Rqhat_16 y[LANES_SECRET_DIM];
  LANES_Rqhat y_ntt[LANES_SECRET_DIM];
  LANES_Rqhat b_y[LANES_N];
  int64_t l_phi[LANES_AN];
  int64_t u_gamma;

  size_t i, j, k;

  /* Set g */
  g.poly[0] = 0;
  lanes_sampler_rqhat(g.poly + 1, LANES_DHAT - 1, ctx);
  lanes_rqhat_ntt(&g);

  for (i = 0; i < LANES_SECRET_DIM; i++) {
    for (j = 0; j < LANES_DHAT; j++) {
      r_ntt[i].poly[j] = con_add(com_sec->r[i].poly[j], lanes_qhat);
    }
    lanes_rqhat_ntt(r_ntt + i);
  }

  /* t_{N + 1} = <b_{N + 1}, r> + g */
  lanes_rqhat_inner_product_nomodqhat_b(out->tN, pp->b[LANES_N], r_ntt,
                                        LANES_N);
  lanes_rqhat_add(out->tN, out->tN, &g);

  /* Sample y_0 */
  for (i = 0; i < LANES_SECRET_DIM; i++) {
    gaussian_sampler_s2(y[i].poly, LANES_DHAT, ctx);
    for (j = 0; j < LANES_DHAT; j++) {
      y_ntt[i].poly[j] = con_add(y[i].poly[j], lanes_qhat);
    }
    lanes_rqhat_ntt(y_ntt + i);
  }

  /* w_0 = B_0 * y_0 */
  for (i = 0; i < LANES_LHAT; i++) {
    lanes_rqhat_inner_product_B0(out->w + i, pp->B0[i], y_ntt, i);
  }

  /* <b_j, y_0> */
  for (i = 0; i < LANES_N; i++) {
    lanes_rqhat_inner_product_b(b_y + i, pp->b[i], y_ntt, i);
  }

  /* Compute the MP proof */
  LANES_MP_PROVE_IN mp_prove_in = {
      .m = m,
      .m_alpha1 = m_alpha1,
      .m_alpha2 = m_alpha2,
      .b = pp->b,
      .r_ntt = r_ntt,
      .ctx = ctx,
      .y_ntt = y_ntt,
      .b_y = b_y,
  };
  LANES_MP_PROOF mp_prove = {
      .tN = out->tN + 1,
      .alpha = out->alpha,
      .v = &(out->v),
  };
  lanes_mp_prove(&mp_prove, &mp_prove_in);

  /* Sample \gamma_0 */
  out->gamma = malloc(ulp->Am * sizeof(int64_t));
  lanes_sampler_rqhat(out->gamma, ulp->Am, ctx);

  /* A^T * \gamma_0 = NTT(\phi_1)||...||NTT(\phi_N) */
  for (i = 0; i < LANES_AN; i++) {
    l_phi[i] = lanes_modqhat_plantard(con_add(ulp->A[0][i], lanes_qhat),
                                      out->gamma[0]);
    for (j = 1; j < ulp->Am; j++) {
      l_phi[i] = lanes_modqhat(
          l_phi[i] + lanes_modqhat_plantard(con_add(ulp->A[j][i], lanes_qhat),
                                            out->gamma[j]));
    }
    l_phi[i] = lanes_modqhat_plantard_convert(LANES_L * l_phi[i]);
  }
  /* h = g + \sum_{i=1}^N d * \phi_j * s_j - <u, \gamma_0> */
  for (i = 0; i < LANES_DHAT; i++) {
    out->h.poly[i] = g.poly[i];
  }
  u_gamma =
      lanes_modqhat_plantard(con_add(ulp->u[0], lanes_qhat), out->gamma[0]);
  for (i = 1; i < ulp->Am; i++) {
    u_gamma = lanes_modqhat(
        u_gamma +
        lanes_modqhat_plantard(con_add(ulp->u[i], lanes_qhat), out->gamma[i]));
  }
  u_gamma = lanes_modqhat_plantard_convert(u_gamma);
  for (i = 0; i < LANES_L; i++) {
    int64_t x = lanes_modqhat_plantard(
        l_phi[i], lanes_modqhat_plantard_convert(con_add(m[i], lanes_qhat)));
    for (j = 1; j < LANES_N; j++) {
      x += lanes_modqhat_plantard(l_phi[j * LANES_L + i],
                                  lanes_modqhat_plantard_convert(
                                      con_add(m[j * LANES_L + i], lanes_qhat)));
    }
    out->h.poly[i * LANES_DELTA] =
        lanes_modqhat(out->h.poly[i * LANES_DELTA] + x + lanes_qhat - u_gamma);
  }
  /* v'_0 = \sum_{j=1}^N <d * \phi_j * b_j, y_0> */
  lanes_rqhat_inner_product_nomodqhat_b(&(out->v_prime), pp->b[LANES_N], y_ntt,
                                        LANES_N);
  for (i = 0; i < LANES_N; i++) {
    for (j = 0; j < LANES_L; j++) {
      for (k = 0; k < LANES_DELTA; k++) {
        out->v_prime.poly[j * LANES_DELTA + k] += lanes_modqhat_plantard(
            l_phi[i * LANES_L + j], b_y[i].poly[j * LANES_DELTA + k]);
      }
    }
  }
  lanes_rqhat_modqhat(&(out->v_prime));
  /* Sample c */
  lanes_sampler_c(&(out->c), ctx);
  /* z_0 = y_0 + c * r */
  for (i = 0; i < LANES_SECRET_DIM; i++) {
    lanes_r_pspm(out->z + i, &(out->c), com_sec->r + i);
    lanes_r_add(out->z + i, y + i, out->z + i);
  }
}

static const uint64_t z_norm2_bound = 403616040;

/* LANES.Ver
 *
 * Input:
 * pp: LANES_PP
 * lanes_mp_ver: the verification algorithm of the linear proof
 * ulp: LANES_ULP
 * com_pub: LANES_COM_PUB
 * pi: LANES_PROOF
 * m_alpha1, m_alpha2: the (m_alpha1)-th,...,(m_alpha2-1)-th NTT slots in the
 * message are ternary
 *
 * Return: 0/1 */
int lanes_ver(const LANES_PP *pp, const int (*lanes_mp_ver)(const void *),
              const LANES_ULP *ulp, const LANES_COM_PUB *com_pub,
              const LANES_PROOF *pi, const size_t m_alpha1,
              const size_t m_alpha2) {
  LANES_Rqhat c_ntt;
  LANES_Rqhat B0z;
  LANES_Rqhat buf;
  LANES_Rqhat h_intt;
  int64_t l_phi[LANES_AN];
  int64_t u_gamma;
  LANES_Rqhat tau;
  LANES_Rqhat v_prime_lhs, v_prime_rhs;
  LANES_Rqhat z_ntt[LANES_SECRET_DIM];

  size_t i, j, k;
  LANES_Rqhat b_z[LANES_N];
  /* ||z_0|| <? \beta */
  int64_t z_norm2 = 0;
  for (i = 0; i < LANES_SECRET_DIM; i++) {
    for (j = 0; j < LANES_DHAT; j++) {
      z_norm2 += pi->z[i].poly[j] * pi->z[i].poly[j];
    }
  }
  if (z_norm2 >= z_norm2_bound) {
    return 0;
  }

  for (i = 0; i < LANES_SECRET_DIM; i++) {
    for (j = 0; j < LANES_DHAT; j++) {
      z_ntt[i].poly[j] = con_add(pi->z[i].poly[j], lanes_qhat);
    }
    lanes_rqhat_ntt(z_ntt + i);
  }

  for (i = 0; i < LANES_DHAT; i++) {
    c_ntt.poly[i] = con_add(pi->c.poly[i], lanes_qhat);
  }
  lanes_rqhat_ntt(&c_ntt);
  /* B_0 * z_0 =? w_0 + t_0 */
  for (i = 0; i < LANES_LHAT; i++) {
    lanes_rqhat_inner_product_B0(&B0z, pp->B0[i], z_ntt, i);
    lanes_rqhat_mul(&buf, &c_ntt, com_pub->t0 + i);
    lanes_rqhat_add(&buf, pi->w + i, &buf);
    if (!check_rqhat_equal(&B0z, &buf)) {
      return 0;
    }
  }
  /* <b_j, z_0> */
  for (i = 0; i < LANES_N; i++) {
    lanes_rqhat_inner_product_b(b_z + i, pp->b[i], z_ntt, i);
  }
  /* Verify the MP proof */
  LANES_MP_VER mp_ver = {
      .t = com_pub->t,
      .tN = pi->tN + 1,
      .alpha = pi->alpha,
      .v = &(pi->v),
      .m_alpha1 = m_alpha1,
      .m_alpha2 = m_alpha2,
      .c_ntt = &c_ntt,
      .z_ntt = z_ntt,
      .b = pp->b,
      .b_z = b_z,
  };
  if (!lanes_mp_ver(&mp_ver)) {
    return 0;
  }
  /* h_0 =? 0 */
  for (i = 0; i < LANES_DHAT; i++) {
    h_intt.poly[i] = pi->h.poly[i];
  }
  lanes_rqhat_intt(&h_intt);
  if (h_intt.poly[0]) {
    return 0;
  }
  /* A^T * \gamma_0 = NTT(\phi_1)||...||NTT(\phi_N) */
  for (i = 0; i < LANES_AN; i++) {
    l_phi[i] =
        lanes_modqhat_plantard(con_add(ulp->A[0][i], lanes_qhat), pi->gamma[0]);
    for (j = 1; j < ulp->Am; j++) {
      l_phi[i] = lanes_modqhat(
          l_phi[i] + lanes_modqhat_plantard(con_add(ulp->A[j][i], lanes_qhat),
                                            pi->gamma[j]));
    }
    l_phi[i] = lanes_modqhat_plantard_convert(LANES_L * l_phi[i]);
  }
  /* \tau = \sum_{j=1}^N d * \phi_j * t_j - <u, \gamma_0> */
  u_gamma =
      lanes_modqhat_plantard(con_add(ulp->u[0], lanes_qhat), pi->gamma[0]);
  for (i = 1; i < ulp->Am; i++) {
    u_gamma = lanes_modqhat(
        u_gamma +
        lanes_modqhat_plantard(con_add(ulp->u[i], lanes_qhat), pi->gamma[i]));
  }
  u_gamma = lanes_modqhat_plantard_convert(u_gamma);
  for (i = 0; i < LANES_DHAT; i++) {
    tau.poly[i] = 0;
  }
  for (i = 0; i < LANES_L; i++) {
    tau.poly[i * LANES_DELTA] = lanes_qhat - u_gamma;
  }
  for (i = 0; i < LANES_N; i++) {
    for (j = 0; j < LANES_L; j++) {
      for (k = 0; k < LANES_DELTA; k++) {
        tau.poly[j * LANES_DELTA + k] += lanes_modqhat_plantard(
            l_phi[i * LANES_L + j], com_pub->t[i].poly[j * LANES_DELTA + k]);
      }
    }
  }
  /* \sum_{j=1}^N d * \phi_j * <b_j, z_0> + <b_{N + 1}, z_0> =? v'_0 + c * (\tau
   * + t_{N + 1} - h) */
  lanes_rqhat_inner_product_nomodqhat_b(&v_prime_lhs, pp->b[LANES_N], z_ntt,
                                        LANES_N);
  for (i = 0; i < LANES_N; i++) {
    for (j = 0; j < LANES_L; j++) {
      for (k = 0; k < LANES_DELTA; k++) {
        v_prime_lhs.poly[j * LANES_DELTA + k] += lanes_modqhat_plantard(
            l_phi[i * LANES_L + j], b_z[i].poly[j * LANES_DELTA + k]);
      }
    }
  }
  lanes_rqhat_modqhat(&v_prime_lhs);
  for (i = 0; i < LANES_DHAT; i++) {
    v_prime_rhs.poly[i] = lanes_modqhat(tau.poly[i] + pi->tN[0].poly[i] +
                                        lanes_qhat - pi->h.poly[i]);
  }
  lanes_rqhat_mul(&v_prime_rhs, &c_ntt, &v_prime_rhs);
  lanes_rqhat_add(&v_prime_rhs, &(pi->v_prime), &v_prime_rhs);
  if (!check_rqhat_equal(&v_prime_lhs, &v_prime_rhs)) {
    return 0;
  }

  return 1;
}
