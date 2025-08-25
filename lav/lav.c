#include "lav.h"
#include "lanes_plus.h"
#include "lav_sampler.h"

void lav_paramgen(LAV_PP *pp, aes256ctr_ctx *ctx) {
  size_t i;

  r_gen(&(pp->pp_prime), ctx);

  for (i = 0; i < LAV_N; i++) {
    lav_sampler_rq_crt_1d(pp->A_crt[i], LAV_L, ctx);
  }
}

void lav_keygen(LAV_PK *pk, LAV_SK *sk, const LAV_PP *pp, aes256ctr_ctx *ctx) {
  LANES_PLUS_Rq_CRT s_crt_ntt[LAV_L], As_crt_ntt;
  size_t i, j;

  lav_sampler_ternary_1d(sk->s, LAV_L, ctx);

  for (i = 0; i < LAV_L; i++) {
    lanes_plus_rq_to_crt(s_crt_ntt + i, sk->s + i);
    rp_ntt(s_crt_ntt[i].poly_p);
  }
  for (i = 0; i < LAV_N; i++) {
    lanes_plus_rq_crt_inner_product_ntt(&As_crt_ntt, pp->A_crt[i], s_crt_ntt,
                                        LAV_L);
    rp_intt(As_crt_ntt.poly_p);
    lanes_plus_crt_to_rounding(pk->t + i, &As_crt_ntt);
  }
}

/* power2round (from Dilithium) */
static inline int64_t power2round(int64_t *a0, const int64_t a,
                                  const size_t D) {
  int64_t a1;

  a1 = (a + (1 << (D - 1)) - 1) >> D;
  *a0 = a - (a1 << D);
  return a1;
}

static void eval_callback(void *out, const void *in) {
  LANES_PLUS_RHO *rho = (LANES_PLUS_RHO *)out;
  LANES_PLUS_Rq_CRT(*A_crt)[LAV_L] = (LANES_PLUS_Rq_CRT(*)[LAV_L])rho->extra;
  LANES_PLUS_Rq_CRT *y_crt = (LANES_PLUS_Rq_CRT *)in;
  LANES_PLUS_Rq_CRT Ay_crt_ntt;
  LANES_PLUS_Rq w;

  size_t i, j;
  int64_t tmp;

  unsigned char *buf = rho->rho;

  LANES_PLUS_Rq_CRT y_crt_ntt[LAV_L];
  for (i = 0; i < LAV_L; i++) {
    for (j = 0; j < LANES_PLUS_D; j++) {
      y_crt_ntt[i].poly_q0[j] = y_crt[i].poly_q0[j];
      y_crt_ntt[i].poly_p[j] = y_crt[i].poly_p[j];
    }
    rp_ntt(y_crt_ntt[i].poly_p);
  }

  for (i = 0; i < LAV_N; i++) {
    lanes_plus_rq_crt_inner_product_ntt(&Ay_crt_ntt, A_crt[i], y_crt_ntt,
                                        LAV_L);
    rp_intt(Ay_crt_ntt.poly_p);
    lanes_plus_crt_to_rq(&w, &Ay_crt_ntt);
    for (j = 0; j < LANES_PLUS_D; j++) {
      store_16(buf, power2round(&tmp, w.poly[j], lav_k));
      buf += 2;
    }
  }
}

static inline void compute_w2(LANES_PLUS_Rq *w2,
                              const LANES_PLUS_Rq_CRT A_crt[][LAV_L],
                              const LANES_PLUS_Rq *z, const LANES_PLUS_Rq *c,
                              const LANES_PLUS_Rq_CRT *q0t_crt_ntt) {
  LANES_PLUS_Rq_CRT z_crt_ntt[LAV_L];
  LANES_PLUS_Rq_CRT c_crt_ntt;
  LANES_PLUS_Rq_CRT c_q0t_crt_ntt;
  LANES_PLUS_Rq_CRT w2_crt_ntt;

  size_t i, j;

  for (i = 0; i < LAV_L; i++) {
    lanes_plus_rq_to_crt(z_crt_ntt + i, z + i);
    rp_ntt(z_crt_ntt[i].poly_p);
  }
  lanes_plus_rq_to_crt(&c_crt_ntt, c);
  rp_ntt(c_crt_ntt.poly_p);
  for (i = 0; i < LAV_N; i++) {
    lanes_plus_rq_crt_inner_product_nomodq_ntt(&w2_crt_ntt, A_crt[i], z_crt_ntt,
                                               LAV_L);
    lanes_plus_rq_crt_mul_ntt(&c_q0t_crt_ntt, &c_crt_ntt, q0t_crt_ntt + i);
    lanes_plus_rq_crt_sub(&w2_crt_ntt, &w2_crt_ntt, &c_q0t_crt_ntt);
    rp_intt(w2_crt_ntt.poly_p);
    lanes_plus_crt_to_rq(w2 + i, &w2_crt_ntt);
  }
}

static const uint64_t w2_hat_bound = 33523200;
void lav_eval(LAV_VRF *out, const LAV_PP *pp, const LAV_PK *pk,
              const LAV_SK *sk, const unsigned char *m, const size_t mlen,
              aes256ctr_ctx *ctx) {
  LANES_PLUS_Rq_CRT b_crt[LAV_L];
  LANES_PLUS_Rq_CRT s_crt[LAV_L];
  LANES_PLUS_Rq_CRT bs_crt;
  LANES_PLUS_Rq_CRT q0t_crt_ntt[LAV_N];
  LANES_PLUS_Rq w2_hat_2k[LAV_N];

  size_t i, j;

  lav_sampler_g_crt(b_crt, m, mlen);

  for (i = 0; i < LAV_L; i++) {
    lanes_plus_rq_to_crt(s_crt + i, sk->s + i);
  }

  lanes_plus_rq_crt_inner_product_nomodq(&bs_crt, b_crt, s_crt, LAV_L);
  lanes_plus_crt_to_rounding(&(out->v), &bs_crt);

  R_ULP ulp = {
      .B_crt = b_crt,
      .v = &(out->v),
      .dim = LAV_L,
  };
  LANES_PLUS_RHO rho = {
      .rho_len = 2 * LAV_N * LANES_PLUS_D,
      .extra = pp->A_crt,
      .callback = eval_callback,
  };

  for (i = 0; i < LAV_N; i++) {
    lanes_plus_rounding_mulq0_to_crt(q0t_crt_ntt + i, pk->t + i);
    rp_ntt(q0t_crt_ntt[i].poly_p);
  }

  do {
    r_prove(&(out->sigma), &(pp->pp_prime), &ulp, sk->s, ctx, &rho);

    compute_w2(w2_hat_2k, pp->A_crt, out->sigma.pi.z, &(out->sigma.pi.c),
               q0t_crt_ntt);

    for (i = 0; i < LAV_N; i++) {
      for (j = 0; j < LANES_PLUS_D; j++) {
        power2round(w2_hat_2k[i].poly + j, w2_hat_2k[i].poly[j], lav_k);
      }
    }
  } while (norm_check(w2_hat_2k, LAV_N, w2_hat_bound) >> 63);
}

static void ver_callback(void *out, const void *in) {
  LANES_PLUS_RHO *rho = (LANES_PLUS_RHO *)out;
  LANES_PLUS_Rq *w2_prime = (LANES_PLUS_Rq *)rho->extra;

  size_t i, j;
  int64_t tmp;

  unsigned char *buf = rho->rho;
  for (i = 0; i < LAV_N; i++) {
    for (j = 0; j < LANES_PLUS_D; j++) {
      store_16(buf, power2round(&tmp, w2_prime[i].poly[j], lav_k));
      buf += 2;
    }
  }
}

int lav_verify(const LAV_PP *pp, const LAV_PK *pk, const unsigned char *m,
               const size_t mlen, const LAV_VRF *in) {
  LANES_PLUS_Rq_CRT b_crt[LAV_L];
  LANES_PLUS_Rq_CRT q0t_crt_ntt[LAV_N];
  LANES_PLUS_Rq w2_prime[LAV_N];

  size_t i;

  lav_sampler_g_crt(b_crt, m, mlen);

  for (i = 0; i < LAV_N; i++) {
    lanes_plus_rounding_mulq0_to_crt(q0t_crt_ntt + i, pk->t + i);
    rp_ntt(q0t_crt_ntt[i].poly_p);
  }
  compute_w2(w2_prime, pp->A_crt, in->sigma.pi.z, &(in->sigma.pi.c),
             q0t_crt_ntt);

  R_ULP ulp = {
      .B_crt = b_crt,
      .v = &(in->v),
      .dim = LAV_L,
  };
  LANES_PLUS_RHO rho = {
      .rho_len = 2 * LAV_N * LANES_PLUS_D,
      .extra = w2_prime,
      .callback = ver_callback,
  };

  return r_ver(&(pp->pp_prime), &ulp, &(in->sigma), &rho);
}
