#include "lanes_plus.h"
#include "fips202.h"
#include "gaussian_avx.h"
#include "lanes.h"
#include "lanes_mod.h"
#include <stdlib.h>
#include <string.h>

void lanes_plus_gen(LANES_PLUS_PP *pp, aes256ctr_ctx *ctx) {
  lanes_gen(pp, ctx);
}

static inline void build_lanes_m(int64_t *s, const LANES_PLUS_Rq *u,
                                 const LANES_PLUS_Rq *m, const int64_t *v) {
  size_t i;
  for (i = 0; i < LANES_PLUS_D; i++) {
    s[i] = u->poly[i];
  }
  for (i = 0; i < LANES_PLUS_D; i++) {
    s[LANES_PLUS_D + i] = m->poly[i];
  }
  for (i = 0; i < LANES_PLUS_M * LANES_PLUS_L; i++) {
    s[2 * LANES_PLUS_D + i] = v[i];
  }
}

void lanes_plus_com(LANES_PLUS_COM_PUB *pub, LANES_PLUS_COM_SEC *sec,
                    const LANES_PLUS_PP *pp, aes256ctr_ctx *ctx) {
  int64_t s[LANES_N * LANES_L];
  size_t i;

  gaussian_sampler_phieta_m(sec->u.poly, LANES_PLUS_D, ctx);

  build_lanes_m(s, &(sec->u), sec->m, sec->v);

  lanes_com(pub, &(sec->lanes_com_sec), pp, s, ctx);
}

static inline uint64_t
rej(const LANES_PLUS_Rq *z, const LANES_PLUS_Rq *c, const size_t len,
    const uint64_t sigma_6, aes256ctr_ctx *ctx,
    uint64_t (*rej_bernoulli)(const int64_t x, aes256ctr_ctx *ctx)) {
  uint64_t ret = 0, x = 0;

  uint64_t i, j;

  for (i = 0; i < len; i++) {
    for (j = 0; j < LANES_PLUS_D; j++) {
      /* -2 * <z, c> + ||c||^2 */
      x += c[i].poly[j] * c[i].poly[j] - 2 * z[i].poly[j] * c[i].poly[j];
    }
  }

  ret = norm_check(z, len, sigma_6) | rej_bernoulli(x, ctx);

  return ret >> 63;
}

static inline void hash(LANES_PLUS_Rq *c, const LANES_PLUS_PP *pp,
                        const LANES_PLUS_ULP *ulp,
                        const LANES_PLUS_COM_PUB *com_pub,
                        const LANES_PLUS_Rq_CRT *w_crt, const size_t dim_r,
                        LANES_PLUS_RHO *rho, const void *rho_in) {
  unsigned char *buf;
  unsigned char *buf_head;
  unsigned char hash_out[LANES_PLUS_D];

  size_t i, j, k;

  size_t buf_size = LANES_LHAT * LANES_SECRET_DIM * LANES_DHAT * 4 +
                    (LANES_N + 3) * LANES_SECRET_DIM * LANES_DHAT * 4 +
                    dim_r * LANES_PLUS_D * 5 + LANES_PLUS_D * 5 +
                    LANES_PLUS_D * 5 + LANES_PLUS_D * LANES_PLUS_D * 5 +
                    LANES_PLUS_D * (LANES_PLUS_M * LANES_PLUS_L) * 5 +
                    LANES_LHAT * LANES_DHAT * 4 + LANES_N * LANES_DHAT * 4 +
                    LANES_PLUS_D * 5;
  if (rho) {
    buf_size += rho->rho_len;
  }
  buf = malloc(buf_size);
  buf_head = buf;

  for (i = 0; i < LANES_LHAT; i++) {
    for (j = 0; j < LANES_SECRET_DIM; j++) {
      for (k = 0; k < LANES_DHAT; k++) {
        store_32(buf_head, pp->B0[i][j].poly[k]);
        buf_head += 4;
      }
    }
  }
  for (i = 0; i < LANES_N + 3; i++) {
    for (j = 0; j < LANES_SECRET_DIM; j++) {
      for (k = 0; k < LANES_DHAT; k++) {
        store_32(buf_head, pp->b[i][j].poly[k]);
        buf_head += 4;
      }
    }
  }

  for (i = 0; i < dim_r; i++) {
    for (j = 0; j < LANES_PLUS_D; j++) {
      *(buf_head++) = ulp->A_crt[i].poly_q0[j];
      store_32(buf_head, ulp->A_crt[i].poly_p[j]);
      buf_head += 4;
    }
  }
  for (i = 0; i < LANES_PLUS_D; i++) {
    *(buf_head++) = ulp->B_crt->poly_q0[i];
    store_32(buf_head, ulp->B_crt->poly_p[i]);
    buf_head += 4;
  }
  for (i = 0; i < LANES_PLUS_D; i++) {
    *(buf_head++) = ulp->t_crt->poly_q0[i];
    store_32(buf_head, ulp->t_crt->poly_p[i]);
    buf_head += 4;
  }
  for (i = 0; i < LANES_PLUS_D; i++) {
    for (j = 0; j < LANES_PLUS_D; j++) {
      store_40(buf_head, ulp->G1[i][j]);
      buf_head += 5;
    }
  }
  for (i = 0; i < LANES_PLUS_D; i++) {
    for (j = 0; j < LANES_PLUS_M * LANES_PLUS_L; j++) {
      store_40(buf_head, ulp->G2[i][j]);
      buf_head += 5;
    }
  }

  for (i = 0; i < LANES_LHAT; i++) {
    for (j = 0; j < LANES_DHAT; j++) {
      store_32(buf_head, com_pub->t0[i].poly[j]);
      buf_head += 4;
    }
  }
  for (i = 0; i < LANES_N; i++) {
    for (j = 0; j < LANES_DHAT; j++) {
      store_32(buf_head, com_pub->t[i].poly[j]);
      buf_head += 4;
    }
  }

  for (i = 0; i < LANES_PLUS_D; i++) {
    *(buf_head++) = w_crt->poly_q0[i];
    store_32(buf_head, w_crt->poly_p[i]);
    buf_head += 4;
  }

  if (rho) {
    rho->rho = buf_head;
    rho->callback(rho, rho_in);
  }

  shake256(hash_out, LANES_PLUS_D, buf, buf_size);

  for (i = 0; i < LANES_PLUS_D; i++) {
    int8_t x = hash_out[i] & 15;
    int8_t y = (hash_out[i] >> 4) & 1;
    c->poly[i] = (1 - 2 * y) * (x + 1);
  }

  free(buf);
}

static void
set_ulp_prime_fixed(int64_t L[][LANES_AN], int64_t *u,
                    const int64_t G1[][LANES_PLUS_D],
                    const int64_t G2[][LANES_PLUS_M * LANES_PLUS_L]) {
  size_t i, j;
  for (i = 0; i < LANES_PLUS_D * 2; i++) {
    for (j = 0; j < LANES_AN; j++) {
      L[i][j] = 0;
    }
  }
  for (i = 0; i < LANES_PLUS_D; i++) {
    L[i][i] = 1;
  }
  for (i = 0; i < LANES_PLUS_D; i++) {
    for (j = 0; j < LANES_PLUS_D; j++) {
      L[i + LANES_PLUS_D][j + LANES_PLUS_D] = G1[i][j];
    }
  }
  for (i = 0; i < LANES_PLUS_D; i++) {
    for (j = 0; j < LANES_PLUS_M * LANES_PLUS_L; j++) {
      L[i + LANES_PLUS_D][j + LANES_PLUS_D * 2] = -G2[i][j];
    }
  }
  for (i = 0; i < LANES_PLUS_D; i++) {
    u[i + LANES_PLUS_D] = 0;
  }
}

static inline void set_ulp_prime(int64_t L[][LANES_AN], int64_t *u,
                                 const LANES_PLUS_Rq *c,
                                 const LANES_PLUS_Rq *f) {
  size_t i, j;
  for (i = 0; i < LANES_PLUS_D; i++) {
    for (j = LANES_PLUS_D - i; j < LANES_PLUS_D; j++) {
      L[j - (LANES_PLUS_D - i)][i + LANES_PLUS_D] = -c->poly[j];
    }
    for (j = i; j < LANES_PLUS_D; j++) {
      L[j][i + LANES_PLUS_D] = c->poly[j - i];
    }
  }
  for (i = 0; i < LANES_PLUS_D; i++) {
    u[i] = f->poly[i];
  }
}

static const uint64_t phieta_m_sigma_6 = 6256029;
static const uint64_t phieta_sigma_6 = 1318888;
void lanes_plus_prove(LANES_PLUS_PROOF *out, const LANES_PLUS_PP *pp,
                      const void (*mp_prove)(void *, const void *),
                      const LANES_PLUS_ULP *ulp,
                      const LANES_PLUS_COM_PUB *com_pub,
                      const LANES_PLUS_COM_SEC *com_sec, aes256ctr_ctx *ctx,
                      LANES_PLUS_RHO *rho) {
  LANES_PLUS_Rq *y;
  LANES_PLUS_Rq_CRT *y_crt;
  LANES_PLUS_Rq_CRT u_crt;
  LANES_PLUS_Rq_CRT w_crt, Bu_crt;
  LANES_PLUS_Rq *cr;
  LANES_PLUS_Rq cm;
  int64_t L[LANES_PLUS_D * 2][LANES_AN];
  int64_t lanes_u[LANES_PLUS_D * 2];
  int64_t lanes_s[LANES_N * LANES_L];

  size_t i, j;

  int rej_res = 0;

  out->z = malloc(ulp->dim_r * sizeof(LANES_PLUS_Rq));
  y = malloc(sizeof(LANES_PLUS_Rq) * ulp->dim_r);
  y_crt = malloc(sizeof(LANES_PLUS_Rq_CRT) * ulp->dim_r);
  cr = malloc(sizeof(LANES_PLUS_Rq) * ulp->dim_r);

  lanes_plus_rq_to_crt(&u_crt, &(com_sec->u));
  lanes_plus_rq_crt_mul(&Bu_crt, ulp->B_crt, &u_crt);

  set_ulp_prime_fixed(L, lanes_u, ulp->G1, ulp->G2);

  build_lanes_m(lanes_s, &(com_sec->u), com_sec->m, com_sec->v);

  do {
    for (i = 0; i < ulp->dim_r; i++) {
      gaussian_sampler_phieta(y[i].poly, LANES_PLUS_D, ctx);
      lanes_plus_rq_to_crt(y_crt + i, y + i);
    }

    lanes_plus_rq_crt_inner_product_nomodq(&w_crt, ulp->A_crt, y_crt,
                                           ulp->dim_r);
    lanes_plus_rq_crt_add(&w_crt, &w_crt, &Bu_crt);

    hash(&(out->c), pp, ulp, com_pub, &w_crt, ulp->dim_r, rho, y_crt);

    for (i = 0; i < ulp->dim_r; i++) {
      lanes_plus_r_mul(cr + i, &(out->c), com_sec->r + i);
      lanes_plus_r_add(out->z + i, y + i, cr + i);
    }

    lanes_plus_r_mul(&cm, &(out->c), com_sec->m);
    lanes_plus_r_add(&(out->f), &(com_sec->u), &cm);

    rej_res = rej(out->z, cr, ulp->dim_r, phieta_sigma_6, ctx, rej_phieta);
    if (rej_res) {
      continue;
    }

    rej_res = rej(&(out->f), &cm, 1, phieta_m_sigma_6, ctx, rej_phieta_m);
    if (rej_res) {
      continue;
    }

    set_ulp_prime(L, lanes_u, &(out->c), &(out->f));

    LANES_ULP ulp_prime = {
        .A = L,
        .Am = LANES_PLUS_D * 2,
        .u = lanes_u,
    };
    lanes_prove(&(out->lanes_proof), pp, mp_prove, &ulp_prime,
                &(com_sec->lanes_com_sec), lanes_s, LANES_N - 4, LANES_N, ctx);
  } while (rej_res);

  free(y);
  free(y_crt);
  free(cr);
}

int lanes_plus_ver(const LANES_PLUS_PP *pp, const int (*mp_ver)(const void *),
                   const LANES_PLUS_ULP *ulp, const LANES_PLUS_COM_PUB *com_pub,
                   const LANES_PLUS_PROOF *in, LANES_PLUS_RHO *rho) {
  LANES_PLUS_Rq_CRT *z_crt, f_crt, c_crt;
  LANES_PLUS_Rq_CRT w_prime_crt;
  LANES_PLUS_Rq c_prime, offset, f_prime;

  int64_t L[LANES_PLUS_D * 2][LANES_AN];
  int64_t lanes_u[LANES_PLUS_D * 2];

  size_t i;
  LANES_PLUS_Rq_CRT buf_crt;

  if (norm_check(in->z, ulp->dim_r, phieta_sigma_6) >> 63) {
    return 0;
  }
  if (norm_check(&(in->f), 1, phieta_m_sigma_6) >> 63) {
    return 0;
  }

  z_crt = malloc(sizeof(LANES_PLUS_Rq_CRT) * ulp->dim_r);

  for (i = 0; i < ulp->dim_r; i++) {
    lanes_plus_rq_to_crt(z_crt + i, in->z + i);
  }

  for (i = 0; i < LANES_PLUS_D; i++) {
    offset.poly[i] = (lanes_plus_q0 - 1) / 2;
  }
  lanes_plus_r_mul(&offset, &offset, &(in->c));
  lanes_plus_r_add(&f_prime, &(in->f), &offset);

  lanes_plus_rq_to_crt(&f_crt, &f_prime);
  lanes_plus_rq_to_crt(&c_crt, &(in->c));

  lanes_plus_rq_crt_inner_product_nomodq(&w_prime_crt, ulp->A_crt, z_crt,
                                         ulp->dim_r);

  free(z_crt);

  lanes_plus_rq_crt_mul(&buf_crt, ulp->B_crt, &f_crt);
  lanes_plus_rq_crt_add_nomodq(&w_prime_crt, &w_prime_crt, &buf_crt);
  lanes_plus_rq_crt_mul(&buf_crt, &c_crt, ulp->t_crt);
  lanes_plus_rq_crt_sub(&w_prime_crt, &w_prime_crt, &buf_crt);

  hash(&c_prime, pp, ulp, com_pub, &w_prime_crt, ulp->dim_r, rho, NULL);
  for (i = 0; i < LANES_PLUS_D; i++) {
    if (in->c.poly[i] != c_prime.poly[i]) {
      return 0;
    }
  }

  set_ulp_prime_fixed(L, lanes_u, ulp->G1, ulp->G2);
  set_ulp_prime(L, lanes_u, &(in->c), &(in->f));

  LANES_ULP ulp_prime = {
      .A = L,
      .Am = LANES_PLUS_D * 2,
      .u = lanes_u,
  };
  return lanes_ver(pp, mp_ver, &ulp_prime, com_pub, &(in->lanes_proof),
                   LANES_N - 4, LANES_N);
}
