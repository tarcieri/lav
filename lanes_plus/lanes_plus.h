#ifndef _H_LANES_PLUS
#define _H_LANES_PLUS

#include "aes256ctr.h"
#include "basic.h"
#include "lanes.h"
#include "lanes_plus_rq.h"

typedef LANES_PP LANES_PLUS_PP;
void lanes_plus_gen(LANES_PLUS_PP *pp, aes256ctr_ctx *ctx);

#define LANES_PLUS_L LANES_PLUS_D
#define LANES_PLUS_M 4

typedef LANES_COM_PUB LANES_PLUS_COM_PUB;
typedef struct {
  LANES_COM_SEC lanes_com_sec;
  const LANES_PLUS_Rq *m;
  const LANES_PLUS_Rq *r;
  const int64_t *v;
  LANES_PLUS_Rq u;
} LANES_PLUS_COM_SEC;
void lanes_plus_com(LANES_PLUS_COM_PUB *pub, LANES_PLUS_COM_SEC *sec,
                    const LANES_PLUS_PP *pp, aes256ctr_ctx *ctx);

typedef struct {
  const LANES_PLUS_Rq_CRT *A_crt;
  const LANES_PLUS_Rq_CRT *B_crt;
  const LANES_PLUS_Rq_CRT *t_crt;
  const int64_t (*G1)[LANES_PLUS_D];
  const int64_t (*G2)[LANES_PLUS_M * LANES_PLUS_L];
  const size_t dim_r;
} LANES_PLUS_ULP;

typedef struct {
  LANES_PROOF lanes_proof;
  LANES_PLUS_Rq c;
  LANES_PLUS_Rq *z;
  LANES_PLUS_Rq f;
} LANES_PLUS_PROOF;

typedef struct {
  unsigned char *rho;
  size_t rho_len;
  const void *extra;
  const void (*callback)(void *, const void *);
} LANES_PLUS_RHO;

void lanes_plus_prove(LANES_PLUS_PROOF *out, const LANES_PLUS_PP *pp,
                      const void (*mp_prove)(void *, const void *),
                      const LANES_PLUS_ULP *ulp,
                      const LANES_PLUS_COM_PUB *com_pub,
                      const LANES_PLUS_COM_SEC *com_sec, aes256ctr_ctx *ctx,
                      LANES_PLUS_RHO *rho);
int lanes_plus_ver(const LANES_PLUS_PP *pp, const int (*mp_ver)(const void *),
                   const LANES_PLUS_ULP *ulp, const LANES_PLUS_COM_PUB *com_pub,
                   const LANES_PLUS_PROOF *in, LANES_PLUS_RHO *rho);

static inline uint64_t norm_check(const LANES_PLUS_Rq *z, const size_t len,
                                  const uint64_t bound) {
  size_t i, j;
  uint64_t ret = 0;

  for (i = 0; i < len; i++) {
    for (j = 0; j < LANES_PLUS_D; j++) {
      /* check inf norm */
      ret |= ct_lt(bound, z[i].poly[j]) | ct_lt(z[i].poly[j], -bound);
    }
  }

  return ret;
}

#endif
