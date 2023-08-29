#ifndef _H_LANES
#define _H_LANES

#include "lanes_rq.h"
#include "aes256ctr.h"

void lanes_gen(LANES_Rq B0[][LANES_SECRET_DIM], LANES_Rq b[][LANES_SECRET_DIM], aes256ctr_ctx *ctx);
void lanes_com(LANES_Rq *t0, LANES_Rq *t, LANES_Rq *r, const int64_t *m, const LANES_Rq B0[][LANES_SECRET_DIM], const LANES_Rq b[][LANES_SECRET_DIM], aes256ctr_ctx *ctx);
void lanes_prove(LANES_Rq *tN, LANES_Rq *w, LANES_Rq *alpha, int64_t *gamma, LANES_Rq *h, LANES_Rq *v, LANES_Rq *v_prime, LANES_Rq *c, LANES_Rq *z, const int64_t *m, const size_t m_alpha1, const size_t m_alpha2, const int64_t A[][LANES_AN], const size_t Am, const int64_t *u, const LANES_Rq B0[][LANES_SECRET_DIM], const LANES_Rq b[][LANES_SECRET_DIM], const LANES_Rq *t0, const LANES_Rq *t, const LANES_Rq *r, void (*lanes_mp_prove)(void *, const void *), aes256ctr_ctx *ctx);
int lanes_ver(const LANES_Rq *t0, const LANES_Rq *t, const LANES_Rq *tN, const LANES_Rq *w, const LANES_Rq *alpha, const int64_t *gamma, const LANES_Rq *h, const LANES_Rq *v, const size_t m_alpha1, const size_t m_alpha2, const LANES_Rq *v_prime, const LANES_Rq *c, const LANES_Rq *z, const int64_t A[][LANES_AN], const size_t Am, const int64_t *u, const LANES_Rq B0[][LANES_SECRET_DIM], const LANES_Rq b[][LANES_SECRET_DIM], int (*lanes_mp_ver)(const void *));

#endif
