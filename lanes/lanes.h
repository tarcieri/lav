#ifndef _H_LANES
#define _H_LANES

#include "lanes_rq.h"
#include "aes256ctr.h"

typedef struct {
	LANES_Rq (*B0)[LANES_SECRET_DIM];
	LANES_Rq (*b)[LANES_SECRET_DIM];
} LANES_PP;
void lanes_gen(LANES_PP *out, aes256ctr_ctx *ctx);

typedef struct {
	LANES_Rq *t0;
	LANES_Rq *t;
} LANES_COM;
void lanes_com(LANES_COM *out, LANES_Rq *r, const LANES_PP *pp, const int64_t *m, aes256ctr_ctx *ctx);

typedef struct {
	const int64_t (*A)[LANES_AN];
	const size_t Am;
	const int64_t *u;
} LANES_ULP;
typedef struct {
	LANES_Rq *tN;
	LANES_Rq *w;
	LANES_Rq *alpha;
	int64_t *gamma;
	LANES_Rq *h;
	LANES_Rq *v;
	LANES_Rq *v_prime;
	LANES_Rq *c;
	LANES_Rq *z;
} LANES_PROVE;
void lanes_prove(LANES_PROVE *out, const LANES_PP *pp, const void (*lanes_mp_prove)(void *, const void *), const LANES_ULP *ulp, const LANES_Rq *r, const int64_t *m, const size_t m_alpha1, const size_t m_alpha2, aes256ctr_ctx *ctx);

int lanes_ver(const LANES_PP *pp, const int (*lanes_mp_ver)(const void *), const LANES_ULP *ulp, const LANES_COM *com, const LANES_PROVE *pi, const size_t m_alpha1, const size_t m_alpha2);

#endif
