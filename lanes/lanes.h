#ifndef _H_LANES
#define _H_LANES

#include "lanes_rqhat.h"
#include "aes256ctr.h"

typedef struct {
	LANES_Rqhat (*B0)[LANES_SECRET_DIM];
	LANES_Rqhat (*b)[LANES_SECRET_DIM];
} LANES_PP;
void lanes_gen(LANES_PP *out, aes256ctr_ctx *ctx);

typedef struct {
	LANES_Rqhat *t0;
	LANES_Rqhat *t;
} LANES_COM;
void lanes_com(LANES_COM *out, LANES_Rqhat *r, const LANES_PP *pp, const int64_t *m, aes256ctr_ctx *ctx);

typedef struct {
	const int64_t (*A)[LANES_AN];
	const size_t Am;
	const int64_t *u;
} LANES_ULP;
typedef struct {
	LANES_Rqhat *tN;
	LANES_Rqhat *w;
	LANES_Rqhat *alpha;
	int64_t *gamma;
	LANES_Rqhat *h;
	LANES_Rqhat *v;
	LANES_Rqhat *v_prime;
	LANES_Rqhat *c;
	LANES_Rqhat *z;
} LANES_PROOF;
void lanes_prove(LANES_PROOF *out, const LANES_PP *pp, const void (*lanes_mp_prove)(void *, const void *), const LANES_ULP *ulp, const LANES_Rqhat *r, const int64_t *m, const size_t m_alpha1, const size_t m_alpha2, aes256ctr_ctx *ctx);

int lanes_ver(const LANES_PP *pp, const int (*lanes_mp_ver)(const void *), const LANES_ULP *ulp, const LANES_COM *com, const LANES_PROOF *pi, const size_t m_alpha1, const size_t m_alpha2);

#endif
