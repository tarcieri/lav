#ifndef _H_LANES
#define _H_LANES

#include "lanes_rqhat.h"
#include "aes256ctr.h"

typedef struct {
	LANES_Rqhat B0[LANES_LHAT][LANES_SECRET_DIM];
	LANES_Rqhat b[LANES_N + 3][LANES_SECRET_DIM];
} LANES_PP;
void lanes_gen(LANES_PP *out, aes256ctr_ctx *ctx);

typedef struct {
	LANES_Rqhat t0[LANES_LHAT];
	LANES_Rqhat t[LANES_N];
} LANES_COM_PUB;
typedef struct {
	LANES_Rqhat_16 r[LANES_SECRET_DIM];
} LANES_COM_SEC;
void lanes_com(LANES_COM_PUB *pub, LANES_COM_SEC *sec, const LANES_PP *pp, const int64_t *m, aes256ctr_ctx *ctx);

typedef struct {
	const int64_t (*A)[LANES_AN];
	const size_t Am;
	const int64_t *u;
} LANES_ULP;
typedef struct {
	LANES_Rqhat tN[3];
	LANES_Rqhat w[LANES_LHAT];
	LANES_Rqhat alpha[LANES_N];
	int64_t *gamma;
	LANES_Rqhat h;
	LANES_Rqhat v;
	LANES_Rqhat v_prime;
	LANES_Rqhat_16 c;
	LANES_Rqhat_16 z[LANES_SECRET_DIM];
} LANES_PROOF;
void lanes_prove(LANES_PROOF *out, const LANES_PP *pp, const void (*lanes_mp_prove)(void *, const void *), const LANES_ULP *ulp, const LANES_COM_SEC *com_sec, const int64_t *m, const size_t m_alpha1, const size_t m_alpha2, aes256ctr_ctx *ctx);

int lanes_ver(const LANES_PP *pp, const int (*lanes_mp_ver)(const void *), const LANES_ULP *ulp, const LANES_COM_PUB *com_pub, const LANES_PROOF *pi, const size_t m_alpha1, const size_t m_alpha2);

#endif
