#ifndef _H_LANES_MP
#define _H_LANES_MP

void lanes_mp_prove(void *mp_out, const void *mp_in);
int lanes_mp_ver(const void *mp);

#include "lanes_rq.h"
#include "aes256ctr.h"

typedef struct
{
	const int64_t *m;
	const size_t m_alpha1, m_alpha2;
	const LANES_Rq (*b)[LANES_SECRET_DIM];
	const LANES_Rq *r_ntt;
	aes256ctr_ctx *ctx;
	const LANES_Rq *y;
	const LANES_Rq *b_y;
} LANES_MP_PROVE_IN;

typedef struct
{
	LANES_Rq *tN;
	LANES_Rq *alpha;
	LANES_Rq *v;
} LANES_MP_PROVE_OUT;

typedef struct
{
	const LANES_Rq *t;
	const LANES_Rq *tN;
	const LANES_Rq *alpha;
	const LANES_Rq *v;
	const size_t m_alpha1, m_alpha2;
	const LANES_Rq *c_ntt;
	const LANES_Rq *z_ntt;
	const LANES_Rq (*b)[LANES_SECRET_DIM];
	const LANES_Rq *b_z;
} LANES_MP_VER;

#endif

