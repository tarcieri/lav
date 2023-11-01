#ifndef _H_LANES_MP
#define _H_LANES_MP

void lanes_mp_prove(void *mp_out, const void *mp_in);
int lanes_mp_ver(const void *mp);

#include "lanes_rqhat.h"
#include "aes256ctr.h"

typedef struct
{
	const int64_t *m;
	const size_t m_alpha1, m_alpha2;
	const LANES_Rqhat (*b)[LANES_SECRET_DIM];
	const LANES_Rqhat *r_ntt;
	aes256ctr_ctx *ctx;
	const LANES_Rqhat *y_ntt;
	const LANES_Rqhat *b_y;
} LANES_MP_PROVE_IN;

typedef struct
{
	LANES_Rqhat *tN;
	LANES_Rqhat *alpha;
	LANES_Rqhat *v;
} LANES_MP_PROOF;

typedef struct
{
	const LANES_Rqhat *t;
	const LANES_Rqhat *tN;
	const LANES_Rqhat *alpha;
	const LANES_Rqhat *v;
	const size_t m_alpha1, m_alpha2;
	const LANES_Rqhat *c_ntt;
	const LANES_Rqhat *z_ntt;
	const LANES_Rqhat (*b)[LANES_SECRET_DIM];
	const LANES_Rqhat *b_z;
} LANES_MP_VER;

#endif

