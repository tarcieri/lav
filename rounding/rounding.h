#ifndef _H_ROUNDING
#define _H_ROUNDING

#include "lanes_plus.h"
#include "aes256ctr.h"

#define R_GAMMA 4

typedef LANES_PLUS_PP R_PP;
void r_gen(R_PP *pp, aes256ctr_ctx *ctx);

typedef struct
{
	const LANES_PLUS_Rq_CRT *B_crt;
	const LANES_PLUS_Rq *v;
	const size_t dim;
} R_ULP;
typedef struct
{
	LANES_PLUS_COM_PUB t;
	LANES_PLUS_PROOF pi;
} R_PROOF;
void r_prove(R_PROOF *out, const R_PP *pp, const R_ULP *ulp, const LANES_PLUS_Rq *s, aes256ctr_ctx *ctx, LANES_PLUS_RHO *rho, const void (*rho_callback)(LANES_PLUS_RHO *, const void *));
int r_ver(const R_PP *pp, const R_ULP *ulp, const R_PROOF *in, LANES_PLUS_RHO *rho, const void (*rho_callback)(LANES_PLUS_RHO *, const void *));

#endif

