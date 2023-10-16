#include "lav.h"

void lav_paramgen(LAV_PP *pp, aes256ctr_ctx *ctx)
{
	size_t i;
	
	r_gen(&(pp->pp_prime), ctx);
	
	for (i = 0; i < LAV_N; i++)
	{
		lav_sampler_rq_1d(pp->A[i], LAV_L, ctx);
	}
}
