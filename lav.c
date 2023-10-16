#include "lav.h"
#include "lav_sampler.h"
#include "lanes_plus.h"

void lav_paramgen(LAV_PP *pp, aes256ctr_ctx *ctx)
{
	size_t i;

	r_gen(&(pp->pp_prime), ctx);

	for (i = 0; i < LAV_N; i++)
	{
		lav_sampler_rq_1d_crt(pp->A_crt[i], LAV_L, ctx);
	}
}

void lav_keygen(LAV_PK *pk, LAV_SK *sk, const LAV_PP *pp, aes256ctr_ctx *ctx)
{
	LANES_PLUS_Rq_CRT s_crt[LAV_L], As_crt;
	size_t i, j;

	lav_sampler_ternary_1d(sk->s, LAV_L, ctx);

	for (i = 0; i < LAV_L; i++)
	{
		lanes_plus_rq_to_crt(s_crt + i, sk->s + i);
	}
	for (i = 0; i < LAV_N; i++)
	{
		lanes_plus_rq_crt_inner_product(&As_crt, pp->A_crt, s_crt, LAV_L);
		lanes_plus_crt_to_rounding(pk->t + i, &As_crt);
	}
}
