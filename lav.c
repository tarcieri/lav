#include "lav.h"
#include "lav_sampler.h"
#include "lanes_plus.h"

void lav_paramgen(LAV_PP *pp, aes256ctr_ctx *ctx)
{
	size_t i;

	r_gen(&(pp->pp_prime), ctx);

	for (i = 0; i < LAV_N; i++)
	{
		lav_sampler_rq_1d(pp->A[i], LAV_L, ctx);
	}
}

void lav_keygen(LAV_PK *pk, LAV_SK *sk, const LAV_PP *pp, aes256ctr_ctx *ctx)
{
	LANES_PLUS_Rq_CRT A_crt[LAV_L], s_crt[LAV_L], As_crt;
	LANES_PLUS_Rq As;
	size_t i, j;

	lav_sampler_ternary_1d(sk->s, LAV_L, ctx);

	for (i = 0; i < LAV_L; i++)
	{
		lanes_plus_rq_to_crt(s_crt + i, sk->s + i);
	}
	for (i = 0; i < LAV_N; i++)
	{
		for (j = 0; j < LAV_L; j++)
		{
			lanes_plus_rq_to_crt(A_crt + j, pp->A[i] + j);
		}
		lanes_plus_rq_crt_inner_product(&As_crt, A_crt, s_crt, LAV_L);
		lanes_plus_crt_to_rq(&As, &As_crt);
		for (j = 0; j < LANES_PLUS_D; j++)
		{
			pk->t[i].poly[j] = (As.poly[j] / lanes_plus_q0) * lanes_plus_q0;
		}
	}
}
