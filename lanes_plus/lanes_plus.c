#include "lanes_plus.h"
#include "gaussian_avx.h"

void lanes_plus_gen(LANES_PLUS_PP *out, aes256ctr_ctx *ctx)
{
	lanes_gen(out, ctx);
}

void lanes_plus_com(LANES_PLUS_COM_PUB *pub, LANES_PLUS_COM_SEC *sec, const LANES_PLUS_PP *pp, aes256ctr_ctx *ctx)
{
	int64_t s[LANES_N * LANES_L];
	size_t i;

	gaussian_sampler_phieta_m(sec->u->poly, LANES_PLUS_D, ctx);

	for (i = 0; i < LANES_PLUS_D; i++)
	{
		s[i] = sec->u->poly[i];
	}
	for (i = 0; i < LANES_PLUS_D; i++)
	{
		s[LANES_PLUS_D + i] = sec->m->poly[i];
	}
	for (i = 0; i < LANES_PLUS_M * LANES_PLUS_L; i++)
	{
		s[2 * LANES_PLUS_D + i] = sec->v[i];
	}

	lanes_com(pub, sec->lanes_r, pp, s, ctx);
}
