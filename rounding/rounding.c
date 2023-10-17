#include "rounding.h"
#include "lanes_plus.h"
#include "lanes_plus_rq.h"
#include <stdlib.h>
#include <string.h>
#include "lanes_mp.h"
#include "lanes_plus_mod.h"

void r_gen(R_PP *pp, aes256ctr_ctx *ctx)
{
	lanes_plus_gen(pp, ctx);
}

static const int8_t q0_decomp[][R_GAMMA] =
										{{-1,-1,-1,-1},
										{0,-1,-1,-1},
										{1,-1,-1,-1},
										{-1,0,-1,-1},
										{0,0,-1,-1},
										{1,0,-1,-1},
										{-1,1,-1,-1},
										{0,1,-1,-1},
										{1,1,-1,-1},
										{-1,-1,0,-1},
										{0,-1,0,-1},
										{1,-1,0,-1},
										{-1,0,0,-1},
										{0,0,0,-1},
										{1,0,0,-1},
										{-1,1,0,-1},
										{0,1,0,-1},
										{-1,-1,-1,0},
										{0,-1,-1,0},
										{1,-1,-1,0},
										{-1,0,-1,0},
										{0,0,-1,0},
										{1,0,-1,0},
										{-1,1,-1,0},
										{0,1,-1,0},
										{1,1,-1,0},
										{-1,-1,0,0},
										{0,-1,0,0},
										{1,-1,0,0},
										{-1,0,0,0},
										{0,0,0,0},
										{1,0,0,0},
										{-1,1,0,0},
										{0,1,0,0},
										{1,1,0,0},
										{-1,-1,1,0},
										{0,-1,1,0},
										{1,-1,1,0},
										{-1,0,1,0},
										{0,0,1,0},
										{1,0,1,0},
										{-1,1,1,0},
										{0,1,1,0},
										{1,1,1,0},
										{0,-1,0,1},
										{1,-1,0,1},
										{-1,0,0,1},
										{0,0,0,1},
										{1,0,0,1},
										{-1,1,0,1},
										{0,1,0,1},
										{1,1,0,1},
										{-1,-1,1,1},
										{0,-1,1,1},
										{1,-1,1,1},
										{-1,0,1,1},
										{0,0,1,1},
										{1,0,1,1},
										{-1,1,1,1},
										{0,1,1,1},
										{1,1,1,1}};

static const int8_t g[R_GAMMA] = {1, 3, 9, 17};

static void set_lanes_plus_ulp(LANES_PLUS_Rq_CRT *B_crt, LANES_PLUS_Rq_CRT *t_crt, int64_t G1[][LANES_PLUS_D], int64_t G2[][LANES_PLUS_M * LANES_PLUS_L], const LANES_PLUS_Rq *v)
{
	size_t i, j;

	B_crt->poly_q0[0] = lanes_plus_q0 - 1;
	B_crt->poly_p[0] = lanes_plus_p - 1;
	for (i = 1; i < LANES_PLUS_D; i++)
	{
		B_crt->poly_q0[i] = 0;
		B_crt->poly_p[i] = 0;
	}

	for (i = 0; i < LANES_PLUS_D; i++)
	{
		t_crt->poly_q0[i] = 0;
		t_crt->poly_p[i] = lanes_plus_modp_then_convert(lanes_plus_q0 * v->poly[i]);
	}

	for (i = 0; i < LANES_PLUS_D; i++)
	{
		for (j = 0; j < LANES_PLUS_D; j++)
		{
			G1[i][j] = 0;
		}
	}
	for (i = 0; i < LANES_PLUS_D; i++)
	{
		G1[i][i] = 1;
	}

	for (i = 0; i < LANES_PLUS_D; i++)
	{
		for (j = 0; j < LANES_PLUS_D * R_GAMMA; j++)
		{
			G2[i][j] = 0;
		}
	}
	for (i = 0; i < LANES_PLUS_D; i++)
	{
		for (j = 0; j < R_GAMMA; j++)
		{
			G2[i][R_GAMMA * i + j] = g[j];
		}
	}
}

void r_prove(R_PROOF *out, const R_PP *pp, const R_ULP *ulp, const LANES_PLUS_Rq *s, aes256ctr_ctx *ctx, LANES_PLUS_RHO *rho, const void (*rho_callback)(LANES_PLUS_RHO *, const void *))
{
	LANES_PLUS_Rq e;
	LANES_PLUS_Rq_CRT e_crt, *s_crt;
	LANES_PLUS_Rq_CRT q0_v_crt;
	int64_t b[LANES_PLUS_D * R_GAMMA];
	int64_t G[LANES_PLUS_D][LANES_PLUS_D * R_GAMMA];
	LANES_PLUS_Rq_CRT neg_I_crt;
	int64_t I_d[LANES_PLUS_D][LANES_PLUS_D];

	size_t i, j;

	s_crt = malloc(ulp->dim * sizeof(LANES_PLUS_Rq_CRT));

	for (i = 0; i < ulp->dim; i++)
	{
		lanes_plus_rq_to_crt(s_crt + i, s + i);
	}

	lanes_plus_rq_crt_inner_product_nomodq(&e_crt, ulp->B_crt, s_crt, ulp->dim);

	free(s_crt);

	set_lanes_plus_ulp(&neg_I_crt, &q0_v_crt, I_d, G, ulp->v);

	lanes_plus_rq_crt_sub_nomodq(&e_crt, &e_crt, &q0_v_crt);
	lanes_plus_crt_to_rq(&e, &e_crt);

	for (i = 0; i < LANES_PLUS_D; i++)
	{
		for (j = 0; j < R_GAMMA; j++)
		{
			b[R_GAMMA * i + j] = q0_decomp[e.poly[i]][j];
		}
		e.poly[i] -= (lanes_plus_q0 - 1) / 2;
	}

	LANES_PLUS_COM_SEC lanes_plus_com_sec = {
		.m = &e,
		.r = s,
		.v = b,
	};
	lanes_plus_com(&(out->t), &lanes_plus_com_sec, pp, ctx);

	LANES_PLUS_ULP lanes_plus_ulp = {
		.A_crt = ulp->B_crt,
		.B_crt = &neg_I_crt,
		.t_crt = &q0_v_crt,
		.G1 = I_d,
		.G2 = G,
		.dim_r = ulp->dim,
	};
	lanes_plus_prove(&(out->pi), pp, lanes_mp_prove, &lanes_plus_ulp, &(out->t), &lanes_plus_com_sec, ctx, rho, rho_callback);
}

int r_ver(const R_PP *pp, const R_ULP *ulp, const R_PROOF *in, LANES_PLUS_RHO *rho, const void (*rho_callback)(LANES_PLUS_RHO *, const void *))
{
	LANES_PLUS_Rq_CRT q0_v_crt;
	int64_t G[LANES_PLUS_D][LANES_PLUS_D * R_GAMMA];
	LANES_PLUS_Rq_CRT neg_I_crt;
	int64_t I_d[LANES_PLUS_D][LANES_PLUS_D];

	set_lanes_plus_ulp(&neg_I_crt, &q0_v_crt, I_d, G, ulp->v);
	LANES_PLUS_ULP lanes_plus_ulp = {
		.A_crt = ulp->B_crt,
		.B_crt = &neg_I_crt,
		.t_crt = &q0_v_crt,
		.G1 = I_d,
		.G2 = G,
		.dim_r = ulp->dim,
	};
	return lanes_plus_ver(pp, lanes_mp_ver, &(lanes_plus_ulp), &(in->t), &(in->pi), rho, rho_callback);
}
