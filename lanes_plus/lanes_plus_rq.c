#include "lanes_plus_rq.h"
#include "lanes_plus_mod.h"

/* Multiplication over R_{q0,d} */
static void rq0_mul(int32_t *out, const int32_t *a, const int32_t *b)
{
	int32_t c[LANES_PLUS_D * 2] = {0}, z[LANES_PLUS_D] = {0};
	int32_t a1[LANES_PLUS_D / 2], b1[LANES_PLUS_D / 2];
	size_t i, j;
	int32_t x;
	const uint32_t q0 = lanes_plus_q0 * 1889;

	/* Layer 1 Karatsuba+schoolbook multiplication */
	for (i = 0; i < LANES_PLUS_D / 2; i++)
	{
		a1[i] = con_add(a[i] - a[i + LANES_PLUS_D / 2], lanes_plus_q0);
		b1[i] = con_add(b[i + LANES_PLUS_D / 2] - b[i], lanes_plus_q0);
	}
	for (i = 0; i < LANES_PLUS_D / 2; i++)
	{
		for (j = 0; j < LANES_PLUS_D / 2; j++)
		{
			c[i + j] = c[i + j] + a[i] * b[j];
			c[i + j + LANES_PLUS_D] = c[i + j + LANES_PLUS_D] + a[i + LANES_PLUS_D / 2] * b[j + LANES_PLUS_D / 2];
			z[i + j] = z[i + j] + a1[i] * b1[j];
		}
	}
	for (i = 0; i < LANES_PLUS_D / 2; i++)
	{
		x = c[i + LANES_PLUS_D / 2] + c[i + LANES_PLUS_D];
		c[i + LANES_PLUS_D / 2] = x + c[i] + z[i];
		c[i + LANES_PLUS_D] = x + c[i + LANES_PLUS_D / 2 * 3] + z[i + LANES_PLUS_D / 2];
	}

	for (i = 0; i < LANES_PLUS_D; i++)
	{
		out[i] = lanes_plus_modq0(c[i] - c[i + LANES_PLUS_D] + q0);
	}
}

/* Multiplication over R_{p,d} */
static void rp_mul(int64_t *out, const int64_t *a, const int64_t *b)
{
	int64_t c[LANES_PLUS_D * 2] = {0}, z[LANES_PLUS_D] = {0};
	int64_t a1[LANES_PLUS_D / 2], b1[LANES_PLUS_D / 2];
	size_t i, j;
	int64_t x;
	const uint64_t p0 = lanes_plus_p * 64;

	/* Layer 1 Karatsuba+schoolbook multiplication */
	for (i = 0; i < LANES_PLUS_D / 2; i++)
	{
		a1[i] = con_add(a[i] - a[i + LANES_PLUS_D / 2], lanes_plus_p);
		b1[i] = con_add(b[i + LANES_PLUS_D / 2] - b[i], lanes_plus_p);
	}
	for (i = 0; i < LANES_PLUS_D / 2; i++)
	{
		for (j = 0; j < LANES_PLUS_D / 2; j++)
		{
			c[i + j] = c[i + j] + lanes_plus_modp_plantard(a[i], b[j]);
			c[i + j + LANES_PLUS_D] = c[i + j + LANES_PLUS_D] + lanes_plus_modp_plantard(a[i + LANES_PLUS_D / 2], b[j + LANES_PLUS_D / 2]);
			z[i + j] = z[i + j] + lanes_plus_modp_plantard(a1[i], b1[j]);
		}
	}
	for (i = 0; i < LANES_PLUS_D / 2; i++)
	{
		x = c[i + LANES_PLUS_D / 2] + c[i + LANES_PLUS_D];
		c[i + LANES_PLUS_D / 2] = x + c[i] + z[i];
		c[i + LANES_PLUS_D] = x + c[i + LANES_PLUS_D / 2 * 3] + z[i + LANES_PLUS_D / 2];
	}

	for (i = 0; i < LANES_PLUS_D; i++)
	{
		out[i] = lanes_plus_modp(c[i] - c[i + LANES_PLUS_D] + p0);
	}
}

void lanes_plus_rq_crt_mul(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq_CRT *a, const LANES_PLUS_Rq_CRT *b)
{
	rq0_mul(out->poly_q0, a->poly_q0, b->poly_q0);
	rp_mul(out->poly_p, a->poly_p, b->poly_p);
}

void lanes_plus_rq_crt_modq(LANES_PLUS_Rq_CRT *a)
{
	size_t i;
	for (i = 0; i < LANES_PLUS_D; i++)
	{
		a->poly_q0[i] = lanes_plus_modq0(a->poly_q0[i]);
		a->poly_p[i] = lanes_plus_modp(a->poly_p[i]);
	}
}

void lanes_plus_rq_crt_add_nomodq(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq_CRT *a, const LANES_PLUS_Rq_CRT *b)
{
	size_t i;
	for (i = 0; i < LANES_PLUS_D; i++)
	{
		out->poly_q0[i] = a->poly_q0[i] + b->poly_q0[i];
		out->poly_p[i] = a->poly_p[i] + b->poly_p[i];
	}
}

void lanes_plus_rq_crt_add(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq_CRT *a, const LANES_PLUS_Rq_CRT *b)
{
	lanes_plus_rq_crt_add_nomodq(out, a, b);
	lanes_plus_rq_crt_modq(out);
}

void lanes_plus_rq_crt_sub_nomodq(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq_CRT *a, const LANES_PLUS_Rq_CRT *b)
{
	size_t i;
	for (i = 0; i < LANES_PLUS_D; i++)
	{
		out->poly_q0[i] = a->poly_q0[i] - b->poly_q0[i] + lanes_plus_q0;
		out->poly_p[i] = a->poly_p[i] - b->poly_p[i] + lanes_plus_p;
	}
}

void lanes_plus_rq_crt_sub(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq_CRT *a, const LANES_PLUS_Rq_CRT *b)
{
	lanes_plus_rq_crt_sub_nomodq(out, a, b);
	lanes_plus_rq_crt_modq(out);
}

void lanes_plus_rq_crt_inner_product_nomodq(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq_CRT *a, const LANES_PLUS_Rq_CRT *b, const size_t len)
{
	size_t i;
	LANES_PLUS_Rq_CRT buf;

	lanes_plus_rq_crt_mul(out, a, b);
	for (i = 1; i < len; i++)
	{
		lanes_plus_rq_crt_mul(&buf, a + i, b + i);
		lanes_plus_rq_crt_add_nomodq(out, out, &buf);
	}
}

void lanes_plus_rq_crt_inner_product(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq_CRT *a, const LANES_PLUS_Rq_CRT *b, const size_t len)
{
	lanes_plus_rq_crt_inner_product_nomodq(out, a, b, len);
	lanes_plus_rq_crt_modq(out);
}

void lanes_plus_rq_to_crt(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq *in)
{
	size_t i;
	for (i = 0; i < LANES_PLUS_D; i++)
	{
		uint64_t x = con_add(in->poly[i], lanes_plus_q);
		out->poly_q0[i] = lanes_plus_modq0(x);
		out->poly_p[i] = lanes_plus_modp_then_convert(x);
	}
}

void lanes_plus_crt_to_rq(LANES_PLUS_Rq *out, const LANES_PLUS_Rq_CRT *in)
{
	size_t i;
	for (i = 0; i < LANES_PLUS_D; i++)
	{
		out->poly[i] = lanes_plus_modq_crt_to_zz(in->poly_q0[i], in->poly_p[i]);
	}
}

void lanes_plus_crt_to_rounding(LANES_PLUS_Rq *out, const LANES_PLUS_Rq_CRT *in)
{
	size_t i;
	for (i = 0; i < LANES_PLUS_D; i++)
	{
		out->poly[i] = lanes_plus_modq_crt_to_rounding(in->poly_q0[i], in->poly_p[i]);
	}
}

void lanes_plus_rounding_mulq0_to_crt(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq *in)
{
	size_t i;
	for (i = 0; i < LANES_PLUS_D; i++)
	{
		out->poly_q0[i] = 0;
		out->poly_p[i] = lanes_plus_modp_then_convert(lanes_plus_q0 * in->poly[i]);
	}
}

/* Multiplication over R_{d} */
void lanes_plus_r_mul(LANES_PLUS_Rq *out, const LANES_PLUS_Rq *a, const LANES_PLUS_Rq *b)
{
	int64_t c[LANES_PLUS_D * 2] = {0}, z[LANES_PLUS_D] = {0};
	int64_t a1[LANES_PLUS_D / 2], b1[LANES_PLUS_D / 2];
	size_t i, j;
	int64_t x;

	/* Layer 1 Karatsuba+schoolbook multiplication */
	for (i = 0; i < LANES_PLUS_D / 2; i++)
	{
		a1[i] = a->poly[i] - a->poly[i + LANES_PLUS_D / 2];
		b1[i] = b->poly[i + LANES_PLUS_D / 2] - b->poly[i];
	}
	for (i = 0; i < LANES_PLUS_D / 2; i++)
	{
		for (j = 0; j < LANES_PLUS_D / 2; j++)
		{
			c[i + j] = c[i + j] + a->poly[i] * b->poly[j];
			c[i + j + LANES_PLUS_D] = c[i + j + LANES_PLUS_D] + a->poly[i + LANES_PLUS_D / 2] * b->poly[j + LANES_PLUS_D / 2];
			z[i + j] = z[i + j] + a1[i] * b1[j];
		}
	}
	for (i = 0; i < LANES_PLUS_D / 2; i++)
	{
		x = c[i + LANES_PLUS_D / 2] + c[i + LANES_PLUS_D];
		c[i + LANES_PLUS_D / 2] = x + c[i] + z[i];
		c[i + LANES_PLUS_D] = x + c[i + LANES_PLUS_D / 2 * 3] + z[i + LANES_PLUS_D / 2];
	}

	for (i = 0; i < LANES_PLUS_D; i++)
	{
		out->poly[i] = c[i] - c[i + LANES_PLUS_D];
	}
}

void lanes_plus_r_add(LANES_PLUS_Rq *out, const LANES_PLUS_Rq *a, const LANES_PLUS_Rq *b)
{
	size_t i;
	for (i = 0; i < LANES_PLUS_D; i++)
	{
		out->poly[i] = a->poly[i] + b->poly[i];
	}
}
