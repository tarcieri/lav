#include "lanes_plus_rq.h"
#include "lanes_plus_mod.h"

/* Kronecker substitution for d=32 */
static void pack_32_mod_q0(int64_t *out, const int64_t *a)
{
	out[0]=a[0]|(a[1]<<17);
	out[1]=(a[2]<<5)|(a[3]<<22);
	out[2]=(a[4]<<10)|((a[5]&3)<<27);
	out[3]=(a[5]>>2)|(a[6]<<15);
	out[4]=(a[7]<<3)|(a[8]<<20);
	out[5]=(a[9]<<8)|((a[10]&15)<<25);
	out[6]=(a[10]>>4)|(a[11]<<13);
	out[7]=(a[12]<<1)|(a[13]<<18);
	out[8]=(a[14]<<6)|(a[15]<<23);
	out[9]=(a[16]<<11)|((a[17]&1)<<28);
	out[10]=(a[17]>>1)|(a[18]<<16);
	out[11]=(a[19]<<4)|(a[20]<<21);
	out[12]=(a[21]<<9)|((a[22]&7)<<26);
	out[13]=(a[22]>>3)|(a[23]<<14);
	out[14]=(a[24]<<2)|(a[25]<<19);
	out[15]=(a[26]<<7)|((a[27]&31)<<24);
	out[16]=(a[27]>>5)|(a[28]<<12);
	out[17]=a[29]|(a[30]<<17);
	out[18]=a[31]<<5;
}

/* Kronecker unpacking for d=32 */
static void unpack_32_mod_q0(int64_t *out, const int64_t *a)
{
	const uint64_t q0 = lanes_plus_q0 * 1889;
	out[0]=lanes_plus_modq0((a[0]&131071)+q0-((a[18]>>22)|((a[19]&1023)<<7)));
	out[1]=lanes_plus_modq0(((a[0]>>17)|((a[1]&31)<<12))+q0-((a[19]>>10)&131071));
	out[2]=lanes_plus_modq0(((a[1]>>5)&131071)+q0-((a[19]>>27)|((a[20]&32767)<<2)));
	out[3]=lanes_plus_modq0(((a[1]>>22)|((a[2]&1023)<<7))+q0-((a[20]>>15)|((a[21]&7)<<14)));
	out[4]=lanes_plus_modq0(((a[2]>>10)&131071)+q0-((a[21]>>3)&131071));
	out[5]=lanes_plus_modq0(((a[2]>>27)|((a[3]&32767)<<2))+q0-((a[21]>>20)|((a[22]&255)<<9)));
	out[6]=lanes_plus_modq0(((a[3]>>15)|((a[4]&7)<<14))+q0-((a[22]>>8)&131071));
	out[7]=lanes_plus_modq0(((a[4]>>3)&131071)+q0-((a[22]>>25)|((a[23]&8191)<<4)));
	out[8]=lanes_plus_modq0(((a[4]>>20)|((a[5]&255)<<9))+q0-((a[23]>>13)|((a[24]&1)<<16)));
	out[9]=lanes_plus_modq0(((a[5]>>8)&131071)+q0-((a[24]>>1)&131071));
	out[10]=lanes_plus_modq0(((a[5]>>25)|((a[6]&8191)<<4))+q0-((a[24]>>18)|((a[25]&63)<<11)));
	out[11]=lanes_plus_modq0(((a[6]>>13)|((a[7]&1)<<16))+q0-((a[25]>>6)&131071));
	out[12]=lanes_plus_modq0(((a[7]>>1)&131071)+q0-((a[25]>>23)|((a[26]&2047)<<6)));
	out[13]=lanes_plus_modq0(((a[7]>>18)|((a[8]&63)<<11))+q0-((a[26]>>11)&131071));
	out[14]=lanes_plus_modq0(((a[8]>>6)&131071)+q0-((a[26]>>28)|((a[27]&65535)<<1)));
	out[15]=lanes_plus_modq0(((a[8]>>23)|((a[9]&2047)<<6))+q0-((a[27]>>16)|((a[28]&15)<<13)));
	out[16]=lanes_plus_modq0(((a[9]>>11)&131071)+q0-((a[28]>>4)&131071));
	out[17]=lanes_plus_modq0(((a[9]>>28)|((a[10]&65535)<<1))+q0-((a[28]>>21)|((a[29]&511)<<8)));
	out[18]=lanes_plus_modq0(((a[10]>>16)|((a[11]&15)<<13))+q0-((a[29]>>9)&131071));
	out[19]=lanes_plus_modq0(((a[11]>>4)&131071)+q0-((a[29]>>26)|((a[30]&16383)<<3)));
	out[20]=lanes_plus_modq0(((a[11]>>21)|((a[12]&511)<<8))+q0-((a[30]>>14)|((a[31]&3)<<15)));
	out[21]=lanes_plus_modq0(((a[12]>>9)&131071)+q0-((a[31]>>2)&131071));
	out[22]=lanes_plus_modq0(((a[12]>>26)|((a[13]&16383)<<3))+q0-((a[31]>>19)|((a[32]&127)<<10)));
	out[23]=lanes_plus_modq0(((a[13]>>14)|((a[14]&3)<<15))+q0-((a[32]>>7)&131071));
	out[24]=lanes_plus_modq0(((a[14]>>2)&131071)+q0-((a[32]>>24)|((a[33]&4095)<<5)));
	out[25]=lanes_plus_modq0(((a[14]>>19)|((a[15]&127)<<10))+q0-((a[33]>>12)&131071));
	out[26]=lanes_plus_modq0(((a[15]>>7)&131071)+q0-((a[33]>>29)|((a[34]&131071)<<0)));
	out[27]=lanes_plus_modq0(((a[15]>>24)|((a[16]&4095)<<5))+q0-((a[34]>>17)|((a[35]&31)<<12)));
	out[28]=lanes_plus_modq0(((a[16]>>12)&131071)+q0-((a[35]>>5)&131071));
	out[29]=lanes_plus_modq0(((a[16]>>29)|((a[17]&131071)<<0))+q0-((a[35]>>22)|((a[36]&1023)<<7)));
	out[30]=lanes_plus_modq0(((a[17]>>17)|((a[18]&31)<<12))+q0-((a[36]>>10)&131071));
	out[31]=lanes_plus_modq0(((a[18]>>5)&131071)+q0-((a[36]>>27)|((a[37]&32767)<<2)));
}

/* Multiplication over R_{q0,d} */
static void rq0_mul(int64_t *out, const int64_t *a, const int64_t *b)
{
	int64_t a_pack[19], b_pack[19], c_pack[38] = {0};

	size_t i, j;

	pack_32_mod_q0(a_pack, a);
	pack_32_mod_q0(b_pack, b);

	for (i = 0; i < 19; i++)
	{
		for (j = 0; j < 19; j++)
		{
			c_pack[i + j] += a_pack[i] * b_pack[j];
		}
	}

	for (i = 1; i < 38; i++)
	{
		c_pack[i] += (c_pack[i - 1] >> 29);
		c_pack[i - 1] &= (1L << 29) - 1;
	}

	unpack_32_mod_q0(out, c_pack);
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

void lanes_plus_r_mod2k(LANES_PLUS_Rq *out, const LANES_PLUS_Rq *in, const uint64_t k2)
{
	size_t i;
	for (i = 0; i < LANES_PLUS_D; i++)
	{
		out->poly[i] = (in->poly[i] + k2) & (k2 - 1);
	}
}

/* Multiplication over R_{2^k,d} */
void lanes_plus_r2k_mul(LANES_PLUS_Rq *out, const LANES_PLUS_Rq *a, const LANES_PLUS_Rq *b, const uint64_t k2)
{
	int64_t c[LANES_PLUS_D * 2] = {0}, z[LANES_PLUS_D] = {0};
	int64_t a1[LANES_PLUS_D / 2], b1[LANES_PLUS_D / 2];
	size_t i, j;
	int64_t x;

	/* Layer 1 Karatsuba+schoolbook multiplication */
	for (i = 0; i < LANES_PLUS_D / 2; i++)
	{
		a1[i] = (a->poly[i] - a->poly[i + LANES_PLUS_D / 2] + k2) & (k2 - 1);
		b1[i] = (b->poly[i + LANES_PLUS_D / 2] - b->poly[i] + k2) & (k2 - 1);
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
		out->poly[i] = ((c[i] & (k2 - 1)) - (c[i + LANES_PLUS_D] & (k2 - 1)) + k2) & (k2 - 1);
	}
}

void lanes_plus_r2k_sub_nomod2k(LANES_PLUS_Rq *out, const LANES_PLUS_Rq *a, const LANES_PLUS_Rq *b, const uint64_t k2)
{
	size_t i;
	for (i = 0; i < LANES_PLUS_D; i++)
	{
		out->poly[i] = a->poly[i] - b->poly[i] + k2;
	}
}

void lanes_plus_r2k_inner_product_nomod2k(LANES_PLUS_Rq *out, const LANES_PLUS_Rq *a, const LANES_PLUS_Rq *b, const size_t len, const uint64_t k2)
{
	size_t i;
	LANES_PLUS_Rq buf;

	lanes_plus_r2k_mul(out, a, b, k2);
	for (i = 1; i < len; i++)
	{
		lanes_plus_r2k_mul(&buf, a + i, b + i, k2);
		lanes_plus_r_add(out, out, &buf);
	}
}
