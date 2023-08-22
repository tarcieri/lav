#include "lanes_sampler.h"
#include "lanes_mod.h"

/* Sample ZZ_q */
static const uint32_t sampler_zzq_check = 4228112511;
static inline uint32_t lanes_sampler_zzq(uint8_t *buf, uint8_t **buf_head, size_t *buf_rem, aes256ctr_ctx *ctx)
{
    uint32_t x;

	do
	{
		if (*buf_rem < 4)
		{
			aes256ctr_squeezeblocks(buf, 1, ctx);
			*buf_rem = AES256CTR_BLOCKBYTES;
			*buf_head = buf;
		}
        x = lanes_load_32(*buf_head);
        *buf_head += 4;
        *buf_rem -= 4;
	} while (1 ^ (lanes_ct_lt(x, sampler_zzq_check) >> 63));
	return lanes_modq(x);
}

void lanes_sampler_rq(int64_t *out, const size_t len, aes256ctr_ctx *ctx)
{
	size_t i;
    uint8_t r[AES256CTR_BLOCKBYTES];
    uint8_t *r_head;
    size_t rem = 0;
	for (i = 0; i < len; i++)
	{
		out[i] = lanes_sampler_zzq(r, &r_head, &rem, ctx);
	}
}

void lanes_sampler_rq_1d(LANES_Rq *out, const size_t len, aes256ctr_ctx *ctx)
{
	size_t i, j;
    uint8_t r[AES256CTR_BLOCKBYTES];
    uint8_t *r_head;
    size_t rem = 0;
	for (i = 0; i < len; i++)
	{
		for (j = 0; j < LANES_DHAT; j++)
		{
			out[i].poly[j] = lanes_sampler_zzq(r, &r_head, &rem, ctx);
		}
	}
}

void lanes_sampler_c(LANES_Rq *out, aes256ctr_ctx *ctx)
{
    uint8_t r[AES256CTR_BLOCKBYTES];
    uint8_t a[LANES_WHAT];
    uint8_t *r_head;
    size_t i, j, k, rem = 0;
    uint8_t x;
    uint64_t check;
    uint64_t rr;
    
	for (i = 0; i < LANES_DELTA; i++)
	{
		if (rem < 1)
		{
			aes256ctr_squeezeblocks(r, 1, ctx);
			rem = AES256CTR_BLOCKBYTES;
			r_head = r;
		}
		a[i * LANES_WTILDE] = (*(r_head++)) & (LANES_L - 1);
		rem--;
		for (j = 1; j < LANES_WTILDE; j++)
		{
			do
			{
				if (rem < 1)
				{
					aes256ctr_squeezeblocks(r, 1, ctx);
					rem = AES256CTR_BLOCKBYTES;
					r_head = r;
				}
				x = (*(r_head++)) & (LANES_L - 1);
				rem--;
				check = lanes_ct_neq(x, a[i * LANES_WTILDE]);
				for (k = 1; k < j; k++)
				{
					check &= lanes_ct_neq(x, a[i * LANES_WTILDE + k]);
				}
			} while (1 ^ (check >> 63));
			a[i * LANES_WTILDE + j] = x;
		}
		for (j = 0; j < LANES_WTILDE; j++)
		{
			a[i * LANES_WTILDE + j] = a[i * LANES_WTILDE + j] * LANES_DELTA + i;
		}
	}
	if (rem < (LANES_WHAT + 7) / 8)
	{
		aes256ctr_squeezeblocks(r, 1, ctx);
		r_head = r;
	}
	rr = lanes_load_48(r_head);
	for (i = 0; i < LANES_DHAT; i++)
	{
		out->poly[i] = 0;
	}
	for (i = 0; i < LANES_WHAT; i++)
	{
		out->poly[a[i]] = 1 - 2 * ((rr >> i) & 0x1);
	}
}
