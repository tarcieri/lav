#ifndef _H_LANES_RQ
#define _H_LANES_RQ

#include <stdint.h>
#include <stddef.h>

static const uint64_t lanes_q = 67112897;
#define LANES_DHAT 128
#define LANES_L 32
static const size_t lanes_subring_size = LANES_DHAT / LANES_L;

typedef struct
{
	int64_t poly[LANES_DHAT];
} LANES_Rq;

#define LANES_NHAT 6
#define LANES_LHAT 7
#define LANES_N 6

#define LANES_SECRET_DIM (LANES_NHAT + LANES_LHAT + LANES_N + 3)

#define LANES_WHAT 44
#define LANES_DELTA (LANES_DHAT / LANES_L)
#define LANES_WTILDE (LANES_WHAT / LANES_DELTA)

#define LANES_AN (LANES_N * LANES_L)

void lanes_rq_ntt(LANES_Rq *a);
void lanes_rq_intt(LANES_Rq *a);
void lanes_rq_mul(LANES_Rq *out, const LANES_Rq *a, const LANES_Rq *b);
void lanes_rq_add_nomodq(LANES_Rq *out, const LANES_Rq *a, const LANES_Rq *b);
void lanes_rq_sub_nomodq(LANES_Rq *out, const LANES_Rq *a, const LANES_Rq *b);
void lanes_rq_modq(LANES_Rq *a);
void lanes_rq_add(LANES_Rq *out, const LANES_Rq *a, const LANES_Rq *b);
void lanes_rq_sub(LANES_Rq *out, const LANES_Rq *a, const LANES_Rq *b);
void lanes_rq_inner_product_nomodq_B0(LANES_Rq *out, const LANES_Rq *B0vec, const LANES_Rq *x, const size_t index);
void lanes_rq_inner_product_B0(LANES_Rq *out, const LANES_Rq *B0vec, const LANES_Rq *x, const size_t index);
void lanes_rq_inner_product_nomodq_b(LANES_Rq *out, const LANES_Rq *bvec, const LANES_Rq *x, const size_t index);
void lanes_rq_inner_product_b(LANES_Rq *out, const LANES_Rq *bvec, const LANES_Rq *x, const size_t index);

static inline int check_rq_equal(const LANES_Rq *a, const LANES_Rq *b)
{
	size_t i;
	for (i = 0; i < LANES_DHAT; i++)
	{
		if (a->poly[i] != b->poly[i])
		{
			return 0;
		}
	}
	return 1;
}

#endif
