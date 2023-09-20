#ifndef _H_LANES_PLUS_RQ
#define _H_LANES_PLUS_RQ

#include <stdint.h>
#include <stddef.h>

static const uint64_t lanes_plus_q0 = 61;
static const uint64_t lanes_plus_p = 2253613291;
static const uint64_t lanes_plus_q = lanes_plus_q0 * lanes_plus_p;

#define LANES_PLUS_D 32

typedef struct
{
	int64_t poly_q0[LANES_PLUS_D];
	int64_t poly_p[LANES_PLUS_D];
} LANES_PLUS_Rq;

void lanes_plus_rq_mul(LANES_PLUS_Rq *out, const LANES_PLUS_Rq *a, const LANES_PLUS_Rq *b);

#endif
