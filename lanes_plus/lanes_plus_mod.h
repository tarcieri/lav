#ifndef _H_LANES_PLUS_MOD
#define _H_LANES_PLUS_MOD

#include "lanes_plus_rq.h"
#include "lanes_mod.h"

static inline uint32_t lane_plus_modq0(uint32_t a)
{
	uint32_t c = a * 70409300;
	return (((c >> 16) + 1) * lanes_plus_q0) >> 16;
}

static inline uint64_t lanes_plus_modp_plantard(const uint64_t a, const uint64_t b)
{
	return lanes_plantard(a, b, 16656990242739322819ULL, lanes_plus_p);
}

static inline uint64_t lanes_plus_modp_plantard_convert(const uint64_t a)
{
	return lanes_plantard_const(a, 2441488066417092371ULL, lanes_plus_p);
}

#endif

