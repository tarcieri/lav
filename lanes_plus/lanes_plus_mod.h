#ifndef _H_LANES_PLUS_MOD
#define _H_LANES_PLUS_MOD

#include "lanes_plus_rq.h"
#include "lanes_mod.h"

static inline uint32_t lane_plus_mod_q0(uint32_t a)
{
	uint32_t c = a * 70409300;
	return (((c >> 16) + 1) * lanes_plus_q0) >> 16;
}



#endif

