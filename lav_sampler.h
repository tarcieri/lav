#ifndef _H_LAV_SAMPLER
#define _H_LAV_SAMPLER

#include <stdint.h>
#include "lanes_plus.h"
#include "aes256ctr.h"

void lav_sampler_rq_1d(LANES_PLUS_Rq *out, const size_t len, aes256ctr_ctx *ctx);
void lav_sampler_ternary_1d(LANES_PLUS_Rq *out, const size_t len, aes256ctr_ctx *ctx);

#endif

