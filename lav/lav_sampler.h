#ifndef _H_LAV_SAMPLER
#define _H_LAV_SAMPLER

#include "aes256ctr.h"
#include "lanes_plus.h"
#include <stdint.h>

void lav_sampler_rq_crt_1d(LANES_PLUS_Rq_CRT *out_crt, const size_t len,
                           aes256ctr_ctx *ctx);
void lav_sampler_ternary_1d(LANES_PLUS_Rq *out, const size_t len,
                            aes256ctr_ctx *ctx);
void lav_sampler_g_crt(LANES_PLUS_Rq_CRT *out_crt, const unsigned char *m,
                       const size_t mlen);

#endif
