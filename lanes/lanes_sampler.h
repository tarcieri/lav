#ifndef _H_LANES_SAMPLER
#define _H_LANES_SAMPLER

#include "aes256ctr.h"
#include "lanes_rqhat.h"

void lanes_sampler_rqhat(int64_t *out, const size_t len, aes256ctr_ctx *ctx);
void lanes_sampler_rqhat_1d(LANES_Rqhat *out, const size_t len,
                            aes256ctr_ctx *ctx);
void lanes_sampler_c(LANES_Rqhat_16 *out, aes256ctr_ctx *ctx);

#endif
