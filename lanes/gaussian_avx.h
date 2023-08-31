#ifndef _H_GAUSSIAN_AVX
#define _H_GAUSSIAN_AVX

#include <stdint.h>
#include "aes256ctr.h"

void lanes_gaussian_sampler_s1(int64_t *sample, uint32_t slen, aes256ctr_ctx *ctx);
void lanes_gaussian_sampler_s2(int64_t *sample, uint32_t slen, aes256ctr_ctx *ctx);
void lanes_gaussian_sampler_phieta_m(int64_t *sample, uint32_t slen, aes256ctr_ctx *ctx);
void lanes_gaussian_sampler_phieta(int64_t *sample, uint32_t slen, aes256ctr_ctx *ctx);

#endif
