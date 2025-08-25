#ifndef _H_GAUSSIAN_AVX
#define _H_GAUSSIAN_AVX

#include "aes256ctr.h"
#include <stdint.h>

void gaussian_sampler_s1(int16_t *sample, uint32_t slen, aes256ctr_ctx *ctx);
void gaussian_sampler_s2(int16_t *sample, uint32_t slen, aes256ctr_ctx *ctx);
void gaussian_sampler_phieta_m(int64_t *sample, uint32_t slen,
                               aes256ctr_ctx *ctx);
void gaussian_sampler_phieta(int64_t *sample, uint32_t slen,
                             aes256ctr_ctx *ctx);

uint64_t rej_phieta_m(const int64_t x, aes256ctr_ctx *ctx);
uint64_t rej_phieta(const int64_t x, aes256ctr_ctx *ctx);

#endif
