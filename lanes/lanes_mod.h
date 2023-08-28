#ifndef _H_LANES_MOD
#define _H_LANES_MOD

#include "lanes_rq.h"

static const uint64_t lanes_plantard_convert_factor = 5855145954016288630ULL;
static const uint64_t lanes_plantard_r = 274861388769ULL;
static const uint64_t lanes_plantard_factor = 21302177;

static inline uint64_t lanes_modq_plantard(uint64_t a, uint64_t b)
{
    uint64_t c = a * b * 4458602998682878017ULL;
    return (((c >> 32) + 1) * lanes_q) >> 32;
}

static inline uint64_t lanes_modq_plantard_const(uint64_t a, uint64_t b)
{
    uint64_t c = a * b;
    return (((c >> 32) + 1) * lanes_q) >> 32;
}

static inline uint64_t lanes_modq(uint64_t a)
{
	return lanes_modq_plantard_const(a, lanes_plantard_r);
}

static inline uint64_t lanes_modq_plantard_convert(uint64_t a)
{
	return lanes_modq_plantard_const(a, lanes_plantard_convert_factor);
}

static inline uint64_t lanes_mod7(uint16_t a)
{
    uint16_t c = a * 9363;
    return (((c >> 8) + 1) * 7) >> 8;
}

static inline uint64_t lanes_con_sub(const uint64_t x, const uint64_t q)
{
	return x - ((-(1 ^ ((x - q) >> 63))) & q);
}

static inline uint64_t lanes_con_add(const uint64_t x, const uint64_t q)
{
	return x + ((-(x >> 63)) & q);
}

/* Barrett reduction
 * Input: x < 2^k
 * Output m = x % Q in [0, 2Q)
 * 
 * b = floor(2^k/Q)
 * t = floor((x * b) / 2^k), where t is an estimation of x / Q
 * m = x - t * Q */
static inline uint64_t lanes_mod308(const uint64_t x)
{
	return lanes_con_sub(x - ((x * 54471) >> 24) * 308, 308);
}

/* return (x < y) at the most significant bit */
static inline uint64_t lanes_ct_lt(uint64_t x, uint64_t y)
{
    return x - y;
}

/* return (x != y) at the most significant bit */
static inline uint64_t lanes_ct_neq(uint64_t x, uint64_t y)
{
    return (x - y) | (y - x);
}

static inline uint64_t lanes_load_48(const unsigned char *x)
{
	return ((uint64_t)(*x)) | (((uint64_t)(*(x + 1))) << 8) | (((uint64_t)(*(x + 2))) << 16) | (((uint64_t)(*(x + 3))) << 24) | (((uint64_t)(*(x + 4))) << 32) | (((uint64_t)(*(x + 5))) << 40);
}

static inline uint32_t lanes_load_32(const unsigned char *x)
{
    return ((uint32_t)(*x)) | (((uint32_t)(*(x + 1))) << 8) | (((uint32_t)(*(x + 2))) << 16) | (((uint32_t)(*(x + 3))) << 24);
}

static inline uint32_t lanes_load_24(const unsigned char *x)
{
    return ((uint32_t)(*x)) | (((uint32_t)(*(x + 1))) << 8) | (((uint32_t)(*(x + 2))) << 16);
}

#endif
