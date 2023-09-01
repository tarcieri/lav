#ifndef _H_LANES_MOD
#define _H_LANES_MOD

#include "lanes_rqhat.h"

static const uint64_t lanes_plantard_convert_factor = 5855145954016288630ULL;
static const uint64_t lanes_plantard_r = 274861388769ULL;
static const uint64_t lanes_plantard_factor = 21302177;

static inline uint64_t lanes_plantard(const uint64_t a, const uint64_t b, const uint64_t r, const uint64_t q)
{
	uint64_t c = a * b * r;
	return (((c >> 32) + 1) * q) >> 32;
}

static inline uint64_t lanes_plantard_const(const uint64_t a, const uint64_t b, const uint64_t q)
{
	return lanes_plantard(a, b, 1, q);
}

static inline uint64_t lanes_modqhat_plantard(const uint64_t a, const uint64_t b)
{
	return lanes_plantard(a, b, 4458602998682878017ULL, lanes_qhat);
}

static inline uint64_t lanes_modqhat_plantard_const(const uint64_t a, const uint64_t b)
{
	return lanes_plantard_const(a, b, lanes_qhat);
}

static inline uint64_t lanes_modqhat(const uint64_t a)
{
	return lanes_modqhat_plantard_const(a, lanes_plantard_r);
}

static inline uint64_t lanes_modqhat_plantard_convert(const uint64_t a)
{
	return lanes_modqhat_plantard_const(a, lanes_plantard_convert_factor);
}

static inline uint64_t lanes_con_sub(const uint64_t x, const uint64_t q)
{
	return x - ((-(1 ^ ((x - q) >> 63))) & q);
}

static inline uint64_t lanes_con_add(const uint64_t x, const uint64_t q)
{
	return x + ((-(x >> 63)) & q);
}

/* return (x < y) at the most significant bit */
static inline uint64_t lanes_ct_lt(const uint64_t x, const uint64_t y)
{
	return x - y;
}

/* return (x != y) at the most significant bit */
static inline uint64_t lanes_ct_neq(const uint64_t x, const uint64_t y)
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

#endif
