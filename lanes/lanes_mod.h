#ifndef _H_LANES_MOD
#define _H_LANES_MOD

#include "basic.h"
#include "lanes_rqhat.h"

static const uint64_t lanes_plantard_factor = 21302177;

static inline uint64_t lanes_plantard(const uint64_t a, const uint64_t b,
                                      const uint64_t r, const uint64_t q) {
  uint64_t c = a * b * r;
  return (((c >> 32) + 1) * q) >> 32;
}

static inline uint64_t lanes_plantard_const(const uint64_t a, const uint64_t b,
                                            const uint64_t q) {
  return lanes_plantard(a, b, 1, q);
}

static inline uint64_t lanes_modqhat_plantard(const uint64_t a,
                                              const uint64_t b) {
  return lanes_plantard(a, b, 4458602998682878017ULL, lanes_qhat);
}

static inline uint64_t lanes_modqhat_plantard_const(const uint64_t a,
                                                    const uint64_t b) {
  return lanes_plantard_const(a, b, lanes_qhat);
}

static inline uint64_t lanes_modqhat(const uint64_t a) {
  return lanes_modqhat_plantard_const(a, 274861388769ULL);
}

static inline uint64_t lanes_modqhat_plantard_convert(const uint64_t a) {
  return lanes_modqhat_plantard_const(a, 5855145954016288630ULL);
}

#endif
