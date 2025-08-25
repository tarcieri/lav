#ifndef _H_LANES_PLUS_MOD
#define _H_LANES_PLUS_MOD

#include "lanes_mod.h"
#include "lanes_plus_rq.h"

static inline uint64_t lanes_plus_modq0(const uint64_t a) {
  return lanes_plantard_const(a, 302405640552615601ULL, lanes_plus_q0);
}

static inline uint64_t lanes_plus_modp_plantard(const uint64_t a,
                                                const uint64_t b) {
  return lanes_plantard(a, b, 5206161166958592001ULL, lanes_plus_p);
}

static inline uint64_t lanes_plus_modp_plantard_const(const uint64_t a,
                                                      const uint64_t b) {
  return lanes_plantard(a, b, 1, lanes_plus_p);
}

static inline uint64_t lanes_plus_modp_plantard_convert(const uint64_t a) {
  return lanes_plantard_const(a, 12191446746712278813ULL, lanes_plus_p);
}

static inline uint64_t lanes_plus_modp(const uint64_t a) {
  return lanes_plus_modp_plantard_convert(lanes_plus_modp_plantard(a, 1));
}

static inline uint64_t lanes_plus_modp_then_convert(const uint64_t a) {
  return lanes_plantard_const(lanes_plus_modp_plantard(a, 1),
                              17887517681337949457ULL, lanes_plus_p);
}

static inline uint64_t lanes_plus_modq_crt_to_zz(const uint64_t z_q0,
                                                 const uint64_t z_p) {
  uint64_t x = lanes_plus_modq0(z_q0);
  return x + lanes_plus_q0 *
                 lanes_plus_modp_plantard_convert(lanes_plantard_const(
                     lanes_plus_modp_plantard(z_p, 1) - x + lanes_plus_p,
                     9157516120954838369ULL, lanes_plus_p));
}

static inline uint64_t lanes_plus_modq_crt_to_rounding(const uint64_t z_q0,
                                                       const uint64_t z_p) {
  uint64_t x = lanes_plus_modq0(z_q0);
  return lanes_plus_modp_plantard_convert(
      lanes_plantard_const(lanes_plus_modp_plantard(z_p, 1) - x + lanes_plus_p,
                           9157516120954838369ULL, lanes_plus_p));
}

#endif
