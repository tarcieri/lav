#ifndef _H_BASIC
#define _H_BASIC

#include <stdint.h>

static inline uint64_t con_sub(const uint64_t x, const uint64_t q) {
  return x - ((-(1 ^ ((x - q) >> 63))) & q);
}

static inline uint64_t con_add(const uint64_t x, const uint64_t q) {
  return x + ((-(x >> 63)) & q);
}

/* return (x < y) at the most significant bit */
static inline uint64_t ct_lt(const uint64_t x, const uint64_t y) {
  return x - y;
}

/* return (x != y) at the most significant bit */
static inline uint64_t ct_neq(const uint64_t x, const uint64_t y) {
  return (x - y) | (y - x);
}

static inline uint64_t load_48(const unsigned char *x) {
  return ((uint64_t)(*x)) | (((uint64_t)(*(x + 1))) << 8) |
         (((uint64_t)(*(x + 2))) << 16) | (((uint64_t)(*(x + 3))) << 24) |
         (((uint64_t)(*(x + 4))) << 32) | (((uint64_t)(*(x + 5))) << 40);
}

static inline uint64_t load_40(const unsigned char *x) {
  return ((uint64_t)(*x)) | (((uint64_t)(*(x + 1))) << 8) |
         (((uint64_t)(*(x + 2))) << 16) | (((uint64_t)(*(x + 3))) << 24) |
         (((uint64_t)(*(x + 4))) << 32);
}

static inline uint32_t load_32(const unsigned char *x) {
  return ((uint32_t)(*x)) | (((uint32_t)(*(x + 1))) << 8) |
         (((uint32_t)(*(x + 2))) << 16) | (((uint32_t)(*(x + 3))) << 24);
}

static inline uint32_t load_24(const unsigned char *x) {
  return ((uint32_t)(*x)) | (((uint32_t)(*(x + 1))) << 8) |
         (((uint32_t)(*(x + 2))) << 16);
}

static inline void store_16(unsigned char *x, const uint16_t c) {
  *x = c;
  *(x + 1) = c >> 8;
}

static inline void store_32(unsigned char *x, const uint32_t c) {
  *x = c;
  *(x + 1) = c >> 8;
  *(x + 2) = c >> 16;
  *(x + 3) = c >> 24;
}

static inline void store_40(unsigned char *x, const uint64_t c) {
  *x = c;
  *(x + 1) = c >> 8;
  *(x + 2) = c >> 16;
  *(x + 3) = c >> 24;
  *(x + 4) = c >> 32;
}

#endif
