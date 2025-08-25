#include "lav_sampler.h"
#include "aes256ctr.h"
#include "fips202.h"
#include "lanes_plus.h"
#include "lanes_plus_mod.h"
#include "lav.h"

/* Sample ZZ_q0 */
static const uint8_t sampler_zzq0_check = 244;
static inline uint8_t lav_sampler_zzq0(uint8_t *buf, uint8_t **buf_head,
                                       size_t *buf_rem, aes256ctr_ctx *ctx) {
  uint8_t x;

  do {
    if ((ctx) && (*buf_rem < 1)) {
      aes256ctr_squeezeblocks(buf, 1, ctx);
      *buf_rem = AES256CTR_BLOCKBYTES;
      *buf_head = buf;
    }
    x = **buf_head;
    (*buf_head)++;
    (*buf_rem)--;
  } while (1 ^ (ct_lt(x, sampler_zzq0_check) >> 63));
  return lanes_plus_modq0(x);
}

/* Sample ZZ_p */
static const uint64_t sampler_zzp_check = 1097498362337ULL;
static inline uint64_t lav_sampler_zzp(uint8_t *buf, uint8_t **buf_head,
                                       size_t *buf_rem, aes256ctr_ctx *ctx) {
  uint64_t x;

  do {
    if ((ctx) && (*buf_rem < 5)) {
      aes256ctr_squeezeblocks(buf, 1, ctx);
      *buf_rem = AES256CTR_BLOCKBYTES;
      *buf_head = buf;
    }
    x = load_40(*buf_head);
    *buf_head += 5;
    *buf_rem -= 5;
  } while (1 ^ (ct_lt(x, sampler_zzp_check) >> 63));
  return lanes_plus_modp(x);
}

void lav_sampler_rq_crt_1d(LANES_PLUS_Rq_CRT *out_crt, const size_t len,
                           aes256ctr_ctx *ctx) {
  size_t i, j;
  uint8_t r[AES256CTR_BLOCKBYTES];
  uint8_t *r_head;
  size_t rem = 0;
  for (i = 0; i < len; i++) {
    for (j = 0; j < LANES_PLUS_D; j++) {
      out_crt[i].poly_q0[j] = lav_sampler_zzq0(r, &r_head, &rem, ctx);
      out_crt[i].poly_p[j] = lav_sampler_zzp(r, &r_head, &rem, ctx);
    }
  }
}

static inline uint16_t mod3(const uint16_t a) {
  uint16_t c = a * 21846;
  return (((c >> 8) + 1) * 3) >> 8;
}

/* Sample {-1,0,1} */
static const uint8_t sampler_ternary_check = 255;
static inline int8_t lav_sampler_ternary(uint8_t *buf, uint8_t **buf_head,
                                         size_t *buf_rem, aes256ctr_ctx *ctx) {
  uint8_t x;

  do {
    if (*buf_rem < 1) {
      aes256ctr_squeezeblocks(buf, 1, ctx);
      *buf_rem = AES256CTR_BLOCKBYTES;
      *buf_head = buf;
    }
    x = **buf_head;
    (*buf_head)++;
    (*buf_rem)--;
  } while (1 ^ (ct_lt(x, sampler_ternary_check) >> 63));
  return mod3(x) - 1;
}

void lav_sampler_ternary_1d(LANES_PLUS_Rq *out, const size_t len,
                            aes256ctr_ctx *ctx) {
  size_t i, j;
  uint8_t r[AES256CTR_BLOCKBYTES];
  uint8_t *r_head;
  size_t rem = 0;
  for (i = 0; i < len; i++) {
    for (j = 0; j < LANES_PLUS_D; j++) {
      out[i].poly[j] = lav_sampler_ternary(r, &r_head, &rem, ctx);
    }
  }
}

#define G_OUTLEN 8107
void lav_sampler_g_crt(LANES_PLUS_Rq_CRT *out_crt, const unsigned char *m,
                       const size_t mlen) {
  size_t i, j;
  uint8_t r[G_OUTLEN];
  uint8_t *r_head = r;
  size_t rem = G_OUTLEN;

  shake256(r, G_OUTLEN, m, mlen);
  for (i = 0; i < LAV_L; i++) {
    for (j = 0; j < LANES_PLUS_D; j++) {
      out_crt[i].poly_q0[j] = lav_sampler_zzq0(r, &r_head, &rem, NULL);
      out_crt[i].poly_p[j] = lav_sampler_zzp(r, &r_head, &rem, NULL);
    }
  }
}
