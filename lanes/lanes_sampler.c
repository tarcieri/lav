#include "lanes_sampler.h"
#include "lanes_mod.h"

/* Sample ZZ_qhat */
static const uint32_t sampler_zzqhat_check = 4228112511;
static inline uint32_t lanes_sampler_zzqhat(uint8_t *buf, uint8_t **buf_head,
                                            size_t *buf_rem,
                                            aes256ctr_ctx *ctx) {
  uint32_t x;

  do {
    if (*buf_rem < 4) {
      aes256ctr_squeezeblocks(buf, 1, ctx);
      *buf_rem = AES256CTR_BLOCKBYTES;
      *buf_head = buf;
    }
    x = load_32(*buf_head);
    *buf_head += 4;
    *buf_rem -= 4;
  } while (1 ^ (ct_lt(x, sampler_zzqhat_check) >> 63));
  return lanes_modqhat(x);
}

void lanes_sampler_rqhat(int64_t *out, const size_t len, aes256ctr_ctx *ctx) {
  size_t i;
  uint8_t r[AES256CTR_BLOCKBYTES];
  uint8_t *r_head;
  size_t rem = 0;
  for (i = 0; i < len; i++) {
    out[i] = lanes_sampler_zzqhat(r, &r_head, &rem, ctx);
  }
}

void lanes_sampler_rqhat_1d(LANES_Rqhat *out, const size_t len,
                            aes256ctr_ctx *ctx) {
  size_t i, j;
  uint8_t r[AES256CTR_BLOCKBYTES];
  uint8_t *r_head;
  size_t rem = 0;
  for (i = 0; i < len; i++) {
    for (j = 0; j < LANES_DHAT; j++) {
      out[i].poly[j] = lanes_sampler_zzqhat(r, &r_head, &rem, ctx);
    }
  }
}

/* Adopted from poly_challenge in Dilithium */
void lanes_sampler_c(LANES_Rqhat_16 *out, aes256ctr_ctx *ctx) {
  uint8_t r[AES256CTR_BLOCKBYTES];
  uint8_t *r_head;
  size_t i, j, rem = 0;
  uint8_t x;
  uint64_t rr;

  for (i = 0; i < LANES_DHAT; i++) {
    out->poly[i] = 0;
  }

  aes256ctr_squeezeblocks(r, 1, ctx);
  rr = load_48(r);
  rem = AES256CTR_BLOCKBYTES - 6;
  r_head = r + 6;

  for (i = 0; i < LANES_DELTA; i++) {
    for (j = LANES_L - LANES_WTILDE; j < LANES_L; j++) {
      do {
        if (rem < 1) {
          aes256ctr_squeezeblocks(r, 1, ctx);
          rem = AES256CTR_BLOCKBYTES;
          r_head = r;
        }
        x = (*(r_head++)) & (LANES_L - 1);
        rem--;
      } while (x > j);
      out->poly[j * LANES_DELTA + i] = out->poly[x * LANES_DELTA + i];
      out->poly[x * LANES_DELTA + i] = 1 - 2 * (rr & 0x1);
      rr >>= 1;
    }
  }
}
