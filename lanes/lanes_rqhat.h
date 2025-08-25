/* Ring arithmetic used by [ENS20].
 * Parameters are set according to "Setting internal parameters for LANES" in
 * Sec. 6.5 of the LaV */

#ifndef _H_LANES_RQHAT
#define _H_LANES_RQHAT

#include <stddef.h>
#include <stdint.h>

static const uint64_t lanes_qhat = 67112897;
#define LANES_DHAT 128
#define LANES_L 32
static const size_t lanes_subring_size = LANES_DHAT / LANES_L;

typedef struct {
  int64_t poly[LANES_DHAT];
} LANES_Rqhat;

#define LANES_NHAT 6
#define LANES_LHAT 7
#define LANES_N 6

#define LANES_SECRET_DIM (LANES_NHAT + LANES_LHAT + LANES_N + 3)

#define LANES_WHAT 44
#define LANES_DELTA (LANES_DHAT / LANES_L)
#define LANES_WTILDE (LANES_WHAT / LANES_DELTA)

#define LANES_AN (LANES_N * LANES_L)

void lanes_rqhat_ntt(LANES_Rqhat *a);
void lanes_rqhat_intt(LANES_Rqhat *a);
void lanes_rqhat_mul(LANES_Rqhat *out, const LANES_Rqhat *a,
                     const LANES_Rqhat *b);
void lanes_rqhat_add_nomodqhat(LANES_Rqhat *out, const LANES_Rqhat *a,
                               const LANES_Rqhat *b);
void lanes_rqhat_sub_nomodqhat(LANES_Rqhat *out, const LANES_Rqhat *a,
                               const LANES_Rqhat *b);
void lanes_rqhat_modqhat(LANES_Rqhat *a);
void lanes_rqhat_add(LANES_Rqhat *out, const LANES_Rqhat *a,
                     const LANES_Rqhat *b);
void lanes_rqhat_sub(LANES_Rqhat *out, const LANES_Rqhat *a,
                     const LANES_Rqhat *b);
void lanes_rqhat_inner_product_nomodqhat_B0(LANES_Rqhat *out,
                                            const LANES_Rqhat *B0vec,
                                            const LANES_Rqhat *x,
                                            const size_t index);
void lanes_rqhat_inner_product_B0(LANES_Rqhat *out, const LANES_Rqhat *B0vec,
                                  const LANES_Rqhat *x, const size_t index);
void lanes_rqhat_inner_product_nomodqhat_b(LANES_Rqhat *out,
                                           const LANES_Rqhat *bvec,
                                           const LANES_Rqhat *x,
                                           const size_t index);
void lanes_rqhat_inner_product_b(LANES_Rqhat *out, const LANES_Rqhat *bvec,
                                 const LANES_Rqhat *x, const size_t index);

static inline int check_rqhat_equal(const LANES_Rqhat *a,
                                    const LANES_Rqhat *b) {
  size_t i;
  for (i = 0; i < LANES_DHAT; i++) {
    if (a->poly[i] != b->poly[i]) {
      return 0;
    }
  }
  return 1;
}

typedef struct {
  int16_t poly[LANES_DHAT];
} LANES_Rqhat_16;

void lanes_r_pspm(LANES_Rqhat_16 *u, const LANES_Rqhat_16 *c,
                  const LANES_Rqhat_16 *a);
void lanes_r_add(LANES_Rqhat_16 *out, const LANES_Rqhat_16 *a,
                 const LANES_Rqhat_16 *b);

#endif
