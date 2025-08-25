#ifndef _H_LAV
#define _H_LAV

#include "lanes_plus.h"
#include "rounding.h"

#define LAV_N 48
#define LAV_L 40

typedef struct {
  R_PP pp_prime;
  LANES_PLUS_Rq_CRT A_crt[LAV_N][LAV_L];
} LAV_PP;
void lav_paramgen(LAV_PP *pp, aes256ctr_ctx *ctx);

typedef struct {
  LANES_PLUS_Rq s[LAV_L];
} LAV_SK;
typedef struct {
  LANES_PLUS_Rq t[LAV_N];
} LAV_PK;
void lav_keygen(LAV_PK *pk, LAV_SK *sk, const LAV_PP *pp, aes256ctr_ctx *ctx);

static const size_t lav_k = 26;
static const uint64_t lav_2k = 1 << lav_k;

typedef struct {
  LANES_PLUS_Rq v;
  R_PROOF sigma;
} LAV_VRF;
void lav_eval(LAV_VRF *out, const LAV_PP *pp, const LAV_PK *pk,
              const LAV_SK *sk, const unsigned char *m, const size_t mlen,
              aes256ctr_ctx *ctx);
int lav_verify(const LAV_PP *pp, const LAV_PK *pk, const unsigned char *m,
               const size_t mlen, const LAV_VRF *in);

#endif
