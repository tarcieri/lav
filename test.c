#include "aes256ctr.h"
#include "cpucycles.h"
#include "lav.h"
#include "rng.h"
#include <stdio.h>

#define T 1000

int main(void) {
  uint8_t seed[32 * 3];
  unsigned char m[32];
  aes256ctr_ctx ctx_paramgen, ctx_keygen, ctx_eval;
  size_t iter;
  LAV_PP pp;
  LAV_PK pk;
  LAV_SK sk;
  LAV_VRF vrf;
  int res;
  long long cycle1, cycle2, cycle3, cycle4, cycle5;
  for (iter = 0; iter < T; iter++) {
    randombytes(seed, 32 * 3);
    aes256ctr_init(&ctx_paramgen, seed, 0);
    aes256ctr_init(&ctx_keygen, seed + 32, 0);
    aes256ctr_init(&ctx_eval, seed + 64, 0);
    randombytes(m, 32);

    cycle1 = cpucycles();
    lav_paramgen(&pp, &ctx_paramgen);
    cycle2 = cpucycles();
    lav_keygen(&pk, &sk, &pp, &ctx_keygen);
    cycle3 = cpucycles();
    lav_eval(&vrf, &pp, &pk, &sk, m, 32, &ctx_eval);
    cycle4 = cpucycles();
    res = lav_verify(&pp, &pk, m, 32, &vrf);
    cycle5 = cpucycles();
    printf("%lld,%lld,%lld,%lld,%d\n", cycle2 - cycle1, cycle3 - cycle2,
           cycle4 - cycle3, cycle5 - cycle4, res);
  }
  return 0;
}
