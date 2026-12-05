/* make kat && ./kat [--full]
 * Seeds and messages are hex. Each AES-256-CTR nonce is zero. --full includes
 * the keys and proof as signed decimal coefficients in array order. */
#include "lav.h"
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define COUNT(a) (sizeof(a) / sizeof((a)[0]))

/* Both the 16-bit and 64-bit polynomial types have a poly[] member. */
#define PRINT_POLYS(name, polys, rows) do {                            \
  printf("%s =", name);                                                \
  for (size_t i = 0; i < (rows); ++i)                                 \
    for (size_t j = 0; j < COUNT((polys)[i].poly); ++j)               \
      printf(" %" PRId64, (int64_t)(polys)[i].poly[j]);                \
  putchar('\n');                                                       \
} while (0)

static void print_hex(const char *name, const uint8_t *bytes, size_t len) {
  printf("%s =%s", name, len ? " " : "");
  for (size_t i = 0; i < len; ++i)
    printf("%02x", (unsigned)bytes[i]);
  putchar('\n');
}

static void seed_rng(aes256ctr_ctx *ctx, const char *name, uint8_t first) {
  uint8_t seed[32];
  for (size_t i = 0; i < sizeof(seed); ++i)
    seed[i] = first + i;
  print_hex(name, seed, sizeof(seed));
  aes256ctr_init(ctx, seed, 0);
}

static void print_proof(const R_PROOF *sigma) {
  const LANES_PROOF *p = &sigma->pi.lanes_proof;
  PRINT_POLYS("sigma.t.t0", sigma->t.t0, LANES_LHAT);
  PRINT_POLYS("sigma.t.t", sigma->t.t, LANES_N);
  PRINT_POLYS("sigma.pi.c", &sigma->pi.c, 1);
  PRINT_POLYS("sigma.pi.z", sigma->pi.z, LAV_L);
  PRINT_POLYS("sigma.pi.f", &sigma->pi.f, 1);
  PRINT_POLYS("sigma.pi.lanes_proof.tN", p->tN, COUNT(p->tN));
  PRINT_POLYS("sigma.pi.lanes_proof.w", p->w, COUNT(p->w));
  /* lanes_plus_prove asks lanes_mp_prove to sample four alpha polynomials. */
  PRINT_POLYS("sigma.pi.lanes_proof.alpha", p->alpha, 4);
  fputs("sigma.pi.lanes_proof.gamma =", stdout);
  for (size_t i = 0; i < 2 * LANES_PLUS_D; ++i)
    printf(" %" PRId64, p->gamma[i]);
  putchar('\n');
  PRINT_POLYS("sigma.pi.lanes_proof.h", &p->h, 1);
  PRINT_POLYS("sigma.pi.lanes_proof.v", &p->v, 1);
  PRINT_POLYS("sigma.pi.lanes_proof.v_prime", &p->v_prime, 1);
  PRINT_POLYS("sigma.pi.lanes_proof.c", &p->c, 1);
  PRINT_POLYS("sigma.pi.lanes_proof.z", p->z, COUNT(p->z));
}

int main(int argc, char **argv) {
  static const struct {
    uint8_t param, key, eval;
    size_t mlen;
  } cases[] = {
      {0x00, 0x20, 0x40, 32},
      {0x00, 0x20, 0x80, 32}, /* Same key and message, fresh proof coins. */
      {0x80, 0xa0, 0xc0, 0},  /* New parameters and key, empty message. */
  };
  int full = argc == 2 && strcmp(argv[1], "--full") == 0;
  if (argc != 1 && !full) {
    fprintf(stderr, "Usage: %s [--full]\n", argv[0]);
    return EXIT_FAILURE;
  }
  for (size_t n = 0; n < COUNT(cases); ++n) {
    static LAV_PP pp;
    LAV_PK pk;
    LAV_SK sk;
    LAV_VRF out = {0};
    aes256ctr_ctx rng;
    uint8_t msg[33] = {0}; /* One trailing zero for the negative test. */
    size_t mlen = cases[n].mlen;
    for (size_t i = 0; i < mlen; ++i)
      msg[i] = 0x60 + i;

    printf("%scount = %zu\n", n ? "\n" : "", n);
    seed_rng(&rng, "param_seed", cases[n].param);
    lav_paramgen(&pp, &rng);
    seed_rng(&rng, "key_seed", cases[n].key);
    lav_keygen(&pk, &sk, &pp, &rng);
    seed_rng(&rng, "eval_seed", cases[n].eval);
    print_hex("msg", msg, mlen);
    lav_eval(&out, &pp, &pk, &sk, msg, mlen, &rng);
    PRINT_POLYS("v", &out.v, 1);
    if (full) {
      PRINT_POLYS("pk.t", pk.t, LAV_N);
      PRINT_POLYS("sk.s", sk.s, LAV_L);
      print_proof(&out.sigma);
    }
    int valid = lav_verify(&pp, &pk, msg, mlen, &out);
    int appended = lav_verify(&pp, &pk, msg, mlen + 1, &out);
    out.v.poly[0] ^= 1;
    int flipped = lav_verify(&pp, &pk, msg, mlen, &out);
    printf("verify = %d\nverify_msg_plus_00 = %d\nverify_v0_xor_1 = %d\n",
           valid, appended, flipped);
    free(out.sigma.pi.lanes_proof.gamma);
    free(out.sigma.pi.z);
    if (valid != 1 || appended != 0 || flipped != 0)
      return EXIT_FAILURE;
  }
  return fflush(stdout) == EOF || ferror(stdout);
}
