#ifndef _H_LANES_PLUS_RQ
#define _H_LANES_PLUS_RQ

#include <stddef.h>
#include <stdint.h>

static const uint64_t lanes_plus_q0 = 61;
static const uint64_t lanes_plus_p = 2281701377;
static const uint64_t lanes_plus_q = lanes_plus_q0 * lanes_plus_p;

#define LANES_PLUS_D 32

typedef struct {
  int64_t poly[LANES_PLUS_D];
} LANES_PLUS_Rq;
typedef struct {
  int32_t poly_q0[LANES_PLUS_D];
  int64_t poly_p[LANES_PLUS_D];
} LANES_PLUS_Rq_CRT;

void lanes_plus_rq_crt_mul(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq_CRT *a,
                           const LANES_PLUS_Rq_CRT *b);
void lanes_plus_rq_crt_modq(LANES_PLUS_Rq_CRT *a);
void lanes_plus_rq_crt_add_nomodq(LANES_PLUS_Rq_CRT *out,
                                  const LANES_PLUS_Rq_CRT *a,
                                  const LANES_PLUS_Rq_CRT *b);
void lanes_plus_rq_crt_add(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq_CRT *a,
                           const LANES_PLUS_Rq_CRT *b);
void lanes_plus_rq_crt_sub_nomodq(LANES_PLUS_Rq_CRT *out,
                                  const LANES_PLUS_Rq_CRT *a,
                                  const LANES_PLUS_Rq_CRT *b);
void lanes_plus_rq_crt_sub(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq_CRT *a,
                           const LANES_PLUS_Rq_CRT *b);
void lanes_plus_rq_crt_inner_product_nomodq(LANES_PLUS_Rq_CRT *out,
                                            const LANES_PLUS_Rq_CRT *a,
                                            const LANES_PLUS_Rq_CRT *b,
                                            const size_t len);
void lanes_plus_rq_crt_inner_product(LANES_PLUS_Rq_CRT *out,
                                     const LANES_PLUS_Rq_CRT *a,
                                     const LANES_PLUS_Rq_CRT *b,
                                     const size_t len);
void lanes_plus_rq_to_crt(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq *in);
void lanes_plus_crt_to_rq(LANES_PLUS_Rq *out, const LANES_PLUS_Rq_CRT *in);
void lanes_plus_crt_to_rounding(LANES_PLUS_Rq *out,
                                const LANES_PLUS_Rq_CRT *in);
void lanes_plus_rounding_mulq0_to_crt(LANES_PLUS_Rq_CRT *out,
                                      const LANES_PLUS_Rq *in);

void lanes_plus_r_mul(LANES_PLUS_Rq *out, const LANES_PLUS_Rq *a,
                      const LANES_PLUS_Rq *b);
void lanes_plus_r_add(LANES_PLUS_Rq *out, const LANES_PLUS_Rq *a,
                      const LANES_PLUS_Rq *b);

void rp_ntt(int64_t *a);
void rp_intt(int64_t *a);
void lanes_plus_rq_crt_mul_ntt(LANES_PLUS_Rq_CRT *out,
                               const LANES_PLUS_Rq_CRT *a,
                               const LANES_PLUS_Rq_CRT *b);
void lanes_plus_rq_crt_inner_product_nomodq_ntt(LANES_PLUS_Rq_CRT *out,
                                                const LANES_PLUS_Rq_CRT *a,
                                                const LANES_PLUS_Rq_CRT *b,
                                                const size_t len);
void lanes_plus_rq_crt_inner_product_ntt(LANES_PLUS_Rq_CRT *out,
                                         const LANES_PLUS_Rq_CRT *a,
                                         const LANES_PLUS_Rq_CRT *b,
                                         const size_t len);

#endif
