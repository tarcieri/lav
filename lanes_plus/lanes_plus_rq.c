#include "lanes_plus_rq.h"
#include "lanes_plus_mod.h"

/* Multiplication over R_{q0,d} */
static void rq0_mul(int32_t *out, const int32_t *a, const int32_t *b) {
  int32_t c[LANES_PLUS_D * 2] = {0}, z[LANES_PLUS_D] = {0};
  int32_t a1[LANES_PLUS_D / 2], b1[LANES_PLUS_D / 2];
  size_t i, j;
  int32_t x;
  const uint32_t q0 = lanes_plus_q0 * 1889;

  /* Layer 1 Karatsuba+schoolbook multiplication */
  for (i = 0; i < LANES_PLUS_D / 2; i++) {
    a1[i] = a[i] - a[i + LANES_PLUS_D / 2];
    b1[i] = b[i + LANES_PLUS_D / 2] - b[i];
  }
  for (i = 0; i < LANES_PLUS_D / 2; i++) {
    for (j = 0; j < LANES_PLUS_D / 2; j++) {
      c[i + j] = c[i + j] + a[i] * b[j];
      c[i + j + LANES_PLUS_D] =
          c[i + j + LANES_PLUS_D] +
          a[i + LANES_PLUS_D / 2] * b[j + LANES_PLUS_D / 2];
      z[i + j] = z[i + j] + a1[i] * b1[j];
    }
  }
  for (i = 0; i < LANES_PLUS_D / 2; i++) {
    x = c[i + LANES_PLUS_D / 2] + c[i + LANES_PLUS_D];
    c[i + LANES_PLUS_D / 2] = x + c[i] + z[i];
    c[i + LANES_PLUS_D] =
        x + c[i + LANES_PLUS_D / 2 * 3] + z[i + LANES_PLUS_D / 2];
  }

  for (i = 0; i < LANES_PLUS_D; i++) {
    out[i] = lanes_plus_modq0(c[i] - c[i + LANES_PLUS_D] + q0);
  }
}

/* Multiplication over R_{p,d} */
static void rp_mul(int64_t *out, const int64_t *a, const int64_t *b) {
  int64_t c[LANES_PLUS_D * 2] = {0}, z[LANES_PLUS_D] = {0};
  int64_t a1[LANES_PLUS_D / 2], b1[LANES_PLUS_D / 2];
  size_t i, j;
  int64_t x;
  const uint64_t p0 = lanes_plus_p * 64;

  /* Layer 1 Karatsuba+schoolbook multiplication */
  for (i = 0; i < LANES_PLUS_D / 2; i++) {
    a1[i] = con_add(a[i] - a[i + LANES_PLUS_D / 2], lanes_plus_p);
    b1[i] = con_add(b[i + LANES_PLUS_D / 2] - b[i], lanes_plus_p);
  }
  for (i = 0; i < LANES_PLUS_D / 2; i++) {
    for (j = 0; j < LANES_PLUS_D / 2; j++) {
      c[i + j] = c[i + j] + lanes_plus_modp_plantard(a[i], b[j]);
      c[i + j + LANES_PLUS_D] =
          c[i + j + LANES_PLUS_D] +
          lanes_plus_modp_plantard(a[i + LANES_PLUS_D / 2],
                                   b[j + LANES_PLUS_D / 2]);
      z[i + j] = z[i + j] + lanes_plus_modp_plantard(a1[i], b1[j]);
    }
  }
  for (i = 0; i < LANES_PLUS_D / 2; i++) {
    x = c[i + LANES_PLUS_D / 2] + c[i + LANES_PLUS_D];
    c[i + LANES_PLUS_D / 2] = x + c[i] + z[i];
    c[i + LANES_PLUS_D] =
        x + c[i + LANES_PLUS_D / 2 * 3] + z[i + LANES_PLUS_D / 2];
  }

  for (i = 0; i < LANES_PLUS_D; i++) {
    out[i] = lanes_plus_modp(c[i] - c[i + LANES_PLUS_D] + p0);
  }
}

static const uint64_t inv_n = 17870283321658773263ULL;

static const uint64_t root[LANES_PLUS_D] = {0,
                                            2783139825253419406ULL,
                                            3911378489849582285ULL,
                                            13739625824342667076ULL,
                                            4994613084452191226ULL,
                                            16297715451121493485ULL,
                                            4051950905875537496ULL,
                                            4070360109897766091ULL,
                                            16360022090938337443ULL,
                                            1260801841781336139ULL,
                                            12347148887385238591ULL,
                                            10108794226251210854ULL,
                                            4446540784799406064ULL,
                                            2107078276361782921ULL,
                                            11253043720455412487ULL,
                                            10393881066195588874ULL,
                                            1753865598974529551ULL,
                                            8200875624690353608ULL,
                                            3075946716311312389ULL,
                                            7243959789694319171ULL,
                                            15736952046595310287ULL,
                                            11676164697241627020ULL,
                                            10221969561304064888ULL,
                                            17610057482526632308ULL,
                                            14775384477036034218ULL,
                                            11997607818876581650ULL,
                                            15850513722546204792ULL,
                                            1617940859020368167ULL,
                                            13340419621597671200ULL,
                                            14996773544331067353ULL,
                                            14483582337489380100ULL,
                                            14136608636715099242ULL};
static const uint64_t root_inv[LANES_PLUS_D] = {0,
                                                7983477412708759476ULL,
                                                4707118249366884541ULL,
                                                14535365583859969332ULL,
                                                14376383963811785526ULL,
                                                14394793167834014121ULL,
                                                2149028622588058132ULL,
                                                13452130989257360391ULL,
                                                8052863007513962743ULL,
                                                7193700353254139130ULL,
                                                16339665797347768696ULL,
                                                14000203288910145553ULL,
                                                8337949847458340763ULL,
                                                6099595186324313026ULL,
                                                17185942231928215478ULL,
                                                2086721982771214174ULL,
                                                4310135436994452375ULL,
                                                3963161736220171517ULL,
                                                3449970529378484264ULL,
                                                5106324452111880417ULL,
                                                16828803214689183450ULL,
                                                2596230351163346825ULL,
                                                6449136254832969967ULL,
                                                3671359596673517399ULL,
                                                836686591182919309ULL,
                                                8224774512405486729ULL,
                                                6770579376467924597ULL,
                                                2709792027114241330ULL,
                                                11202784284015232446ULL,
                                                15370797357398239228ULL,
                                                10245868449019198009ULL,
                                                16692878474735022066ULL};

/* Cooley-Tukey NTT */
void rp_ntt(int64_t *a) {
  uint64_t t = LANES_PLUS_D >> 1;
  uint64_t m, i, j;
  uint64_t j1, j2;

  uint64_t x, u;

  for (j = 0; j < t; j++) {
    x = a[j];
    u = lanes_plus_modp_plantard_const(a[j + t], root[1]);
    a[j] = con_sub(x + u, lanes_plus_p);
    a[j + t] = con_add(x - u, lanes_plus_p);
  }

  for (m = 2; m < (LANES_PLUS_D >> 1); m <<= 1) {
    t >>= 1;
    for (i = 0; i < m; i++) {
      j1 = (i * t) << 1;
      j2 = j1 + t - 1;

      for (j = j1; j <= j2; j++) {
        x = a[j];
        u = lanes_plus_modp_plantard_const(a[j + t], root[m + i]);
        a[j] = con_sub(x + u, lanes_plus_p);
        a[j + t] = con_add(x - u, lanes_plus_p);
      }
    }
  }

  for (i = 0; i < m; i++) {
    j = i << 1;

    x = a[j];
    u = lanes_plus_modp_plantard_const(a[j + 1], root[m + i]);
    a[j] = con_sub(x + u, lanes_plus_p);
    a[j + 1] = con_add(x - u, lanes_plus_p);
  }
}

/* Gentleman-Sande INTT */
void rp_intt(int64_t *a) {
  uint64_t t = 2;
  uint64_t m, i, j;
  uint64_t j1, j2;
  uint64_t h = LANES_PLUS_D >> 1;

  uint64_t x, y;

  for (i = 0; i < h; i++) {
    j = i << 1;

    x = con_sub(a[j] + a[j + 1], lanes_plus_p);
    y = con_add(a[j] - a[j + 1], lanes_plus_p);
    a[j] = x;
    a[j + 1] = lanes_plus_modp_plantard_const(y, root_inv[h + i]);
  }

  for (m = LANES_PLUS_D >> 1; m > 2; m >>= 1) {
    j1 = 0;
    h >>= 1;

    for (i = 0; i < h; i++) {
      j2 = j1 + t - 1;

      for (j = j1; j <= j2; j++) {
        x = con_sub(a[j] + a[j + t], lanes_plus_p);
        y = con_add(a[j] - a[j + t], lanes_plus_p);
        a[j] = x;
        a[j + t] = lanes_plus_modp_plantard_const(y, root_inv[h + i]);
      }
      j1 += t << 1;
    }
    t <<= 1;
  }

  for (j = 0; j < t; j++) {
    x = con_sub(a[j] + a[j + t], lanes_plus_p);
    y = con_add(a[j] - a[j + t], lanes_plus_p);
    a[j] = lanes_plus_modp_plantard_const(x, inv_n);
    a[j + t] = lanes_plus_modp_plantard_const(y, root_inv[1]);
  }
}

static void rp_pointwise_mul(int64_t *out, const int64_t *a, const int64_t *b) {
  size_t i;
  for (i = 0; i < LANES_PLUS_D; i++) {
    out[i] = lanes_plus_modp_plantard(a[i], b[i]);
  }
}

void lanes_plus_rq_crt_mul(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq_CRT *a,
                           const LANES_PLUS_Rq_CRT *b) {
  rq0_mul(out->poly_q0, a->poly_q0, b->poly_q0);
  rp_mul(out->poly_p, a->poly_p, b->poly_p);
}

void lanes_plus_rq_crt_mul_ntt(LANES_PLUS_Rq_CRT *out,
                               const LANES_PLUS_Rq_CRT *a,
                               const LANES_PLUS_Rq_CRT *b) {
  rq0_mul(out->poly_q0, a->poly_q0, b->poly_q0);
  rp_pointwise_mul(out->poly_p, a->poly_p, b->poly_p);
}

void lanes_plus_rq_crt_modq(LANES_PLUS_Rq_CRT *a) {
  size_t i;
  for (i = 0; i < LANES_PLUS_D; i++) {
    a->poly_q0[i] = lanes_plus_modq0(a->poly_q0[i]);
    a->poly_p[i] = lanes_plus_modp(a->poly_p[i]);
  }
}

void lanes_plus_rq_crt_add_nomodq(LANES_PLUS_Rq_CRT *out,
                                  const LANES_PLUS_Rq_CRT *a,
                                  const LANES_PLUS_Rq_CRT *b) {
  size_t i;
  for (i = 0; i < LANES_PLUS_D; i++) {
    out->poly_q0[i] = a->poly_q0[i] + b->poly_q0[i];
    out->poly_p[i] = a->poly_p[i] + b->poly_p[i];
  }
}

void lanes_plus_rq_crt_add(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq_CRT *a,
                           const LANES_PLUS_Rq_CRT *b) {
  lanes_plus_rq_crt_add_nomodq(out, a, b);
  lanes_plus_rq_crt_modq(out);
}

void lanes_plus_rq_crt_sub_nomodq(LANES_PLUS_Rq_CRT *out,
                                  const LANES_PLUS_Rq_CRT *a,
                                  const LANES_PLUS_Rq_CRT *b) {
  size_t i;
  for (i = 0; i < LANES_PLUS_D; i++) {
    out->poly_q0[i] = a->poly_q0[i] - b->poly_q0[i] + lanes_plus_q0;
    out->poly_p[i] = a->poly_p[i] - b->poly_p[i] + lanes_plus_p;
  }
}

void lanes_plus_rq_crt_sub(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq_CRT *a,
                           const LANES_PLUS_Rq_CRT *b) {
  lanes_plus_rq_crt_sub_nomodq(out, a, b);
  lanes_plus_rq_crt_modq(out);
}

void lanes_plus_rq_crt_inner_product_nomodq(LANES_PLUS_Rq_CRT *out,
                                            const LANES_PLUS_Rq_CRT *a,
                                            const LANES_PLUS_Rq_CRT *b,
                                            const size_t len) {
  size_t i;
  LANES_PLUS_Rq_CRT buf;

  lanes_plus_rq_crt_mul(out, a, b);
  for (i = 1; i < len; i++) {
    lanes_plus_rq_crt_mul(&buf, a + i, b + i);
    lanes_plus_rq_crt_add_nomodq(out, out, &buf);
  }
}

void lanes_plus_rq_crt_inner_product(LANES_PLUS_Rq_CRT *out,
                                     const LANES_PLUS_Rq_CRT *a,
                                     const LANES_PLUS_Rq_CRT *b,
                                     const size_t len) {
  lanes_plus_rq_crt_inner_product_nomodq(out, a, b, len);
  lanes_plus_rq_crt_modq(out);
}

void lanes_plus_rq_crt_inner_product_nomodq_ntt(LANES_PLUS_Rq_CRT *out,
                                                const LANES_PLUS_Rq_CRT *a,
                                                const LANES_PLUS_Rq_CRT *b,
                                                const size_t len) {
  size_t i;
  LANES_PLUS_Rq_CRT buf;

  lanes_plus_rq_crt_mul_ntt(out, a, b);
  for (i = 1; i < len; i++) {
    lanes_plus_rq_crt_mul_ntt(&buf, a + i, b + i);
    lanes_plus_rq_crt_add_nomodq(out, out, &buf);
  }
}

void lanes_plus_rq_crt_inner_product_ntt(LANES_PLUS_Rq_CRT *out,
                                         const LANES_PLUS_Rq_CRT *a,
                                         const LANES_PLUS_Rq_CRT *b,
                                         const size_t len) {
  lanes_plus_rq_crt_inner_product_nomodq_ntt(out, a, b, len);
  lanes_plus_rq_crt_modq(out);
}

void lanes_plus_rq_to_crt(LANES_PLUS_Rq_CRT *out, const LANES_PLUS_Rq *in) {
  size_t i;
  for (i = 0; i < LANES_PLUS_D; i++) {
    uint64_t x = con_add(in->poly[i], lanes_plus_q);
    out->poly_q0[i] = lanes_plus_modq0(x);
    out->poly_p[i] = lanes_plus_modp_then_convert(x);
  }
}

void lanes_plus_crt_to_rq(LANES_PLUS_Rq *out, const LANES_PLUS_Rq_CRT *in) {
  size_t i;
  for (i = 0; i < LANES_PLUS_D; i++) {
    out->poly[i] = lanes_plus_modq_crt_to_zz(in->poly_q0[i], in->poly_p[i]);
  }
}

void lanes_plus_crt_to_rounding(LANES_PLUS_Rq *out,
                                const LANES_PLUS_Rq_CRT *in) {
  size_t i;
  for (i = 0; i < LANES_PLUS_D; i++) {
    out->poly[i] =
        lanes_plus_modq_crt_to_rounding(in->poly_q0[i], in->poly_p[i]);
  }
}

void lanes_plus_rounding_mulq0_to_crt(LANES_PLUS_Rq_CRT *out,
                                      const LANES_PLUS_Rq *in) {
  size_t i;
  for (i = 0; i < LANES_PLUS_D; i++) {
    out->poly_q0[i] = 0;
    out->poly_p[i] = lanes_plus_modp_then_convert(lanes_plus_q0 * in->poly[i]);
  }
}

/* Multiplication over R_{d} */
void lanes_plus_r_mul(LANES_PLUS_Rq *out, const LANES_PLUS_Rq *a,
                      const LANES_PLUS_Rq *b) {
  int64_t c[LANES_PLUS_D * 2] = {0}, z[LANES_PLUS_D] = {0};
  int64_t a1[LANES_PLUS_D / 2], b1[LANES_PLUS_D / 2];
  size_t i, j;
  int64_t x;

  /* Layer 1 Karatsuba+schoolbook multiplication */
  for (i = 0; i < LANES_PLUS_D / 2; i++) {
    a1[i] = a->poly[i] - a->poly[i + LANES_PLUS_D / 2];
    b1[i] = b->poly[i + LANES_PLUS_D / 2] - b->poly[i];
  }
  for (i = 0; i < LANES_PLUS_D / 2; i++) {
    for (j = 0; j < LANES_PLUS_D / 2; j++) {
      c[i + j] = c[i + j] + a->poly[i] * b->poly[j];
      c[i + j + LANES_PLUS_D] =
          c[i + j + LANES_PLUS_D] +
          a->poly[i + LANES_PLUS_D / 2] * b->poly[j + LANES_PLUS_D / 2];
      z[i + j] = z[i + j] + a1[i] * b1[j];
    }
  }
  for (i = 0; i < LANES_PLUS_D / 2; i++) {
    x = c[i + LANES_PLUS_D / 2] + c[i + LANES_PLUS_D];
    c[i + LANES_PLUS_D / 2] = x + c[i] + z[i];
    c[i + LANES_PLUS_D] =
        x + c[i + LANES_PLUS_D / 2 * 3] + z[i + LANES_PLUS_D / 2];
  }

  for (i = 0; i < LANES_PLUS_D; i++) {
    out->poly[i] = c[i] - c[i + LANES_PLUS_D];
  }
}

void lanes_plus_r_add(LANES_PLUS_Rq *out, const LANES_PLUS_Rq *a,
                      const LANES_PLUS_Rq *b) {
  size_t i;
  for (i = 0; i < LANES_PLUS_D; i++) {
    out->poly[i] = a->poly[i] + b->poly[i];
  }
}
