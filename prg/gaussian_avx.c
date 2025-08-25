/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * Discrete Gaussian Sampler      *
 * ****************************** */

#include "gaussian_avx.h"
#include "basic.h"
#include <math.h>
#include <x86intrin.h>

#define CDT_ENTRY_SIZE 16
#define CDT_LOW_MASK 0x7fffffffffffffff
#define CDT_LENGTH 9 /* [0..tau*sigma]=[0..9] */

#define BERNOULLI_ENTRY_SIZE 9 /* 72bit randomness */

/* the closest integer k such that k*sigma_0=sigma */
#define BINARY_SAMPLER_K_S1 7
#define BINARY_SAMPLER_K_S2 308
#define BINARY_SAMPLER_K_PHIETA_M 1227652LL
#define BINARY_SAMPLER_K_PHIETA 258812LL

/* -1/k^2 */
#define BINARY_SAMPLER_K_S1_2_INV                                              \
  (-1.0 / (BINARY_SAMPLER_K_S1 * BINARY_SAMPLER_K_S1))
#define BINARY_SAMPLER_K_S2_2_INV                                              \
  (-1.0 / (BINARY_SAMPLER_K_S2 * BINARY_SAMPLER_K_S2))
#define BINARY_SAMPLER_K_PHIETA_M_2_INV                                        \
  (-1.0 / (BINARY_SAMPLER_K_PHIETA_M * BINARY_SAMPLER_K_PHIETA_M))
#define BINARY_SAMPLER_K_PHIETA_2_INV                                          \
  (-1.0 / (BINARY_SAMPLER_K_PHIETA * BINARY_SAMPLER_K_PHIETA))

#define EXP_MANTISSA_PRECISION 52
#define EXP_MANTISSA_MASK ((1LL << EXP_MANTISSA_PRECISION) - 1)
#define R_MANTISSA_PRECISION (EXP_MANTISSA_PRECISION + 1)
#define R_MANTISSA_MASK ((1LL << R_MANTISSA_PRECISION) - 1)
#define R_EXPONENT_L (8 * BERNOULLI_ENTRY_SIZE - R_MANTISSA_PRECISION)

#define DOUBLE_ONE (1023LL << 52)

#define UNIFORM_SIZE_S1 1
#define UNIFORM_REJ_S1 34
#define UNIFORM_SIZE_S2 3
#define UNIFORM_REJ_S2 17
#define UNIFORM_SIZE_PHIETA_M 5
#define UNIFORM_REJ_PHIETA_M 15
#define UNIFORM_SIZE_PHIETA 5
#define UNIFORM_REJ_PHIETA 15

#define BASE_TABLE_SIZE (4 * CDT_ENTRY_SIZE)
#define BERNOULLI_TABLE_SIZE (4 * BERNOULLI_ENTRY_SIZE)

/* CDT table */
static const __m256i V_CDT[][2] = {
    {{2200310400551559144, 2200310400551559144, 2200310400551559144,
      2200310400551559144},
     {3327841033070651387, 3327841033070651387, 3327841033070651387,
      3327841033070651387}},
    {{7912151619254726620, 7912151619254726620, 7912151619254726620,
      7912151619254726620},
     {380075531178589176, 380075531178589176, 380075531178589176,
      380075531178589176}},
    {{5167367257772081627, 5167367257772081627, 5167367257772081627,
      5167367257772081627},
     {11604843442081400, 11604843442081400, 11604843442081400,
      11604843442081400}},
    {{5081592746475748971, 5081592746475748971, 5081592746475748971,
      5081592746475748971},
     {90134450315532, 90134450315532, 90134450315532, 90134450315532}},
    {{6522074513864805092, 6522074513864805092, 6522074513864805092,
      6522074513864805092},
     {175786317361, 175786317361, 175786317361, 175786317361}},
    {{2579734681240182346, 2579734681240182346, 2579734681240182346,
      2579734681240182346},
     {85801740, 85801740, 85801740, 85801740}},
    {{8175784047440310133, 8175784047440310133, 8175784047440310133,
      8175784047440310133},
     {10472, 10472, 10472, 10472}},
    {{2947787991558061753, 2947787991558061753, 2947787991558061753,
      2947787991558061753},
     {0, 0, 0, 0}},
    {{22489665999543, 22489665999543, 22489665999543, 22489665999543},
     {0, 0, 0, 0}}};

static const __m256i V_CDT_LOW_MASK = {CDT_LOW_MASK, CDT_LOW_MASK, CDT_LOW_MASK,
                                       CDT_LOW_MASK};

static const __m256i V_K_S1 = {BINARY_SAMPLER_K_S1, BINARY_SAMPLER_K_S1,
                               BINARY_SAMPLER_K_S1, BINARY_SAMPLER_K_S1};
static const __m256i V_K_S2 = {BINARY_SAMPLER_K_S2, BINARY_SAMPLER_K_S2,
                               BINARY_SAMPLER_K_S2, BINARY_SAMPLER_K_S2};
static const __m256i V_K_PHIETA_M = {
    BINARY_SAMPLER_K_PHIETA_M, BINARY_SAMPLER_K_PHIETA_M,
    BINARY_SAMPLER_K_PHIETA_M, BINARY_SAMPLER_K_PHIETA_M};
static const __m256i V_K_PHIETA = {
    BINARY_SAMPLER_K_PHIETA, BINARY_SAMPLER_K_PHIETA, BINARY_SAMPLER_K_PHIETA,
    BINARY_SAMPLER_K_PHIETA};

/* coefficients of the exp evaluation polynomial */
static const __m256i EXP_COFF[] = {{0x3e833b70ffa2c5d4, 0x3e833b70ffa2c5d4,
                                    0x3e833b70ffa2c5d4, 0x3e833b70ffa2c5d4},
                                   {0x3eb4a480fda7e6e1, 0x3eb4a480fda7e6e1,
                                    0x3eb4a480fda7e6e1, 0x3eb4a480fda7e6e1},
                                   {0x3ef01b254493363f, 0x3ef01b254493363f,
                                    0x3ef01b254493363f, 0x3ef01b254493363f},
                                   {0x3f242e0e0aa273cc, 0x3f242e0e0aa273cc,
                                    0x3f242e0e0aa273cc, 0x3f242e0e0aa273cc},
                                   {0x3f55d8a2334ed31b, 0x3f55d8a2334ed31b,
                                    0x3f55d8a2334ed31b, 0x3f55d8a2334ed31b},
                                   {0x3f83b2aa56db0f1a, 0x3f83b2aa56db0f1a,
                                    0x3f83b2aa56db0f1a, 0x3f83b2aa56db0f1a},
                                   {0x3fac6b08e11fc57e, 0x3fac6b08e11fc57e,
                                    0x3fac6b08e11fc57e, 0x3fac6b08e11fc57e},
                                   {0x3fcebfbdff556072, 0x3fcebfbdff556072,
                                    0x3fcebfbdff556072, 0x3fcebfbdff556072},
                                   {0x3fe62e42fefa7fe6, 0x3fe62e42fefa7fe6,
                                    0x3fe62e42fefa7fe6, 0x3fe62e42fefa7fe6},
                                   {0x3ff0000000000000, 0x3ff0000000000000,
                                    0x3ff0000000000000, 0x3ff0000000000000}};

static const __m256d V_INT64_DOUBLE = {0x0010000000000000, 0x0010000000000000,
                                       0x0010000000000000, 0x0010000000000000};
static const __m256d V_DOUBLE_INT64 = {0x0018000000000000, 0x0018000000000000,
                                       0x0018000000000000, 0x0018000000000000};

static const __m256i V_EXP_MANTISSA_MASK = {
    EXP_MANTISSA_MASK, EXP_MANTISSA_MASK, EXP_MANTISSA_MASK, EXP_MANTISSA_MASK};
static const __m256i V_RES_MANTISSA = {
    1LL << EXP_MANTISSA_PRECISION, 1LL << EXP_MANTISSA_PRECISION,
    1LL << EXP_MANTISSA_PRECISION, 1LL << EXP_MANTISSA_PRECISION};
static const __m256i V_RES_EXPONENT = {
    R_EXPONENT_L - 1023 + 1, R_EXPONENT_L - 1023 + 1, R_EXPONENT_L - 1023 + 1,
    R_EXPONENT_L - 1023 + 1};
static const __m256i V_R_MANTISSA_MASK = {R_MANTISSA_MASK, R_MANTISSA_MASK,
                                          R_MANTISSA_MASK, R_MANTISSA_MASK};
static const __m256i V_1 = {1, 1, 1, 1};
static const __m256i V_DOUBLE_ONE = {DOUBLE_ONE, DOUBLE_ONE, DOUBLE_ONE,
                                     DOUBLE_ONE};

static const __m256d V_K_S1_2_INV = {
    BINARY_SAMPLER_K_S1_2_INV, BINARY_SAMPLER_K_S1_2_INV,
    BINARY_SAMPLER_K_S1_2_INV, BINARY_SAMPLER_K_S1_2_INV};
static const __m256d V_K_S2_2_INV = {
    BINARY_SAMPLER_K_S2_2_INV, BINARY_SAMPLER_K_S2_2_INV,
    BINARY_SAMPLER_K_S2_2_INV, BINARY_SAMPLER_K_S2_2_INV};
static const __m256d V_K_PHIETA_M_2_INV = {
    BINARY_SAMPLER_K_PHIETA_M_2_INV, BINARY_SAMPLER_K_PHIETA_M_2_INV,
    BINARY_SAMPLER_K_PHIETA_M_2_INV, BINARY_SAMPLER_K_PHIETA_M_2_INV};
static const __m256d V_K_PHIETA_2_INV = {
    BINARY_SAMPLER_K_PHIETA_2_INV, BINARY_SAMPLER_K_PHIETA_2_INV,
    BINARY_SAMPLER_K_PHIETA_2_INV, BINARY_SAMPLER_K_PHIETA_2_INV};

#define NBLOCKS_S1                                                             \
  ((2 * (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE) +                             \
    UNIFORM_REJ_S1 * UNIFORM_SIZE_S1 + AES256CTR_BLOCKBYTES) /                 \
   AES256CTR_BLOCKBYTES)
#define NBLOCKS_S2                                                             \
  ((2 * (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE) +                             \
    UNIFORM_REJ_S2 * UNIFORM_SIZE_S2 + AES256CTR_BLOCKBYTES) /                 \
   AES256CTR_BLOCKBYTES)
#define NBLOCKS_PHIETA_M                                                       \
  ((2 * (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE) +                             \
    UNIFORM_REJ_PHIETA_M * UNIFORM_SIZE_PHIETA_M + AES256CTR_BLOCKBYTES) /     \
   AES256CTR_BLOCKBYTES)
#define NBLOCKS_PHIETA                                                         \
  ((2 * (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE) +                             \
    UNIFORM_REJ_PHIETA * UNIFORM_SIZE_PHIETA + AES256CTR_BLOCKBYTES) /         \
   AES256CTR_BLOCKBYTES)

#define REJ_BERNOULLI_ENTRY_SIZE 8 /* 64bit randomness */
#define REJ_R_EXPONENT_L (8 * REJ_BERNOULLI_ENTRY_SIZE - R_MANTISSA_PRECISION)
#define NBLOCKS_REJ_BERNOULLI_ENTRY                                            \
  ((REJ_BERNOULLI_ENTRY_SIZE + AES256CTR_BLOCKBYTES - 1) / AES256CTR_BLOCKBYTES)

#define REJ_PHI 12
#define REJ_MU ((12.0 / REJ_PHI + 1.0 / (2.0 * REJ_PHI * REJ_PHI)) / M_LN2)

static const __m128d REJ_V_K_PHIETA_M_2_INV = {-BINARY_SAMPLER_K_PHIETA_M_2_INV,
                                               0};
static const __m128d REJ_V_K_PHIETA_2_INV = {-BINARY_SAMPLER_K_PHIETA_2_INV, 0};
static const __m128d REJ_V_MU = {REJ_MU, 0};

/* constant time CDT sampler */
static inline __m256i cdt_sampler(unsigned char *r) {
  __m256i x = _mm256_setzero_si256();
  __m256i r1, r2;
  __m256i r1_lt_cdt0, r2_lt_cdt1;
  __m256i r2_eq_cdt1;
  __m256i b;

  uint32_t i;

  r1 = _mm256_loadu_si256((__m256i *)r);
  r2 = _mm256_loadu_si256((__m256i *)(r + 32));

  r1 = _mm256_and_si256(r1, V_CDT_LOW_MASK);
  r2 = _mm256_and_si256(r2, V_CDT_LOW_MASK);

  for (i = 0; i < CDT_LENGTH; i++) {
    r1_lt_cdt0 = _mm256_sub_epi64(r1, V_CDT[i][0]);

    r2_lt_cdt1 = _mm256_sub_epi64(r2, V_CDT[i][1]);
    r2_eq_cdt1 = _mm256_cmpeq_epi64(r2, V_CDT[i][1]);

    b = _mm256_and_si256(r1_lt_cdt0, r2_eq_cdt1);
    b = _mm256_or_si256(b, r2_lt_cdt1);
    b = _mm256_srli_epi64(b, 63);

    x = _mm256_add_epi64(x, b);
  }

  return x;
}

/* constant time Bernoulli sampler
 * we directly compute exp(-x/(2*sigma_0^2)),
 * since sigma_0=sqrt(1/2ln2), exp(-x/(2*sigma_0^2))=2^(-x/k^2),
 * we use a polynomial to directly evaluate 2^(-x/k^2) */
static inline void bernoulli_sampler(uint64_t *b, __m256i x, unsigned char *r,
                                     const __m256d v_k_2_inv) {
  __m256d vx, vx_1, vx_2, vsum;
  __m256i vt, k, vres, vres_mantissa, vres_exponent, vr_mantissa, vr_exponent,
      vr_exponent2, vres_eq_1, vr_lt_vres_mantissa, vr_lt_vres_exponent;

  /* 2^x=2^(floor(x)+a)=2^(floor(x))*2^a, where a is in [0,1]
   * we only evaluate 2^a by using a polynomial */
  x = _mm256_or_si256(x, _mm256_castpd_si256(V_INT64_DOUBLE));
  vx = _mm256_sub_pd(_mm256_castsi256_pd(x), V_INT64_DOUBLE);
  vx = _mm256_mul_pd(vx, v_k_2_inv);

  vx_1 = _mm256_floor_pd(vx);
  vx_2 = _mm256_add_pd(vx_1, V_DOUBLE_INT64);
  vt = _mm256_sub_epi64(_mm256_castpd_si256(vx_2),
                        _mm256_castpd_si256(V_DOUBLE_INT64));
  vt = _mm256_slli_epi64(vt, 52);

  /* evaluate 2^a */
  vx_2 = _mm256_sub_pd(vx, vx_1);
  vsum = _mm256_fmadd_pd(_mm256_castsi256_pd(EXP_COFF[0]), vx_2,
                         _mm256_castsi256_pd(EXP_COFF[1]));
  vsum = _mm256_fmadd_pd(vsum, vx_2, _mm256_castsi256_pd(EXP_COFF[2]));
  vsum = _mm256_fmadd_pd(vsum, vx_2, _mm256_castsi256_pd(EXP_COFF[3]));
  vsum = _mm256_fmadd_pd(vsum, vx_2, _mm256_castsi256_pd(EXP_COFF[4]));
  vsum = _mm256_fmadd_pd(vsum, vx_2, _mm256_castsi256_pd(EXP_COFF[5]));
  vsum = _mm256_fmadd_pd(vsum, vx_2, _mm256_castsi256_pd(EXP_COFF[6]));
  vsum = _mm256_fmadd_pd(vsum, vx_2, _mm256_castsi256_pd(EXP_COFF[7]));
  vsum = _mm256_fmadd_pd(vsum, vx_2, _mm256_castsi256_pd(EXP_COFF[8]));
  vsum = _mm256_fmadd_pd(vsum, vx_2, _mm256_castsi256_pd(EXP_COFF[9]));

  /* combine to compute 2^x */
  vres = _mm256_add_epi64(vt, _mm256_castpd_si256(vsum));

  /* compute the Bernoulli value */
  vres_mantissa = _mm256_and_si256(vres, V_EXP_MANTISSA_MASK);
  vres_mantissa = _mm256_or_si256(vres_mantissa, V_RES_MANTISSA);

  vres_exponent = _mm256_srli_epi64(vres, EXP_MANTISSA_PRECISION);
  vres_exponent = _mm256_add_epi64(vres_exponent, V_RES_EXPONENT);
  vres_exponent = _mm256_sllv_epi64(V_1, vres_exponent);

  vr_mantissa = _mm256_loadu_si256((__m256i *)r);
  vr_exponent = _mm256_srli_epi64(vr_mantissa, R_MANTISSA_PRECISION);
  vr_mantissa = _mm256_and_si256(vr_mantissa, V_R_MANTISSA_MASK);
  vr_exponent2 = _mm256_set_epi64x(r[35], r[34], r[33], r[32]);
  vr_exponent2 = _mm256_slli_epi64(vr_exponent2, 64 - R_MANTISSA_PRECISION);
  vr_exponent = _mm256_or_si256(vr_exponent, vr_exponent2);

  /* (res == 1.0) || ((r_mantissa < res_mantissa) && (r_exponent < (1 <<
   * res_exponent))) */
  vres_eq_1 = _mm256_cmpeq_epi64(vres, V_DOUBLE_ONE);
  vr_lt_vres_mantissa = _mm256_sub_epi64(vr_mantissa, vres_mantissa);
  vr_lt_vres_exponent = _mm256_sub_epi64(vr_exponent, vres_exponent);

  k = _mm256_and_si256(vr_lt_vres_mantissa, vr_lt_vres_exponent);
  k = _mm256_or_si256(k, vres_eq_1);

  _mm256_store_si256((__m256i *)(b), k);
}

static const uint8_t uniform_sampler_s1_check = 252;
static inline uint16_t mod7(const uint16_t a) {
  uint16_t c = a * 9363;
  return (((c >> 8) + 1) * 7) >> 8;
}

/* make sure that Pr(rerun the PRG)<=2^(-128) */
static inline void uniform_sampler_s1(unsigned char *r, __m256i *y1,
                                      __m256i *y2) {
  uint64_t sample[8] __attribute__((aligned(32)));
  uint32_t i = 0, j = 0;
  uint64_t x;

  while (j < 8) {
    do { /* we ignore the low probability of rerunning the PRG */
      x = r[i++];
    } while (1 ^ (ct_lt(x, uniform_sampler_s1_check) >> 63));

    sample[j++] = mod7(x);
  }

  *y1 = _mm256_load_si256((__m256i *)(sample));
  *y2 = _mm256_load_si256((__m256i *)(sample + 4));
}

/* Barrett reduction
 * Input: x < 2^k
 * Output m = x % Q in [0, 2Q)
 *
 * b = floor(2^k/Q)
 * t = floor((x * b) / 2^k), where t is an estimation of x / Q
 * m = x - t * Q */
static inline uint64_t barrett(const uint64_t x, const uint64_t b,
                               const size_t shift, const uint64_t q) {
  return con_sub(x - ((x * b) >> shift) * q, q);
}

static const uint32_t uniform_sampler_s2_check = 16777068;
static inline uint16_t mod308(const uint32_t x) {
  return barrett(x, 54471, 24, 308);
}

static inline void uniform_sampler_s2(unsigned char *r, __m256i *y1,
                                      __m256i *y2) {
  uint64_t sample[8] __attribute__((aligned(32)));
  uint32_t i = 0, j = 0;
  uint64_t x;

  while (j < 8) {
    do { /* we ignore the low probability of rerunning the PRG */
      x = load_24(r);
      r += 3;
    } while (1 ^ (ct_lt(x, uniform_sampler_s2_check) >> 63));

    sample[j++] = mod308(x);
  }

  *y1 = _mm256_load_si256((__m256i *)(sample));
  *y2 = _mm256_load_si256((__m256i *)(sample + 4));
}

static const uint64_t uniform_sampler_phieta_m_check = 1099510911892ULL;
static inline uint32_t mod1227652(const uint64_t x) {
  return barrett(x, 895621, 40, 1227652);
}

static inline void uniform_sampler_phieta_m(unsigned char *r, __m256i *y1,
                                            __m256i *y2) {
  uint64_t sample[8] __attribute__((aligned(32)));
  uint32_t i = 0, j = 0;
  uint64_t x;

  while (j < 8) {
    do { /* we ignore the low probability of rerunning the PRG */
      x = load_40(r);
      r += 5;
    } while (1 ^ (ct_lt(x, uniform_sampler_phieta_m_check) >> 63));

    sample[j++] = mod1227652(x);
  }

  *y1 = _mm256_load_si256((__m256i *)(sample));
  *y2 = _mm256_load_si256((__m256i *)(sample + 4));
}

static const uint64_t uniform_sampler_phieta_check = 1099511537224ULL;
static inline uint32_t mod258812(const uint64_t x) {
  return barrett(x, 4248302, 40, 258812);
}

static inline void uniform_sampler_phieta(unsigned char *r, __m256i *y1,
                                          __m256i *y2) {
  uint64_t sample[8] __attribute__((aligned(32)));
  uint32_t i = 0, j = 0;
  uint64_t x;

  while (j < 8) {
    do { /* we ignore the low probability of rerunning the PRG */
      x = load_40(r);
      r += 5;
    } while (1 ^ (ct_lt(x, uniform_sampler_phieta_check) >> 63));

    sample[j++] = mod258812(x);
  }

  *y1 = _mm256_load_si256((__m256i *)(sample));
  *y2 = _mm256_load_si256((__m256i *)(sample + 4));
}

/* binary sampling algorithm
 * we compute 8 samples every time by using the AVX2,
 * then do the rejection */
void gaussian_sampler_s1(int16_t *sample, uint32_t slen, aes256ctr_ctx *ctx) {
  __m256i v_x, v_y1, v_y2, v_z, v_b_in;
  uint64_t z[8] __attribute__((aligned(32)));
  uint64_t b[8] __attribute__((aligned(32)));

  unsigned char r[NBLOCKS_S1 * AES256CTR_BLOCKBYTES]
      __attribute__((aligned(32)));
  unsigned char *r1;

  uint32_t i = 8, j = 0;
  uint64_t k;

  while (j < slen) {
    do {
      if (i == 8) {
        /* x<--D_sigma_0, y<--U([0,k-1]), z=kx+y */
        aes256ctr_squeezeblocks(r, NBLOCKS_S1, ctx);

        uniform_sampler_s1(r + 2 * (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE),
                           &v_y1, &v_y2);

        r1 = r;
        v_x = cdt_sampler(r1);
        v_x = _mm256_mul_epu32(v_x, V_K_S1);
        v_z = _mm256_add_epi64(v_x, v_y1);
        _mm256_store_si256((__m256i *)(z), v_z);
        /* b<--Bernoulli(exp(-y(y+2kx)/2sigma_0^2)) */
        v_b_in = _mm256_add_epi64(v_z, v_x);
        v_b_in = _mm256_mul_epu32(v_b_in, v_y1);
        bernoulli_sampler(b, v_b_in, r1 + BASE_TABLE_SIZE, V_K_S1_2_INV);

        r1 = r + (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE);
        v_x = cdt_sampler(r1);
        v_x = _mm256_mul_epu32(v_x, V_K_S1);
        v_z = _mm256_add_epi64(v_x, v_y2);
        _mm256_store_si256((__m256i *)(z + 4), v_z);
        /* b<--Bernoulli(exp(-y(y+2kx)/2sigma_0^2)) */
        v_b_in = _mm256_add_epi64(v_z, v_x);
        v_b_in = _mm256_mul_epu32(v_b_in, v_y2);
        bernoulli_sampler(b + 4, v_b_in, r1 + BASE_TABLE_SIZE, V_K_S1_2_INV);

        i = 0;
      }

      k = (r[2 * (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE) +
             UNIFORM_REJ_S1 * UNIFORM_SIZE_S1] >>
           i) &
          0x1;
      i++;
    } while (1 ^
             ((b[i - 1] & ((z[i - 1] | -z[i - 1]) | (k | -k))) >>
              63)); /* rejection condition: b=0 or ((b=1) && (z=0) && (k=0)) */

    sample[j++] =
        z[i - 1] * (1 ^ ((-k) & 0xfffffffffffffffe)); /* sample=z*(-1)^k */
  }
}

void gaussian_sampler_s2(int16_t *sample, uint32_t slen, aes256ctr_ctx *ctx) {
  __m256i v_x, v_y1, v_y2, v_z, v_b_in;
  uint64_t z[8] __attribute__((aligned(32)));
  uint64_t b[8] __attribute__((aligned(32)));

  unsigned char r[NBLOCKS_S2 * AES256CTR_BLOCKBYTES]
      __attribute__((aligned(32)));
  unsigned char *r1;

  uint32_t i = 8, j = 0;
  uint64_t k;

  while (j < slen) {
    do {
      if (i == 8) {
        /* x<--D_sigma_0, y<--U([0,k-1]), z=kx+y */
        aes256ctr_squeezeblocks(r, NBLOCKS_S2, ctx);

        uniform_sampler_s2(r + 2 * (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE),
                           &v_y1, &v_y2);

        r1 = r;
        v_x = cdt_sampler(r1);
        v_x = _mm256_mul_epu32(v_x, V_K_S2);
        v_z = _mm256_add_epi64(v_x, v_y1);
        _mm256_store_si256((__m256i *)(z), v_z);
        /* b<--Bernoulli(exp(-y(y+2kx)/2sigma_0^2)) */
        v_b_in = _mm256_add_epi64(v_z, v_x);
        v_b_in = _mm256_mul_epu32(v_b_in, v_y1);
        bernoulli_sampler(b, v_b_in, r1 + BASE_TABLE_SIZE, V_K_S2_2_INV);

        r1 = r + (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE);
        v_x = cdt_sampler(r1);
        v_x = _mm256_mul_epu32(v_x, V_K_S2);
        v_z = _mm256_add_epi64(v_x, v_y2);
        _mm256_store_si256((__m256i *)(z + 4), v_z);
        /* b<--Bernoulli(exp(-y(y+2kx)/2sigma_0^2)) */
        v_b_in = _mm256_add_epi64(v_z, v_x);
        v_b_in = _mm256_mul_epu32(v_b_in, v_y2);
        bernoulli_sampler(b + 4, v_b_in, r1 + BASE_TABLE_SIZE, V_K_S2_2_INV);

        i = 0;
      }

      k = (r[2 * (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE) +
             UNIFORM_REJ_S2 * UNIFORM_SIZE_S2] >>
           i) &
          0x1;
      i++;
    } while (1 ^
             ((b[i - 1] & ((z[i - 1] | -z[i - 1]) | (k | -k))) >>
              63)); /* rejection condition: b=0 or ((b=1) && (z=0) && (k=0)) */

    sample[j++] =
        z[i - 1] * (1 ^ ((-k) & 0xfffffffffffffffe)); /* sample=z*(-1)^k */
  }
}

void gaussian_sampler_phieta_m(int64_t *sample, uint32_t slen,
                               aes256ctr_ctx *ctx) {
  __m256i v_x, v_y1, v_y2, v_z, v_b_in;
  uint64_t z[8] __attribute__((aligned(32)));
  uint64_t b[8] __attribute__((aligned(32)));

  unsigned char r[NBLOCKS_PHIETA_M * AES256CTR_BLOCKBYTES]
      __attribute__((aligned(32)));
  unsigned char *r1;

  uint32_t i = 8, j = 0;
  uint64_t k;

  while (j < slen) {
    do {
      if (i == 8) {
        /* x<--D_sigma_0, y<--U([0,k-1]), z=kx+y */
        aes256ctr_squeezeblocks(r, NBLOCKS_PHIETA_M, ctx);

        uniform_sampler_phieta_m(
            r + 2 * (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE), &v_y1, &v_y2);

        r1 = r;
        v_x = cdt_sampler(r1);
        v_x = _mm256_mul_epu32(v_x, V_K_PHIETA_M);
        v_z = _mm256_add_epi64(v_x, v_y1);
        _mm256_store_si256((__m256i *)(z), v_z);
        /* b<--Bernoulli(exp(-y(y+2kx)/2sigma_0^2)) */
        v_b_in = _mm256_add_epi64(v_z, v_x);
        v_b_in = _mm256_mul_epu32(v_b_in, v_y1);
        bernoulli_sampler(b, v_b_in, r1 + BASE_TABLE_SIZE, V_K_PHIETA_M_2_INV);

        r1 = r + (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE);
        v_x = cdt_sampler(r1);
        v_x = _mm256_mul_epu32(v_x, V_K_PHIETA_M);
        v_z = _mm256_add_epi64(v_x, v_y2);
        _mm256_store_si256((__m256i *)(z + 4), v_z);
        /* b<--Bernoulli(exp(-y(y+2kx)/2sigma_0^2)) */
        v_b_in = _mm256_add_epi64(v_z, v_x);
        v_b_in = _mm256_mul_epu32(v_b_in, v_y2);
        bernoulli_sampler(b + 4, v_b_in, r1 + BASE_TABLE_SIZE,
                          V_K_PHIETA_M_2_INV);

        i = 0;
      }

      k = (r[2 * (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE) +
             UNIFORM_REJ_PHIETA_M * UNIFORM_SIZE_PHIETA_M] >>
           i) &
          0x1;
      i++;
    } while (1 ^
             ((b[i - 1] & ((z[i - 1] | -z[i - 1]) | (k | -k))) >>
              63)); /* rejection condition: b=0 or ((b=1) && (z=0) && (k=0)) */

    sample[j++] =
        z[i - 1] * (1 ^ ((-k) & 0xfffffffffffffffe)); /* sample=z*(-1)^k */
  }
}

void gaussian_sampler_phieta(int64_t *sample, uint32_t slen,
                             aes256ctr_ctx *ctx) {
  __m256i v_x, v_y1, v_y2, v_z, v_b_in;
  uint64_t z[8] __attribute__((aligned(32)));
  uint64_t b[8] __attribute__((aligned(32)));

  unsigned char r[NBLOCKS_PHIETA * AES256CTR_BLOCKBYTES]
      __attribute__((aligned(32)));
  unsigned char *r1;

  uint32_t i = 8, j = 0;
  uint64_t k;

  while (j < slen) {
    do {
      if (i == 8) {
        /* x<--D_sigma_0, y<--U([0,k-1]), z=kx+y */
        aes256ctr_squeezeblocks(r, NBLOCKS_PHIETA, ctx);

        uniform_sampler_phieta(r + 2 * (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE),
                               &v_y1, &v_y2);

        r1 = r;
        v_x = cdt_sampler(r1);
        v_x = _mm256_mul_epu32(v_x, V_K_PHIETA);
        v_z = _mm256_add_epi64(v_x, v_y1);
        _mm256_store_si256((__m256i *)(z), v_z);
        /* b<--Bernoulli(exp(-y(y+2kx)/2sigma_0^2)) */
        v_b_in = _mm256_add_epi64(v_z, v_x);
        v_b_in = _mm256_mul_epu32(v_b_in, v_y1);
        bernoulli_sampler(b, v_b_in, r1 + BASE_TABLE_SIZE, V_K_PHIETA_2_INV);

        r1 = r + (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE);
        v_x = cdt_sampler(r1);
        v_x = _mm256_mul_epu32(v_x, V_K_PHIETA);
        v_z = _mm256_add_epi64(v_x, v_y2);
        _mm256_store_si256((__m256i *)(z + 4), v_z);
        /* b<--Bernoulli(exp(-y(y+2kx)/2sigma_0^2)) */
        v_b_in = _mm256_add_epi64(v_z, v_x);
        v_b_in = _mm256_mul_epu32(v_b_in, v_y2);
        bernoulli_sampler(b + 4, v_b_in, r1 + BASE_TABLE_SIZE,
                          V_K_PHIETA_2_INV);

        i = 0;
      }

      k = (r[2 * (BASE_TABLE_SIZE + BERNOULLI_TABLE_SIZE) +
             UNIFORM_REJ_PHIETA * UNIFORM_SIZE_PHIETA] >>
           i) &
          0x1;
      i++;
    } while (1 ^
             ((b[i - 1] & ((z[i - 1] | -z[i - 1]) | (k | -k))) >>
              63)); /* rejection condition: b=0 or ((b=1) && (z=0) && (k=0)) */

    sample[j++] =
        z[i - 1] * (1 ^ ((-k) & 0xfffffffffffffffe)); /* sample=z*(-1)^k */
  }
}

/* Bernoulli sampler with bias exp((-2 * <z, c> + ||c||^2) / (2 * \sigma^2)) /
 * mu(\phi) in Rej */
static uint64_t rej_bernoulli_sampler(int64_t x, const unsigned char *r,
                                      const __m128d v_k_2_inv) {
  /* coefficients of the exp evaluation polynomial */
  static const uint64_t EXP_COFF[] = {0x3e833b70ffa2c5d4, 0x3eb4a480fda7e6e1,
                                      0x3ef01b254493363f, 0x3f242e0e0aa273cc,
                                      0x3f55d8a2334ed31b, 0x3f83b2aa56db0f1a,
                                      0x3fac6b08e11fc57e, 0x3fcebfbdff556072,
                                      0x3fe62e42fefa7fe6, 0x3ff0000000000000};

  __m128d vx, vx_1, vx_2, vsum;
  __m128i vt, vres;

  uint64_t res, res_mantissa, res_exponent;
  uint64_t r_mantissa, r_exponent;
  uint64_t r1;

  /* 2^x=2^(floor(x)+a)=2^(floor(x))*2^a, where a is in [0,1]
   * we only evaluate 2^a by using a polynomial */
  vx = _mm_cvtsi64_sd(_mm_setzero_pd(), x);
  vx = _mm_mul_sd(vx, v_k_2_inv);
  vx = _mm_sub_sd(vx, REJ_V_MU);

  vx_1 = _mm_floor_pd(vx);
  vt = _mm_cvtpd_epi32(vx_1);
  vt = _mm_slli_epi64(vt, 52);

  /* evaluate 2^a */
  vx_2 = _mm_sub_sd(vx, vx_1);
  vsum = _mm_add_sd(
      _mm_mul_sd(_mm_castsi128_pd(_mm_cvtsi64x_si128(EXP_COFF[0])), vx_2),
      _mm_castsi128_pd(_mm_cvtsi64x_si128(EXP_COFF[1])));
  vsum = _mm_add_sd(_mm_mul_sd(vsum, vx_2),
                    _mm_castsi128_pd(_mm_cvtsi64x_si128(EXP_COFF[2])));
  vsum = _mm_add_sd(_mm_mul_sd(vsum, vx_2),
                    _mm_castsi128_pd(_mm_cvtsi64x_si128(EXP_COFF[3])));
  vsum = _mm_add_sd(_mm_mul_sd(vsum, vx_2),
                    _mm_castsi128_pd(_mm_cvtsi64x_si128(EXP_COFF[4])));
  vsum = _mm_add_sd(_mm_mul_sd(vsum, vx_2),
                    _mm_castsi128_pd(_mm_cvtsi64x_si128(EXP_COFF[5])));
  vsum = _mm_add_sd(_mm_mul_sd(vsum, vx_2),
                    _mm_castsi128_pd(_mm_cvtsi64x_si128(EXP_COFF[6])));
  vsum = _mm_add_sd(_mm_mul_sd(vsum, vx_2),
                    _mm_castsi128_pd(_mm_cvtsi64x_si128(EXP_COFF[7])));
  vsum = _mm_add_sd(_mm_mul_sd(vsum, vx_2),
                    _mm_castsi128_pd(_mm_cvtsi64x_si128(EXP_COFF[8])));
  vsum = _mm_add_sd(_mm_mul_sd(vsum, vx_2),
                    _mm_castsi128_pd(_mm_cvtsi64x_si128(EXP_COFF[9])));

  /* combine to compute 2^x */
  vres = _mm_add_epi64(vt, _mm_castpd_si128(vsum));
  _mm_storel_epi64((__m128i *)(&res), vres);

  res_mantissa = (res & EXP_MANTISSA_MASK) | (1LL << EXP_MANTISSA_PRECISION);
  res_exponent = REJ_R_EXPONENT_L - 1023 + 1 + (res >> EXP_MANTISSA_PRECISION);

  r1 = *((uint64_t *)r);

  r_mantissa = r1 & R_MANTISSA_MASK;
  r_exponent = (r1 >> R_MANTISSA_PRECISION);

  /* ~((res == 1.0) || ((r_mantissa < res_mantissa) && (r_exponent < (1 <<
   * res_exponent)))) */
  return ((res - DOUBLE_ONE) | (DOUBLE_ONE - res)) &
         ((1LL << 63) ^
          ((r_mantissa - res_mantissa) & (r_exponent - (1LL << res_exponent))));
}

static uint64_t rej(const int64_t x, const __m128d v_k_2_inv,
                    aes256ctr_ctx *ctx) {
  unsigned char r[NBLOCKS_REJ_BERNOULLI_ENTRY * AES256CTR_BLOCKBYTES];

  aes256ctr_squeezeblocks(r, NBLOCKS_REJ_BERNOULLI_ENTRY, ctx);
  return rej_bernoulli_sampler(x, r, v_k_2_inv);
}

uint64_t rej_phieta_m(const int64_t x, aes256ctr_ctx *ctx) {
  return rej(x, REJ_V_K_PHIETA_M_2_INV, ctx);
}

uint64_t rej_phieta(const int64_t x, aes256ctr_ctx *ctx) {
  return rej(x, REJ_V_K_PHIETA_2_INV, ctx);
}
