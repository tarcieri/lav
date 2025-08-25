/* The LANES implements a variant of the algorithms in Fig.3 and Fig.4 of
 * [ENS20].
 *
 * Differences between this implementation and [ENS20]:
 * 1. This implementation does not support the automorphism (i.e. k can only be
 * 1).
 * 2. This implementation adopts the approach of [KLSS23].
 * 3. This implementation supports the proof of only part of the message being
 * ternary (required by LANES+). */

#ifndef _H_LANES
#define _H_LANES

#include "aes256ctr.h"
#include "lanes_rqhat.h"

/* LANES_PP := (B_0, b_1, ..., b_{N+3}) */
typedef struct {
  LANES_Rqhat B0[LANES_LHAT][LANES_SECRET_DIM];
  LANES_Rqhat b[LANES_N + 3][LANES_SECRET_DIM];
} LANES_PP;

/* LANES.Gen
 *
 * Input:
 * ctx: PRG
 *
 * Output:
 * out: LANES_PP */
void lanes_gen(LANES_PP *out, aes256ctr_ctx *ctx);

/* LANES_COM_PUB := (t_0, t_j) */
typedef struct {
  LANES_Rqhat t0[LANES_LHAT];
  LANES_Rqhat t[LANES_N];
} LANES_COM_PUB;

/* LANES_COM_SEC := r */
typedef struct {
  LANES_Rqhat_16 r[LANES_SECRET_DIM];
} LANES_COM_SEC;

/* LANES.Com
 *
 * Input:
 * pp: LANES_PP
 * m: the message
 * ctx: PRG
 *
 * Output:
 * pub: LANES_COM_PUB
 * sec: LANES_COM_SEC */
void lanes_com(LANES_COM_PUB *pub, LANES_COM_SEC *sec, const LANES_PP *pp,
               const int64_t *m, aes256ctr_ctx *ctx);

/* LANES_ULP := (A, u)
 * Am is the number of rows m of A */
typedef struct {
  const int64_t (*A)[LANES_AN];
  const size_t Am;
  const int64_t *u;
} LANES_ULP;

/* LANES_PROOF := (t_{N+1}, t_{N+2}, t_{N+3}, w_0, alpha_0, ..., alpha_N,
 * gamma_0, h, v, v'_0, c, z_0) */
typedef struct {
  LANES_Rqhat tN[3];
  LANES_Rqhat w[LANES_LHAT];
  LANES_Rqhat alpha[LANES_N];
  int64_t *gamma;
  LANES_Rqhat h;
  LANES_Rqhat v;
  LANES_Rqhat v_prime;
  LANES_Rqhat_16 c;
  LANES_Rqhat_16 z[LANES_SECRET_DIM];
} LANES_PROOF;

/* LANES.Prove
 *
 * Input:
 * pp: LANES_PP
 * lanes_mp_prove: the linear proof algorithm
 * ulp: LANES_ULP
 * com_sec: LANES_COM_SEC
 * m: the message
 * m_alpha1, m_alpha2: the (m_alpha1)-th,...,(m_alpha2-1)-th NTT slots in the
 * message are ternary ctx: PRG
 *
 * Output:
 * out: LANES_PROOF */
void lanes_prove(LANES_PROOF *out, const LANES_PP *pp,
                 const void (*lanes_mp_prove)(void *, const void *),
                 const LANES_ULP *ulp, const LANES_COM_SEC *com_sec,
                 const int64_t *m, const size_t m_alpha1, const size_t m_alpha2,
                 aes256ctr_ctx *ctx);

/* LANES.Ver
 *
 * Input:
 * pp: LANES_PP
 * lanes_mp_ver: the verification algorithm of the linear proof
 * ulp: LANES_ULP
 * com_pub: LANES_COM_PUB
 * pi: LANES_PROOF
 * m_alpha1, m_alpha2: the (m_alpha1)-th,...,(m_alpha2-1)-th NTT slots in the
 * message are ternary
 *
 * Return: 0/1 */
int lanes_ver(const LANES_PP *pp, const int (*lanes_mp_ver)(const void *),
              const LANES_ULP *ulp, const LANES_COM_PUB *com_pub,
              const LANES_PROOF *pi, const size_t m_alpha1,
              const size_t m_alpha2);

#endif
