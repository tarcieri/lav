#ifndef _H_LAV
#define _H_LAV

#include "rounding.h"
#include "lanes_plus.h"

#define LAV_N 48
#define LAV_L 40

typedef struct
{
	R_PP pp_prime;
	LANES_PLUS_Rq_CRT A_crt[LAV_N][LAV_L];
} LAV_PP;
void lav_paramgen(LAV_PP *pp, aes256ctr_ctx *ctx);

typedef struct
{
	LANES_PLUS_Rq s[LAV_L];
} LAV_SK;
typedef struct
{
	LANES_PLUS_Rq t[LAV_N];
} LAV_PK;
void lav_keygen(LAV_PK *pk, LAV_SK *sk, const LAV_PP *pp, aes256ctr_ctx *ctx);

#endif
