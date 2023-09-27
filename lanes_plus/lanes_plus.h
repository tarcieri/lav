#ifndef _H_LANES_PLUS
#define _H_LANES_PLUS

#include "lanes.h"
#include "aes256ctr.h"
#include "lanes_plus_rq.h"

typedef LANES_PP LANES_PLUS_PP;
void lanes_plus_gen(LANES_PLUS_PP *out, aes256ctr_ctx *ctx);

#define LANES_PLUS_L LANES_PLUS_D
#define LANES_PLUS_M 4

typedef LANES_COM LANES_PLUS_COM_PUB;
typedef struct
{
	LANES_Rqhat *lanes_r;
	LANES_PLUS_Rq *m;
	LANES_PLUS_Rq *r;
	int64_t *v;
	LANES_PLUS_Rq *u;
} LANES_PLUS_COM_SEC;
void lanes_plus_com(LANES_PLUS_COM_PUB *pub, LANES_PLUS_COM_SEC *sec, const LANES_PLUS_PP *pp, aes256ctr_ctx *ctx);

#endif
