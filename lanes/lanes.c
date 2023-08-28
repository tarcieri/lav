#include "lanes.h"
#include "lanes_sampler.h"
#include "gaussian_avx.h"
#include "lanes_mod.h"

void lanes_gen(LANES_Rq B0[][LANES_SECRET_DIM], LANES_Rq b[][LANES_SECRET_DIM], aes256ctr_ctx *ctx)
{
    size_t i, j, k;
    
    for (i = 0; i < LANES_LHAT; i++)
    {
		for (j = 0; j < LANES_LHAT; j++)
		{
			for (k = 0; k < LANES_DHAT; k++)
			{
				B0[i][j].poly[k] = 0;
			}
		}
		for (j = 0; j < LANES_DHAT; j += LANES_DELTA)
		{
			B0[i][i].poly[j] = lanes_plantard_factor;
		}
		lanes_sampler_rq_1d(B0[i] + LANES_LHAT, LANES_SECRET_DIM - LANES_LHAT, ctx);
	}

	for (i = 0; i < LANES_N + 3; i++)
	{
		for (j = 0; j < LANES_SECRET_DIM - LANES_NHAT; j++)
		{
			for (k = 0; k < LANES_DHAT; k++)
			{
				b[i][j].poly[k] = 0;
			}
		}
		for (j = 0; j < LANES_DHAT; j += LANES_DELTA)
		{
			b[i][LANES_LHAT + i].poly[j] = lanes_plantard_factor;
		}
		lanes_sampler_rq_1d(b[i] + LANES_SECRET_DIM - LANES_NHAT, LANES_NHAT, ctx);		
	}
}

void lanes_com(LANES_Rq *t0, LANES_Rq *t, LANES_Rq *r, const int64_t *m, const LANES_Rq B0[][LANES_SECRET_DIM], const LANES_Rq b[][LANES_SECRET_DIM], aes256ctr_ctx *ctx)
{
	size_t i, j;
	LANES_Rq r_ntt[LANES_SECRET_DIM];

	for (i = 0; i < LANES_SECRET_DIM; i++)
	{
		lanes_gaussian_sampler_s1(r[i].poly, LANES_DHAT, ctx);
		for (j = 0; j < LANES_DHAT; j++)
		{
			r_ntt[i].poly[j] = lanes_con_add(r[i].poly[j], lanes_q);
		}
		lanes_rq_ntt(r_ntt + i);
	}
	for (i = 0; i < LANES_LHAT; i++)
	{
		lanes_rq_inner_product_B0(t0 + i, B0[i], r_ntt, i);
	}
	for (i = 0; i < LANES_N; i++)
	{
		lanes_rq_inner_product_nomodq_b(t + i, b[i], r_ntt, i);
		for (j = 0; j < LANES_L; j++)
		{
			t[i].poly[j * LANES_DELTA] += lanes_modq_plantard_convert(lanes_con_add(m[i * LANES_L + j], lanes_q));
		}
		lanes_rq_modq(t + i);
	}
}

void lanes_prove(LANES_Rq *tN, LANES_Rq *w, LANES_Rq *alpha, int64_t *gamma, LANES_Rq *h, LANES_Rq *v, LANES_Rq *v_prime, LANES_Rq *c, LANES_Rq *z, const int64_t *m, const size_t m_alpha1, const size_t m_alpha2, const int64_t A[][LANES_AN], const size_t Am, const int64_t *u, const LANES_Rq B0[][LANES_SECRET_DIM], const LANES_Rq b[][LANES_SECRET_DIM], const LANES_Rq *t0, const LANES_Rq *t, const LANES_Rq *r, aes256ctr_ctx *ctx)
{
	LANES_Rq g;
	LANES_Rq r_ntt[LANES_SECRET_DIM];
	LANES_Rq y[LANES_SECRET_DIM];
	LANES_Rq b_y[LANES_N];
	LANES_Rq alpha_b_y[LANES_N];
	LANES_Rq alpha_b_y_2[LANES_N];
	LANES_Rq c_ntt;
	int64_t l_phi[LANES_AN];
	int64_t u_gamma;
	
	size_t i, j, k;
	LANES_Rq buf;
	
	g.poly[0] = 0;
	lanes_sampler_rq(g.poly + 1, LANES_DHAT - 1, ctx);
	lanes_rq_ntt(&g);

	for (i = 0; i < LANES_SECRET_DIM; i++)
	{
		for (j = 0; j < LANES_DHAT; j++)
		{
			r_ntt[i].poly[j] = lanes_con_add(r[i].poly[j], lanes_q);
		}
		lanes_rq_ntt(r_ntt + i);
	}

	lanes_rq_inner_product_nomodq_b(tN, b[LANES_N], r_ntt, LANES_N);
	lanes_rq_add(tN, tN, &g);

	for (i = 0; i < LANES_SECRET_DIM; i++)
	{
		lanes_gaussian_sampler_s2(y[i].poly, LANES_DHAT, ctx);
		for (j = 0; j < LANES_DHAT; j++)
		{
			y[i].poly[j] = lanes_con_add(y[i].poly[j], lanes_q);
		}
		lanes_rq_ntt(y + i);
	}

	for (i = 0; i < LANES_LHAT; i++)
	{
		lanes_rq_inner_product_B0(w + i, B0[i], y, i);
	}
	
	lanes_sampler_rq_1d(alpha, m_alpha2 - m_alpha1, ctx);

	lanes_rq_inner_product_nomodq_b(tN + 1, b[LANES_N + 1], r_ntt, LANES_N + 1);
	for (i = 0; i < LANES_N; i++)
	{
		lanes_rq_inner_product_b(b_y + i, b[i], y, i);
	}
	for (i = m_alpha1; i < m_alpha2; i++)
	{
		lanes_rq_mul(alpha_b_y + i, alpha + i - m_alpha1, b_y + i);
		lanes_rq_mul(alpha_b_y_2 + i, alpha_b_y + i, b_y + i);
		for (j = 0; j < LANES_L; j++)
		{
			int64_t x = 3 * m[i * LANES_L + j];
			for (k = 0; k < LANES_DELTA; k++)
			{
				tN[1].poly[j * LANES_DELTA + k] += 3 * lanes_q - x * alpha_b_y_2[i].poly[j * LANES_DELTA + k];
			}
		}
	}
	lanes_rq_inner_product_nomodq_b(&buf, b[LANES_N + 2], y, LANES_N + 2);
	lanes_rq_add(tN + 1, tN + 1, &buf);

	lanes_rq_inner_product_nomodq_b(tN + 2, b[LANES_N + 2], r_ntt, LANES_N + 2);
	for (i = m_alpha1; i < m_alpha2; i++)
	{
		for (j = 0; j < LANES_L; j++)
		{
			int64_t x = 3 * m[i * LANES_L + j] * m[i * LANES_L + j] - 1;
			for (k = 0; k < LANES_DELTA; k++)
			{
				tN[2].poly[j * LANES_DELTA + k] += lanes_q + x * alpha_b_y[i].poly[j * LANES_DELTA + k];
			}
		}
	}
	lanes_rq_modq(tN + 2);
	
	lanes_rq_inner_product_nomodq_b(v, b[LANES_N + 1], y, LANES_N + 1);
	for (i = m_alpha1; i < m_alpha2; i++)
	{
		lanes_rq_mul(&buf, alpha_b_y_2 + i, b_y + i);
		lanes_rq_add_nomodq(v, v, &buf);
	}
	lanes_rq_modq(v);

	lanes_sampler_c(c, ctx);
	for (i = 0; i < LANES_DHAT; i++)
	{
		c_ntt.poly[i] = lanes_con_add(c->poly[i], lanes_q);
	}
	lanes_rq_ntt(&c_ntt);

	for (i = 0; i < LANES_SECRET_DIM; i++)
	{
		lanes_rq_mul(&buf, &c_ntt, r_ntt + i);
		lanes_rq_add(z + i, y + i, &buf);
		lanes_rq_intt(z + i);
		for (j = 0; j < LANES_DHAT; j++)
		{
			z[i].poly[j] -= ((-(((uint64_t)1) ^ ((z[i].poly[j] - (lanes_q + 1) / 2) >> 63))) & lanes_q);
		}
	}

	lanes_sampler_rq(gamma, Am, ctx);

	for (i = 0; i < LANES_AN; i++)
	{
		l_phi[i] = lanes_modq_plantard(A[0][i], gamma[0]);
		for (j = 1; j < Am; j++)
		{
			l_phi[i] = lanes_modq(l_phi[i] + lanes_modq_plantard(A[j][i], gamma[j]));
		}
		l_phi[i] = lanes_modq_plantard_convert(LANES_L * l_phi[i]);
	}

	for (i = 0; i < LANES_DHAT; i++)
	{
		h->poly[i] = g.poly[i];
	}
	u_gamma = lanes_modq_plantard(u[0], gamma[0]);
	for (i = 1; i < Am; i++)
	{
		u_gamma = lanes_modq(u_gamma + lanes_modq_plantard(u[i], gamma[i]));
	}
	u_gamma = lanes_modq_plantard_convert(u_gamma);
	for (i = 0; i < LANES_L; i++)
	{
		int64_t x = lanes_modq_plantard(l_phi[i], lanes_modq_plantard_convert(lanes_con_add(m[i], lanes_q)));
		for (j = 1; j < LANES_N; j++)
		{
			x += lanes_modq_plantard(l_phi[j * LANES_L + i], lanes_modq_plantard_convert(lanes_con_add(m[j * LANES_L + i], lanes_q)));
		}
		h->poly[i * LANES_DELTA] = lanes_modq(h->poly[i * LANES_DELTA] + x + lanes_q - u_gamma);
	}

	lanes_rq_inner_product_nomodq_b(v_prime, b[LANES_N], y, LANES_N);
	for (i = 0; i < LANES_N; i++)
	{
		for (j = 0; j < LANES_L; j++)
		{
			for (k = 0; k < LANES_DELTA; k++)
			{
				v_prime->poly[j * LANES_DELTA + k] += lanes_modq_plantard(l_phi[i * LANES_L + j], b_y[i].poly[j * LANES_DELTA + k]);
			}
		}
	}
	lanes_rq_modq(v_prime);
}

static inline int check_rq_equal(const LANES_Rq *a, const LANES_Rq *b)
{
	size_t i;
	for (i = 0; i < LANES_DHAT; i++)
	{
		if (a->poly[i] != b->poly[i])
		{
			return 0;
		}
	}
	return 1;
}

static const uint64_t z_norm2_bound = 403616040;
int lanes_ver(const LANES_Rq *t0, const LANES_Rq *t, const LANES_Rq *tN, const LANES_Rq *w, const LANES_Rq *alpha, const int64_t *gamma, const LANES_Rq *h, const LANES_Rq *v, const size_t m_alpha1, const size_t m_alpha2, const LANES_Rq *v_prime, const LANES_Rq *c, const LANES_Rq *z, const int64_t A[][LANES_AN], const size_t Am, const int64_t *u, const LANES_Rq B0[][LANES_SECRET_DIM], const LANES_Rq b[][LANES_SECRET_DIM])
{
	LANES_Rq c_ntt;
	LANES_Rq B0z;
	LANES_Rq buf;
	LANES_Rq f, fc, f_sum;
	LANES_Rq h_intt;
	int64_t l_phi[LANES_AN];
	int64_t u_gamma;
	LANES_Rq tau;
	LANES_Rq v_prime_lhs, v_prime_rhs;
	LANES_Rq z_ntt[LANES_SECRET_DIM];

	size_t i, j, k;
	LANES_Rq b_z[LANES_N];
	
	int64_t z_norm2 = 0;	
	for (i = 0; i < LANES_SECRET_DIM; i++)
	{
		for (j = 0; j < LANES_DHAT; j++)
		{
			z_norm2 += z[i].poly[j] * z[i].poly[j];
		}
	}
	if (z_norm2 >= z_norm2_bound)
	{
		return 0;
	}

	for (i = 0; i < LANES_SECRET_DIM; i++)
	{	
		for (j = 0; j < LANES_DHAT; j++)
		{
			z_ntt[i].poly[j] = lanes_con_add(z[i].poly[j], lanes_q);
		}
		lanes_rq_ntt(z_ntt + i);
	}

	for (i = 0; i < LANES_DHAT; i++)
	{
		c_ntt.poly[i] = lanes_con_add(c->poly[i], lanes_q);
	}
	lanes_rq_ntt(&c_ntt);

	for (i = 0; i < LANES_LHAT; i++)
	{
		lanes_rq_inner_product_B0(&B0z, B0[i], z_ntt, i);
		lanes_rq_mul(&buf, &c_ntt, t0 + i);
		lanes_rq_add(&buf, w + i, &buf);
		if (!check_rq_equal(&B0z, &buf))
		{
			return 0;
		}
	}

	lanes_rq_inner_product_nomodq_b(&f, b[LANES_N + 2], z_ntt, LANES_N + 2);
	lanes_rq_mul(&buf, &c_ntt, tN + 2);
	lanes_rq_sub(&f, &f, &buf);
	lanes_rq_mul(&f_sum, &c_ntt, &f);
	for (i = 0; i < LANES_N; i++)
	{
		lanes_rq_inner_product_b(b_z + i, b[i], z_ntt, i);
	}
	for (i = m_alpha1; i < m_alpha2; i++)
	{
		lanes_rq_mul(&buf, &c_ntt, t + i);
		lanes_rq_sub(&f, b_z + i, &buf);
		lanes_rq_add(&fc, &f, &c_ntt);
		lanes_rq_mul(&buf, &f, &fc);
		lanes_rq_sub(&fc, &f, &c_ntt);
		lanes_rq_mul(&buf, &buf, &fc);
		lanes_rq_mul(&buf, alpha + i - m_alpha1, &buf);
		lanes_rq_add_nomodq(&f_sum, &buf, &f_sum);
	}
	lanes_rq_inner_product_nomodq_b(&f, b[LANES_N + 1], z_ntt, LANES_N + 1);
	lanes_rq_mul(&buf, &c_ntt, tN + 1);
	for (i = 0; i < LANES_DHAT; i++)
	{
		f_sum.poly[i] = lanes_modq(f_sum.poly[i] + f.poly[i] + lanes_q - buf.poly[i]);
	}
	if (!check_rq_equal(&f_sum, v))
	{
		return 0;
	}

	for (i = 0; i < LANES_DHAT; i++)
	{
		h_intt.poly[i] = h->poly[i];
	}
	lanes_rq_intt(&h_intt);
	if (h_intt.poly[0])
	{
		return 0;
	}
	
	for (i = 0; i < LANES_AN; i++)
	{
		l_phi[i] = lanes_modq_plantard(A[0][i], gamma[0]);
		for (j = 1; j < Am; j++)
		{
			l_phi[i] = lanes_modq(l_phi[i] + lanes_modq_plantard(A[j][i], gamma[j]));
		}
		l_phi[i] = lanes_modq_plantard_convert(LANES_L * l_phi[i]);
	}

	u_gamma = lanes_modq_plantard(u[0], gamma[0]);
	for (i = 1; i < Am; i++)
	{
		u_gamma = lanes_modq(u_gamma + lanes_modq_plantard(u[i], gamma[i]));
	}
	u_gamma = lanes_modq_plantard_convert(u_gamma);
	for (i = 0; i < LANES_DHAT; i++)
	{
		tau.poly[i] = 0;
	}
	for (i = 0; i < LANES_L; i++)
	{
		tau.poly[i * LANES_DELTA] = lanes_q - u_gamma;
	}
	for (i = 0; i < LANES_N; i++)
	{
		for (j = 0; j < LANES_L; j++)
		{
			for (k = 0; k < LANES_DELTA; k++)
			{
				tau.poly[j * LANES_DELTA + k] += lanes_modq_plantard(l_phi[i * LANES_L + j], t[i].poly[j * LANES_DELTA + k]);
			}
		}
	}
	
	for (i = 0; i < LANES_DHAT; i++)
	{
		v_prime_rhs.poly[i] = lanes_modq(tau.poly[i] + tN[0].poly[i] + lanes_q - h->poly[i]);
	}
	lanes_rq_mul(&v_prime_rhs, &c_ntt, &v_prime_rhs);
	lanes_rq_add(&v_prime_rhs, v_prime, &v_prime_rhs);
	lanes_rq_inner_product_nomodq_b(&v_prime_lhs, b[LANES_N], z_ntt, LANES_N);
	for (i = 0; i < LANES_N; i++)
	{
		for (j = 0; j < LANES_L; j++)
		{
			for (k = 0; k < LANES_DELTA; k++)
			{
				v_prime_lhs.poly[j * LANES_DELTA + k] += lanes_modq_plantard(l_phi[i * LANES_L + j], b_z[i].poly[j * LANES_DELTA + k]);
			}
		}
	}
	lanes_rq_modq(&v_prime_lhs);
	if (!check_rq_equal(&v_prime_lhs, &v_prime_rhs))
	{
		return 0;
	}
	
	return 1;
}
