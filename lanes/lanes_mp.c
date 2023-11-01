#include "lanes_mp.h"
#include "lanes_sampler.h"
#include "lanes_mod.h"

void lanes_mp_prove(void *mp_out, const void *mp_in)
{
    LANES_MP_PROVE_IN *in = (LANES_MP_PROVE_IN *)mp_in;
    LANES_MP_PROOF *out = (LANES_MP_PROOF *)mp_out;

    LANES_Rqhat alpha_b_y[LANES_N];
    LANES_Rqhat alpha_b_y_2[LANES_N];
    LANES_Rqhat buf;

    size_t i, j, k;

    lanes_sampler_rqhat_1d(out->alpha, in->m_alpha2 - in->m_alpha1, in->ctx);

    lanes_rqhat_inner_product_nomodqhat_b(out->tN, in->b[LANES_N + 1], in->r_ntt, LANES_N + 1);
    for (i = in->m_alpha1; i < in->m_alpha2; i++)
    {
        lanes_rqhat_mul(alpha_b_y + i, out->alpha + i - in->m_alpha1, in->b_y + i);
        lanes_rqhat_mul(alpha_b_y_2 + i, alpha_b_y + i, in->b_y + i);
        for (j = 0; j < LANES_L; j++)
        {
            int64_t x = 3 * in->m[i * LANES_L + j];
            for (k = 0; k < LANES_DELTA; k++)
            {
                out->tN[0].poly[j * LANES_DELTA + k] += 3 * lanes_qhat - x * alpha_b_y_2[i].poly[j * LANES_DELTA + k];
            }
        }
    }
    lanes_rqhat_inner_product_nomodqhat_b(&buf, in->b[LANES_N + 2], in->y_ntt, LANES_N + 2);
    lanes_rqhat_add(out->tN, out->tN, &buf);

    lanes_rqhat_inner_product_nomodqhat_b(out->tN + 1, in->b[LANES_N + 2], in->r_ntt, LANES_N + 2);
    for (i = in->m_alpha1; i < in->m_alpha2; i++)
    {
        for (j = 0; j < LANES_L; j++)
        {
            int64_t x = 3 * in->m[i * LANES_L + j] * in->m[i * LANES_L + j] - 1;
            for (k = 0; k < LANES_DELTA; k++)
            {
                out->tN[1].poly[j * LANES_DELTA + k] += lanes_qhat + x * alpha_b_y[i].poly[j * LANES_DELTA + k];
            }
        }
    }
    lanes_rqhat_modqhat(out->tN + 1);

    lanes_rqhat_inner_product_nomodqhat_b(out->v, in->b[LANES_N + 1], in->y_ntt, LANES_N + 1);
    for (i = in->m_alpha1; i < in->m_alpha2; i++)
    {
        lanes_rqhat_mul(&buf, alpha_b_y_2 + i, in->b_y + i);
        lanes_rqhat_add_nomodqhat(out->v, out->v, &buf);
    }
    lanes_rqhat_modqhat(out->v);
}

int lanes_mp_ver(const void *mp)
{
    LANES_MP_VER *in = (LANES_MP_VER *)mp;

    LANES_Rqhat f, fc, f_sum;
    LANES_Rqhat buf;

    size_t i;

    lanes_rqhat_inner_product_nomodqhat_b(&f, in->b[LANES_N + 2], in->z_ntt, LANES_N + 2);
    lanes_rqhat_mul(&buf, in->c_ntt, in->tN + 1);
    lanes_rqhat_sub(&f, &f, &buf);
    lanes_rqhat_mul(&f_sum, in->c_ntt, &f);
    for (i = in->m_alpha1; i < in->m_alpha2; i++)
    {
        lanes_rqhat_mul(&buf, in->c_ntt, in->t + i);
        lanes_rqhat_sub(&f, in->b_z + i, &buf);
        lanes_rqhat_add(&fc, &f, in->c_ntt);
        lanes_rqhat_mul(&buf, &f, &fc);
        lanes_rqhat_sub(&fc, &f, in->c_ntt);
        lanes_rqhat_mul(&buf, &buf, &fc);
        lanes_rqhat_mul(&buf, in->alpha + i - in->m_alpha1, &buf);
        lanes_rqhat_add_nomodqhat(&f_sum, &buf, &f_sum);
    }
    lanes_rqhat_inner_product_nomodqhat_b(&f, in->b[LANES_N + 1], in->z_ntt, LANES_N + 1);
    lanes_rqhat_mul(&buf, in->c_ntt, in->tN);
    for (i = 0; i < LANES_DHAT; i++)
    {
        f_sum.poly[i] = lanes_modqhat(f_sum.poly[i] + f.poly[i] + lanes_qhat - buf.poly[i]);
    }
    if (!check_rqhat_equal(&f_sum, in->v))
    {
        return 0;
    }

    return 1;
}

