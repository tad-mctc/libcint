/*
 * Copyright (C) 2013  Qiming Sun <osirpt.sun@gmail.com>
 *
 */

#include <string.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>
#include "cint_bas.h"
#include "misc.h"
#include "g1e.h"
#include "rys_roots.h"


void CINTinit_int1e_EnvVars(CINTEnvVars *envs, FINT *ng, FINT *shls,
                           FINT *atm, FINT natm,
                           FINT *bas, FINT nbas, double *env)
{
        envs->natm = natm;
        envs->nbas = nbas;
        envs->atm = atm;
        envs->bas = bas;
        envs->env = env;
        envs->shls = shls;

        const FINT i_sh = shls[0];
        const FINT j_sh = shls[1];
        envs->i_l = bas(ANG_OF, i_sh);
        envs->j_l = bas(ANG_OF, j_sh);
        envs->x_ctr[0] = bas(NCTR_OF, i_sh);
        envs->x_ctr[1] = bas(NCTR_OF, j_sh);
        envs->nfi = (envs->i_l+1)*(envs->i_l+2)/2;
        envs->nfj = (envs->j_l+1)*(envs->j_l+2)/2;
        envs->nf = envs->nfi * envs->nfj;
        envs->common_factor = 1;
        if (env[PTR_EXPCUTOFF] == 0) {
                envs->expcutoff = EXPCUTOFF;
        } else {
                envs->expcutoff = MAX(MIN_EXPCUTOFF, env[PTR_EXPCUTOFF]);
        }

        envs->li_ceil = envs->i_l + ng[IINC];
        envs->lj_ceil = envs->j_l + ng[JINC];
        envs->ri = env + atm(PTR_COORD, bas(ATOM_OF, i_sh));
        envs->rj = env + atm(PTR_COORD, bas(ATOM_OF, j_sh));

        envs->gbits = ng[GSHIFT];
        envs->ncomp_e1 = ng[POS_E1];
        envs->ncomp_tensor = ng[TENSOR];
        if (ng[SLOT_RYS_ROOTS] > 0) {
                envs->nrys_roots = ng[SLOT_RYS_ROOTS];
        } else {
                envs->nrys_roots = (envs->li_ceil + envs->lj_ceil)/2 + 1;
        }

        FINT dli, dlj;
        FINT ibase = envs->li_ceil > envs->lj_ceil;
        if (ibase) {
                dli = envs->li_ceil + envs->lj_ceil + 1;
                dlj = envs->lj_ceil + 1;
                envs->rirj[0] = envs->ri[0] - envs->rj[0];
                envs->rirj[1] = envs->ri[1] - envs->rj[1];
                envs->rirj[2] = envs->ri[2] - envs->rj[2];
        } else {
                dli = envs->li_ceil + 1;
                dlj = envs->li_ceil + envs->lj_ceil + 1;
                envs->rirj[0] = envs->rj[0] - envs->ri[0];
                envs->rirj[1] = envs->rj[1] - envs->ri[1];
                envs->rirj[2] = envs->rj[2] - envs->ri[2];
        }
        envs->g_stride_i = envs->nrys_roots;
        envs->g_stride_j = envs->nrys_roots * dli;
        envs->g_size     = envs->nrys_roots * dli * dlj;
        envs->g_stride_k = envs->g_size;
        envs->g_stride_l = envs->g_size;

        assert(i_sh < SHLS_MAX);
        assert(j_sh < SHLS_MAX);
        assert(envs->i_l < ANG_MAX);
        assert(envs->j_l < ANG_MAX);
        assert(bas(ATOM_OF,i_sh) >= 0);
        assert(bas(ATOM_OF,j_sh) >= 0);
        assert(bas(ATOM_OF,i_sh) < natm);
        assert(bas(ATOM_OF,j_sh) < natm);
        assert(envs->nrys_roots < MXRYSROOTS);
}

void CINTinit_int1e_ipk_ti_EnvVars(CINTEnvVars *envs, FINT *ng, FINT *shls,
                                   FINT *atm, FINT natm,
                                   FINT *bas, FINT nbas, double *env)
{
        CINTinit_int1e_EnvVars(envs, ng, shls, atm, natm, bas, nbas, env);
        const FINT order = ng[IINC];
        const FINT j_inc = ng[JINC];
        const FINT dli = envs->i_l + order + 1;
        const FINT dlj = envs->j_l + j_inc + order + 1;
        envs->g_stride_i = envs->nrys_roots;
        envs->g_stride_j = envs->nrys_roots * dli;
        envs->g_size     = envs->nrys_roots * dli * dlj;
        envs->g_stride_k = envs->g_size;
        envs->g_stride_l = envs->g_size;
}

void CINTg1e_index_xyz(FINT *idx, CINTEnvVars *envs)
{
        const FINT i_l = envs->i_l;
        const FINT j_l = envs->j_l;
        const FINT nfi = envs->nfi;
        const FINT nfj = envs->nfj;
        const FINT di = envs->g_stride_i;
        const FINT dj = envs->g_stride_j;
        FINT i, j, n;
        FINT ofx, ofjx;
        FINT ofy, ofjy;
        FINT ofz, ofjz;
        FINT i_nx[CART_MAX], i_ny[CART_MAX], i_nz[CART_MAX];
        FINT j_nx[CART_MAX], j_ny[CART_MAX], j_nz[CART_MAX];

        CINTcart_comp(i_nx, i_ny, i_nz, i_l);
        CINTcart_comp(j_nx, j_ny, j_nz, j_l);

        ofx = 0;
        ofy = envs->g_size;
        ofz = envs->g_size * 2;
        n = 0;
        for (j = 0; j < nfj; j++) {
                ofjx = ofx + dj * j_nx[j];
                ofjy = ofy + dj * j_ny[j];
                ofjz = ofz + dj * j_nz[j];
                for (i = 0; i < nfi; i++) {
                        idx[n+0] = ofjx + di * i_nx[i];
                        idx[n+1] = ofjy + di * i_ny[i];
                        idx[n+2] = ofjz + di * i_nz[i];
                        n += 3;
                }
        }
}


static void g1e_ovlp_2dvrr(double *g, CINTEnvVars *envs, FINT li_max, FINT lj_max)
{
        double *gx = g;
        double *gy = g + envs->g_size;
        double *gz = g + envs->g_size * 2;
        const double ai = envs->ai[0];
        const double aj = envs->aj[0];
        const double aij = ai + aj;

        gx[0] = 1.0;
        gy[0] = 1.0;
        gz[0] = envs->fac[0] * SQRTPI*M_PI / (aij * sqrt(aij));

        if (li_max == 0 && lj_max == 0) {
                return;
        }

        const FINT di = envs->g_stride_i;
        const FINT dj = envs->g_stride_j;
        const double inv_aij = 1.0 / aij;
        const double aij2 = 0.5 * inv_aij;
        const double dr0 = envs->rj[0] - envs->ri[0];
        const double dr1 = envs->rj[1] - envs->ri[1];
        const double dr2 = envs->rj[2] - envs->ri[2];
        const double wj = aj * inv_aij;
        const double wi = -ai * inv_aij;
        const double rpi0 = wj * dr0;
        const double rpi1 = wj * dr1;
        const double rpi2 = wj * dr2;
        const double rpj0 = wi * dr0;
        const double rpj1 = wi * dr1;
        const double rpj2 = wi * dr2;

        FINT i, j;
        if (li_max > 0) {
                gx[di] = rpi0 * gx[0];
                gy[di] = rpi1 * gy[0];
                gz[di] = rpi2 * gz[0];
                for (i = 1; i < li_max; i++) {
                        gx[(i+1)*di] = rpi0 * gx[i*di] + i * aij2 * gx[(i-1)*di];
                        gy[(i+1)*di] = rpi1 * gy[i*di] + i * aij2 * gy[(i-1)*di];
                        gz[(i+1)*di] = rpi2 * gz[i*di] + i * aij2 * gz[(i-1)*di];
                }
        }

        for (j = 0; j < lj_max; j++) {
                const FINT ptr = j * dj;
                if (j == 0) {
                        gx[ptr + dj] = rpj0 * gx[ptr];
                        gy[ptr + dj] = rpj1 * gy[ptr];
                        gz[ptr + dj] = rpj2 * gz[ptr];
                        for (i = 1; i <= li_max; i++) {
                                const FINT n = ptr + i * di;
                                gx[n + dj] = rpj0 * gx[n] + i * aij2 * gx[n - di];
                                gy[n + dj] = rpj1 * gy[n] + i * aij2 * gy[n - di];
                                gz[n + dj] = rpj2 * gz[n] + i * aij2 * gz[n - di];
                        }
                } else {
                        const double ja = j * aij2;
                        gx[ptr + dj] = rpj0 * gx[ptr] + ja * gx[ptr - dj];
                        gy[ptr + dj] = rpj1 * gy[ptr] + ja * gy[ptr - dj];
                        gz[ptr + dj] = rpj2 * gz[ptr] + ja * gz[ptr - dj];
                        for (i = 1; i <= li_max; i++) {
                                const FINT n = ptr + i * di;
                                const double ia = i * aij2;
                                gx[n + dj] = rpj0 * gx[n] + ia * gx[n - di] + ja * gx[n - dj];
                                gy[n + dj] = rpj1 * gy[n] + ia * gy[n - di] + ja * gy[n - dj];
                                gz[n + dj] = rpj2 * gz[n] + ia * gz[n - di] + ja * gz[n - dj];
                        }
                }
        }
}

FINT CINTg1e_ovlp(double *g, CINTEnvVars *envs)
{
        g1e_ovlp_2dvrr(g, envs, envs->li_ceil, envs->lj_ceil);
        return 1;
}

/*
 * Stable 1D bra-derivative tables gp[0..order] for translation-invariant
 * ket-centered operators <nabla^m i | (r - R_j)^e | j> (ovlp, j, jj, jjj).
 *
 * Uses 2D Obara-Saika VRR (eliminating HRR (beta/alpha)^J cancellation and
 * origin-shift cancellation in r_P - r_x) and shifts derivatives via the
 * smaller exponent:
 *   ai <= aj: bra shift  gp[m](i,J) = i * gp[m-1](i-1,J) - 2*ai * gp[m-1](i+1,J)
 *   ai >  aj: ket shift  gp[m](i,J) = 2*aj * gp[m-1](i,J+1) - J * gp[m-1](i,J-1)
 * via exact integration by parts on the ket product (x - R_j)^J exp(-aj (x - R_j)^2).
 *
 * NEVER call for non-translation-invariant operators (nuc, r0, r0r0, kin, ...).
 */
FINT CINTg1e_ovlp_ipk_ti(double *g, CINTEnvVars *envs, FINT order, FINT j_inc)
{
        const FINT g_size = envs->g_size;
        const FINT di = envs->g_stride_i;
        const FINT dj = envs->g_stride_j;
        const FINT i_l = envs->i_l;
        const FINT j_l_tot = envs->j_l + j_inc;
        const double ai = envs->ai[0];
        const double aj = envs->aj[0];
        FINT m, i, j;

        if (ai <= aj) {
                g1e_ovlp_2dvrr(g, envs, i_l + order, j_l_tot);
                const double ai2 = -2.0 * ai;
                for (m = 1; m <= order; m++) {
                        const FINT li = i_l + order - m;
                        const double *src = g + (size_t)(m - 1) * g_size * 3;
                        double *dst = g + (size_t)m * g_size * 3;
                        const double *gx = src;
                        const double *gy = src + g_size;
                        const double *gz = src + g_size * 2;
                        double *fx = dst;
                        double *fy = dst + g_size;
                        double *fz = dst + g_size * 2;
                        for (j = 0; j <= j_l_tot; j++) {
                                const FINT ptr = j * dj;
                                fx[ptr] = ai2 * gx[ptr + di];
                                fy[ptr] = ai2 * gy[ptr + di];
                                fz[ptr] = ai2 * gz[ptr + di];
                                for (i = 1; i <= li; i++) {
                                        const FINT n = ptr + i * di;
                                        fx[n] = i * gx[n - di] + ai2 * gx[n + di];
                                        fy[n] = i * gy[n - di] + ai2 * gy[n + di];
                                        fz[n] = i * gz[n - di] + ai2 * gz[n + di];
                                }
                        }
                }
        } else {
                g1e_ovlp_2dvrr(g, envs, i_l, j_l_tot + order);
                const double aj2 = 2.0 * aj;
                for (m = 1; m <= order; m++) {
                        const FINT lj = j_l_tot + order - m;
                        const double *src = g + (size_t)(m - 1) * g_size * 3;
                        double *dst = g + (size_t)m * g_size * 3;
                        const double *gx = src;
                        const double *gy = src + g_size;
                        const double *gz = src + g_size * 2;
                        double *fx = dst;
                        double *fy = dst + g_size;
                        double *fz = dst + g_size * 2;
                        for (i = 0; i <= i_l; i++) {
                                const FINT n = i * di;
                                fx[n] = aj2 * gx[n + dj];
                                fy[n] = aj2 * gy[n + dj];
                                fz[n] = aj2 * gz[n + dj];
                        }
                        for (j = 1; j <= lj; j++) {
                                const FINT ptr = j * dj;
                                for (i = 0; i <= i_l; i++) {
                                        const FINT n = ptr + i * di;
                                        fx[n] = aj2 * gx[n + dj] - j * gx[n - dj];
                                        fy[n] = aj2 * gy[n + dj] - j * gy[n - dj];
                                        fz[n] = aj2 * gz[n + dj] - j * gz[n - dj];
                                }
                        }
                }
        }
        return 1;
}

void CINTgout1e_ipk_ti_full(double *gout, double *g, FINT *idx,
                            CINTEnvVars *envs, FINT gout_empty,
                            FINT order, FINT j_inc, double sign)
{
        static const int SYM_COUNT[5] = {1, 3, 6, 10, 15};
        static const int POW3[5] = {1, 3, 9, 27, 81};
        static const int SYM_1[3][3] = {
                {1, 0, 0}, {0, 1, 0}, {0, 0, 1},
        };
        static const int SYM_2[6][3] = {
                {2, 0, 0}, {1, 1, 0}, {1, 0, 1}, {0, 2, 0}, {0, 1, 1}, {0, 0, 2},
        };
        static const int SYM_3[10][3] = {
                {3, 0, 0}, {2, 1, 0}, {2, 0, 1}, {1, 2, 0}, {1, 1, 1},
                {1, 0, 2}, {0, 3, 0}, {0, 2, 1}, {0, 1, 2}, {0, 0, 3},
        };
        static const int SYM_4[15][3] = {
                {4, 0, 0}, {3, 1, 0}, {3, 0, 1}, {2, 2, 0}, {2, 1, 1},
                {2, 0, 2}, {1, 3, 0}, {1, 2, 1}, {1, 1, 2}, {1, 0, 3},
                {0, 4, 0}, {0, 3, 1}, {0, 2, 2}, {0, 1, 3}, {0, 0, 4},
        };
        static const int FLAT_TO_SYM_1[3] = {0, 1, 2};
        static const int FLAT_TO_SYM_2[9] = {0, 1, 2, 1, 3, 4, 2, 4, 5};
        static const int FLAT_TO_SYM_3[27] = {
                0, 1, 2, 1, 3, 4, 2, 4, 5,
                1, 3, 4, 3, 6, 7, 4, 7, 8,
                2, 4, 5, 4, 7, 8, 5, 8, 9,
        };
        static const int FLAT_TO_SYM_4[81] = {
                0, 1, 2, 1, 3, 4, 2, 4, 5,
                1, 3, 4, 3, 6, 7, 4, 7, 8,
                2, 4, 5, 4, 7, 8, 5, 8, 9,
                1, 3, 4, 3, 6, 7, 4, 7, 8,
                3, 6, 7, 6, 10, 11, 7, 11, 12,
                4, 7, 8, 7, 11, 12, 8, 12, 13,
                2, 4, 5, 4, 7, 8, 5, 8, 9,
                4, 7, 8, 7, 11, 12, 8, 12, 13,
                5, 8, 9, 8, 12, 13, 9, 13, 14,
        };
        static const int SH_0[1][3] = {{0, 0, 0}};
        static const int SH_1[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        static const int SH_2[6][3] = {
                {2, 0, 0}, {1, 1, 0}, {1, 0, 1}, {0, 2, 0}, {0, 1, 1}, {0, 0, 2},
        };
        static const int CMAP_0[1] = {0};
        static const int CMAP_1[3] = {0, 1, 2};
        static const int CMAP_2[9] = {0, 1, 2, 1, 3, 4, 2, 4, 5};
        static const int COP_U[3] = {1, 3, 6};
        static const int COP_F[3] = {1, 3, 9};

        CINTg1e_ovlp_ipk_ti(g, envs, order, j_inc);

        const FINT nf = envs->nf;
        const FINT g_size = envs->g_size;
        const FINT sj = envs->g_stride_j;
        const int nsym = SYM_COUNT[order];
        const int nd_full = POW3[order];
        const int cop_u = COP_U[j_inc];
        const int cop_f = COP_F[j_inc];
        const int ncomp = nd_full * cop_f;

        const int (*sym)[3];
        const int *d_map;
        switch (order) {
        case 1: sym = SYM_1; d_map = FLAT_TO_SYM_1; break;
        case 2: sym = SYM_2; d_map = FLAT_TO_SYM_2; break;
        case 3: sym = SYM_3; d_map = FLAT_TO_SYM_3; break;
        default: sym = SYM_4; d_map = FLAT_TO_SYM_4; break;
        }

        const int (*sh)[3];
        const int *c_map;
        switch (j_inc) {
        case 0: sh = SH_0; c_map = CMAP_0; break;
        case 1: sh = SH_1; c_map = CMAP_1; break;
        default: sh = SH_2; c_map = CMAP_2; break;
        }

        const double *gp[5];
        int m;
        for (m = 0; m <= order; m++) {
                gp[m] = g + (size_t)m * g_size * 3;
        }

        double sym_vals[15 * 6];
        FINT n;
        for (n = 0; n < nf; n++) {
                const FINT ix = idx[0 + n * 3];
                const FINT iy = idx[1 + n * 3];
                const FINT iz = idx[2 + n * 3];
                int s, cu, df, cf;
                for (s = 0; s < nsym; s++) {
                        const double *gx = gp[sym[s][0]];
                        const double *gy = gp[sym[s][1]];
                        const double *gz = gp[sym[s][2]];
                        for (cu = 0; cu < cop_u; cu++) {
                                sym_vals[s * cop_u + cu] = sign
                                        * gx[ix + sh[cu][0] * sj]
                                        * gy[iy + sh[cu][1] * sj]
                                        * gz[iz + sh[cu][2] * sj];
                        }
                }
                double *dst = gout + (size_t)n * ncomp;
                if (gout_empty) {
                        for (df = 0; df < nd_full; df++) {
                                const double *sv = sym_vals + d_map[df] * cop_u;
                                for (cf = 0; cf < cop_f; cf++) {
                                        dst[df * cop_f + cf] = sv[c_map[cf]];
                                }
                        }
                } else {
                        for (df = 0; df < nd_full; df++) {
                                const double *sv = sym_vals + d_map[df] * cop_u;
                                for (cf = 0; cf < cop_f; cf++) {
                                        dst[df * cop_f + cf] += sv[c_map[cf]];
                                }
                        }
                }
        }
}

/*
 * Calculate temporary parameter tau for nuclear charge distribution.
 * The charge parameter zeta is defined as    rho(r) = Norm * exp(-zeta*r^2)
 */
double CINTnuc_mod(double aij, FINT nuc_id, FINT *atm, double *env)
{
        double zeta;
        if (nuc_id < 0) {
                zeta = env[PTR_RINV_ZETA];
        } else if (atm(NUC_MOD_OF, nuc_id) == GAUSSIAN_NUC) {
                zeta = env[atm(PTR_ZETA, nuc_id)];
        } else {
                zeta = 0;
        }

        if (zeta > 0) {
                return sqrt(zeta / (aij + zeta));
        } else {
                return 1;
        }
}

FINT CINTg1e_nuc(double *g, CINTEnvVars *envs, FINT nuc_id)
{
        FINT nrys_roots = envs->nrys_roots;
        FINT *atm = envs->atm;
        double *env = envs->env;
        double *rij = envs->rij;
        double *gx = g;
        double *gy = g + envs->g_size;
        double *gz = g + envs->g_size * 2;
        double u[MXRYSROOTS];
        double *w = gz;
        double *cr;
        FINT i, j, n;
        double crij[3];
        double x, fac1;
        double aij = envs->ai[0] + envs->aj[0];
        double tau = CINTnuc_mod(aij, nuc_id, atm, env);

        if (nuc_id < 0) {
                fac1 = 2*M_PI * envs->fac[0] * tau / aij;
                cr = env + PTR_RINV_ORIG;
        } else if (atm(NUC_MOD_OF, nuc_id) == FRAC_CHARGE_NUC) {
                fac1 = 2*M_PI * -env[atm[PTR_FRAC_CHARGE+nuc_id*ATM_SLOTS]] * envs->fac[0] * tau / aij;
                cr = env + atm(PTR_COORD, nuc_id);
        } else {
                fac1 = 2*M_PI * -abs(atm[CHARGE_OF+nuc_id*ATM_SLOTS]) * envs->fac[0] * tau / aij;
                cr = env + atm(PTR_COORD, nuc_id);
        }
        crij[0] = cr[0] - rij[0];
        crij[1] = cr[1] - rij[1];
        crij[2] = cr[2] - rij[2];
        x = aij * tau * tau * SQUARE(crij);
        CINTrys_roots(nrys_roots, x, u, w);

        for (i = 0; i < nrys_roots; i++) {
                gx[i] = 1;
                gy[i] = 1;
                gz[i] *= fac1;
        }
        FINT nmax = envs->li_ceil + envs->lj_ceil;
        if (nmax == 0) {
                return 1;
        }

        double *p0x, *p0y, *p0z;
        double *p1x, *p1y, *p1z;
        double *p2x, *p2y, *p2z;
        FINT lj, di, dj;
        double *rx;
        if (envs->li_ceil > envs->lj_ceil) {
                // li = envs->li_ceil;
                lj = envs->lj_ceil;
                di = envs->g_stride_i;
                dj = envs->g_stride_j;
                rx = envs->ri;
        } else {
                // li = envs->lj_ceil;
                lj = envs->li_ceil;
                di = envs->g_stride_j;
                dj = envs->g_stride_i;
                rx = envs->rj;
        }
        double rijrx = rij[0] - rx[0];
        double rijry = rij[1] - rx[1];
        double rijrz = rij[2] - rx[2];
        double aij2 = 0.5 / aij;
        double ru, rt, r0, r1, r2;

        p0x = gx + di;
        p0y = gy + di;
        p0z = gz + di;
        p1x = gx - di;
        p1y = gy - di;
        p1z = gz - di;
        for (n = 0; n < nrys_roots; n++) {
                ru = tau * tau * u[n] / (1 + u[n]);
                rt = aij2 - aij2 * ru;
                r0 = rijrx + ru * crij[0];
                r1 = rijry + ru * crij[1];
                r2 = rijrz + ru * crij[2];

                p0x[n] = r0 * gx[n];
                p0y[n] = r1 * gy[n];
                p0z[n] = r2 * gz[n];
                for (i = 1; i < nmax; i++) {
                        p0x[n+i*di] = i * rt * p1x[n+i*di] + r0 * gx[n+i*di];
                        p0y[n+i*di] = i * rt * p1y[n+i*di] + r1 * gy[n+i*di];
                        p0z[n+i*di] = i * rt * p1z[n+i*di] + r2 * gz[n+i*di];
                }
        }

        double rirjx = envs->rirj[0];
        double rirjy = envs->rirj[1];
        double rirjz = envs->rirj[2];
        for (j = 1; j <= lj; j++) {
                p0x = gx + j * dj;
                p0y = gy + j * dj;
                p0z = gz + j * dj;
                p1x = p0x - dj;
                p1y = p0y - dj;
                p1z = p0z - dj;
                p2x = p1x + di;
                p2y = p1y + di;
                p2z = p1z + di;
                for (i = 0; i <= nmax - j; i++) {
                for (n = 0; n < nrys_roots; n++) {
                        p0x[n+i*di] = p2x[n+i*di] + rirjx * p1x[n+i*di];
                        p0y[n+i*di] = p2y[n+i*di] + rirjy * p1y[n+i*di];
                        p0z[n+i*di] = p2z[n+i*di] + rirjz * p1z[n+i*di];
                } }
        }
        return 1;
}

void CINTnabla1i_1e(double *f, double *g,
                    FINT li, FINT lj, FINT lk, CINTEnvVars *envs)
{
        const FINT dj = envs->g_stride_j;
        const FINT dk = envs->g_stride_k;
        const double ai2 = -2 * envs->ai[0];
        FINT i, j, k, ptr;
        const double *gx = g;
        const double *gy = g + envs->g_size;
        const double *gz = g + envs->g_size * 2;
        double *fx = f;
        double *fy = f + envs->g_size;
        double *fz = f + envs->g_size * 2;

        for (k = 0; k <= lk; k++) {
        for (j = 0; j <= lj; j++) {
                ptr = dj * j + dk * k;
                //f(...,0,...) = -2*ai*g(...,1,...)
                fx[ptr] = ai2 * gx[ptr+1];
                fy[ptr] = ai2 * gy[ptr+1];
                fz[ptr] = ai2 * gz[ptr+1];
                //f(...,i,...) = i*g(...,i-1,...)-2*ai*g(...,i+1,...)
                for (i = 1; i <= li; i++) {
                        fx[ptr+i] = i * gx[ptr+i-1] + ai2 * gx[ptr+i+1];
                        fy[ptr+i] = i * gy[ptr+i-1] + ai2 * gy[ptr+i+1];
                        fz[ptr+i] = i * gz[ptr+i-1] + ai2 * gz[ptr+i+1];
                }
        } }
}

void CINTnabla1j_1e(double *f, double *g,
                    FINT li, FINT lj, FINT lk, CINTEnvVars *envs)
{
        const FINT dj = envs->g_stride_j;
        const FINT dk = envs->g_stride_k;
        const double aj2 = -2 * envs->aj[0];
        FINT i, j, k, ptr;
        const double *gx = g;
        const double *gy = g + envs->g_size;
        const double *gz = g + envs->g_size * 2;
        double *fx = f;
        double *fy = f + envs->g_size;
        double *fz = f + envs->g_size * 2;

        for (k = 0; k <= lk; k++) {
                ptr = dk * k;
                //f(...,0,...) = -2*aj*g(...,1,...)
                for (i = ptr; i <= ptr+li; i++) {
                        fx[i] = aj2 * gx[i+dj];
                        fy[i] = aj2 * gy[i+dj];
                        fz[i] = aj2 * gz[i+dj];
                }
                //f(...,j,...) = j*g(...,j-1,...)-2*aj*g(...,j+1,...)
                for (j = 1; j <= lj; j++) {
                        ptr = dj * j + dk * k;
                        for (i = ptr; i <= ptr+li; i++) {
                                fx[i] = j * gx[i-dj] + aj2 * gx[i+dj];
                                fy[i] = j * gy[i-dj] + aj2 * gy[i+dj];
                                fz[i] = j * gz[i-dj] + aj2 * gz[i+dj];
                        }
                }
        }
}

/*
 * ( ij | \nabla k )
 */
void CINTnabla1k_1e(double *f, double *g,
                    FINT li, FINT lj, FINT lk, CINTEnvVars *envs)
{
        const FINT dj = envs->g_stride_j;
        const FINT dk = envs->g_stride_k;
        const double ak2 = -2 * envs->ak[0];
        FINT i, j, k, ptr;
        const double *gx = g;
        const double *gy = g + envs->g_size;
        const double *gz = g + envs->g_size * 2;
        double *fx = f;
        double *fy = f + envs->g_size;
        double *fz = f + envs->g_size * 2;

        for (j = 0; j <= lj; j++) {
                ptr = dj * j;
                for (i = ptr; i <= ptr+li; i++) {
                        fx[i] = ak2 * gx[i+dk];
                        fy[i] = ak2 * gy[i+dk];
                        fz[i] = ak2 * gz[i+dk];
                }
        }
        for (k = 1; k <= lk; k++) {
                for (j = 0; j <= lj; j++) {
                        ptr = dj * j + dk * k;
                        for (i = ptr; i <= ptr+li; i++) {
                                fx[i] = k * gx[i-dk] + ak2 * gx[i+dk];
                                fy[i] = k * gy[i-dk] + ak2 * gy[i+dk];
                                fz[i] = k * gz[i-dk] + ak2 * gz[i+dk];
                        }
                }
        }
}


/*
 * ( x^1 i j | k )
 * ri is the shift from the center R_O to the center of |i>
 * r - R_O = (r-R_i) + ri, ri = R_i - R_O
 */
void CINTx1i_1e(double *f, double *g, double ri[3],
                FINT li, FINT lj, FINT lk, CINTEnvVars *envs)
{
        FINT i, j, k, ptr;
        const FINT dj = envs->g_stride_j;
        const FINT dk = envs->g_stride_k;
        const double *gx = g;
        const double *gy = g + envs->g_size;
        const double *gz = g + envs->g_size * 2;
        double *fx = f;
        double *fy = f + envs->g_size;
        double *fz = f + envs->g_size * 2;

        for (k = 0; k <= lk; k++) {
        for (j = 0; j <= lj; j++) {
                ptr = dj * j + dk * k;
                for (i = ptr; i <= ptr+li; i++) {
                        fx[i] = gx[i+1] + ri[0] * gx[i];
                        fy[i] = gy[i+1] + ri[1] * gy[i];
                        fz[i] = gz[i+1] + ri[2] * gz[i];
                }
        } }
}

void CINTx1j_1e(double *f, double *g, double rj[3],
                FINT li, FINT lj, FINT lk, CINTEnvVars *envs)
{
        FINT i, j, k, ptr;
        const FINT dj = envs->g_stride_j;
        const FINT dk = envs->g_stride_k;
        const double *gx = g;
        const double *gy = g + envs->g_size;
        const double *gz = g + envs->g_size * 2;
        double *fx = f;
        double *fy = f + envs->g_size;
        double *fz = f + envs->g_size * 2;

        for (k = 0; k <= lk; k++) {
        for (j = 0; j <= lj; j++) {
                ptr = dj * j + dk * k;
                for (i = ptr; i <= ptr+li; i++) {
                        fx[i] = gx[i+dj] + rj[0] * gx[i];
                        fy[i] = gy[i+dj] + rj[1] * gy[i];
                        fz[i] = gz[i+dj] + rj[2] * gz[i];
                }
        } }
}

void CINTx1k_1e(double *f, double *g, double *rk,
                FINT li, FINT lj, FINT lk, CINTEnvVars *envs)
{
        FINT i, j, k, ptr;
        const FINT dj = envs->g_stride_j;
        const FINT dk = envs->g_stride_k;
        const double *gx = g;
        const double *gy = g + envs->g_size;
        const double *gz = g + envs->g_size * 2;
        double *fx = f;
        double *fy = f + envs->g_size;
        double *fz = f + envs->g_size * 2;

        for (k = 0; k <= lk; k++) {
        for (j = 0; j <= lj; j++) {
                ptr = dj * j + dk * k;
                for (i = ptr; i <= ptr+li; i++) {
                        fx[i] = gx[i+dk] + rk[0] * gx[i];
                        fy[i] = gy[i+dk] + rk[1] * gy[i];
                        fz[i] = gz[i+dk] + rk[2] * gz[i];
                }
        } }
}

/*
 * gc    contracted GTO integral
 * nf    number of primitive integral
 * gp    primitive GTO integral
 * inc   increment of gp
 * shl   nth shell
 * ip    ith-1 primitive GTO
 */
void CINTprim_to_ctr(double *gc, FINT nf, double *gp,
                     FINT inc, FINT nprim, FINT nctr, double *coeff)
{
        FINT n, i, k;
        double *pgc = gc;
        double c;

        for (i = 0; i < inc; i++) {
                //dger(nf, nctr, 1.d0, gp(i+1), inc, env(ptr), nprim, gc(1,i*nctr+1), nf)
                for (n = 0; n < nctr; n++) {
                        c = coeff[nprim*n];
                        if (c != 0) {
                                for (k = 0; k < nf; k++) {
                                        pgc[k] += c * gp[k*inc+i];
                                }
                        }
                        // next cgto block
                        pgc += nf;
                }
        }
}

void CINTprim_to_ctr_0(double *gc, double *gp, double *coeff, size_t nf,
                       FINT nprim, FINT nctr, FINT non0ctr, FINT *sortedidx)
{
        FINT i;
        size_t n;
        double c0;

        for (i = 0; i < nctr; i++) {
                c0 = coeff[nprim* i];
                for (n = 0; n < nf; n++) {
                        gc[nf*i+n] = c0 * gp[n];
                }
        }
}

void CINTprim_to_ctr_1(double *gc, double *gp, double *coeff, size_t nf,
                       FINT nprim, FINT nctr, FINT non0ctr, FINT *sortedidx)
{
        FINT i, j;
        size_t n;
        double c0;

        for (i = 0; i < non0ctr; i++) {
                c0 = coeff[nprim*sortedidx[i]];
                j = sortedidx[i];
                for (n = 0; n < nf; n++) {
                        gc[nf*j+n] += c0 * gp[n];
                }
        }
}

/*
 * to optimize memory copy in cart2sph.c, remove the common factor for s
 * and p function in cart2sph
 */
double CINTcommon_fac_sp(FINT l)
{
        switch (l) {
                case 0: return 0.282094791773878143;
                case 1: return 0.488602511902919921;
                default: return 1;
        }
}
