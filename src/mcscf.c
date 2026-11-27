#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* LAPACK packed symmetric eigensolver from ../lib/libFREE.a */
extern void dspevx_(const char *jobz, const char *range, const char *uplo,
                    const int *n, double *ap, const double *vl, const double *vu,
                    const int *il, const int *iu, const double *abstol,
                    int *m, double *w, double *z, const int *ldz,
                    double *work, int *iwork, int *ifail, int *info);

#define KSP 6
#define NINT 42
#define NQ 8
#define NB_MAX (NINT + KSP - 1)
#define L_BASIS_MAX 4
#define MAX_SH 32
#define MAX_SPATIAL 64
#define MAX_DET 600

/* 8-point Gauss-Legendre on [-1, 1] */
static const double GL_X[NQ] = {
    -0.96028985649753623168, -0.79666647741362673959,
    -0.52553240991632898582, -0.18343464249564980494,
     0.18343464249564980494,  0.52553240991632898582,
     0.79666647741362673959,  0.96028985649753623168
};
static const double GL_W[NQ] = {
    0.10122853629037625915, 0.22238103445337447054,
    0.31370664587788728734, 0.36268378337836198297,
    0.36268378337836198297, 0.31370664587788728734,
    0.22238103445337447054, 0.10122853629037625915
};

static int diag_sym_full(int n, const double *A, double *evals, double *evecs) {
    int np = n * (n + 1) / 2;
    double *ap = (double *)malloc((size_t)np * sizeof(double));
    double *work = (double *)malloc((size_t)(8 * n) * sizeof(double));
    int *iwork = (int *)malloc((size_t)(5 * n) * sizeof(int));
    int *ifail = (int *)malloc((size_t)n * sizeof(int));
    if (!ap || !work || !iwork || !ifail) {
        free(ap); free(work); free(iwork); free(ifail);
        return -1;
    }
    int idx = 0;
    for (int j = 0; j < n; j++) {
        for (int i = 0; i <= j; i++) {
            ap[idx++] = A[j * n + i]; /* column-major upper triangle */
        }
    }
    int m = 0, info = 0, il = 1, iu = n;
    double vl = 0.0, vu = 0.0, abstol = 1.0e-13;
    dspevx_("V", "A", "U", &n, ap, &vl, &vu, &il, &iu, &abstol,
            &m, evals, evecs, &n, work, iwork, ifail, &info);
    free(ap); free(work); free(iwork); free(ifail);
    return info;
}

static int diag_sym_lowest(int n, int n_eig, const double *A, double *evals, double *evecs) {
    if (n_eig > n) n_eig = n;
    int np = n * (n + 1) / 2;
    double *ap = (double *)malloc((size_t)np * sizeof(double));
    double *work = (double *)malloc((size_t)(8 * n) * sizeof(double));
    int *iwork = (int *)malloc((size_t)(5 * n) * sizeof(int));
    int *ifail = (int *)malloc((size_t)n * sizeof(int));
    if (!ap || !work || !iwork || !ifail) {
        free(ap); free(work); free(iwork); free(ifail);
        return -1;
    }
    int idx = 0;
    for (int j = 0; j < n; j++) {
        for (int i = 0; i <= j; i++) {
            ap[idx++] = A[j * n + i];
        }
    }
    int m = 0, info = 0, il = 1, iu = n_eig;
    double vl = 0.0, vu = 0.0, abstol = 1.0e-12;
    dspevx_("V", "I", "U", &n, ap, &vl, &vu, &il, &iu, &abstol,
            &m, evals, evecs, &n, work, iwork, ifail, &info);
    free(ap); free(work); free(iwork); free(ifail);
    return info;
}

/* Fast Davidson-Lanczos lowest eigenpair for large symmetric CI matrices (n > 80),
 * seeded from previous ci_vec if nonzero */
static int diag_ci_lowest(int n, const double *H, double *eval0, double *vec0) {
    if (n <= 80) {
        return diag_sym_lowest(n, 1, H, eval0, vec0);
    }
    int max_sub = (n < 32) ? n : 32;
    double *V = (double *)calloc((size_t)(max_sub * n), sizeof(double));
    double *HV = (double *)calloc((size_t)(max_sub * n), sizeof(double));
    double *T = (double *)calloc((size_t)(max_sub * max_sub), sizeof(double));
    double *tevals = (double *)malloc((size_t)max_sub * sizeof(double));
    double *tevecs = (double *)malloc((size_t)(max_sub * max_sub) * sizeof(double));
    double *r = (double *)malloc((size_t)n * sizeof(double));
    if (!V || !HV || !T || !tevals || !tevecs || !r) {
        free(V); free(HV); free(T); free(tevals); free(tevecs); free(r);
        return -1;
    }

    /* Initial guess: existing vec0 if normalized, else lowest diagonal element */
    double nrm = 0.0;
    for (int i = 0; i < n; i++) nrm += vec0[i] * vec0[i];
    if (nrm > 0.5) {
        double inv = 1.0 / sqrt(nrm);
        for (int i = 0; i < n; i++) V[i] = vec0[i] * inv;
    } else {
        int best = 0;
        for (int i = 1; i < n; i++) if (H[i * n + i] < H[best * n + best]) best = i;
        V[best] = 1.0;
    }

    int m = 0;
    double e_best = 0.0;
    for (int iter = 0; iter < 60; iter++) {
        /* HV[:, m] = H * V[:, m] */
        double *vm = &V[m * n];
        double *hvm = &HV[m * n];
        for (int i = 0; i < n; i++) {
            const double *hi = &H[i * n];
            double s = 0.0;
            for (int j = 0; j < n; j++) s += hi[j] * vm[j];
            hvm[i] = s;
        }
        m++;

        /* Rayleigh-Ritz matrix T = V^T * HV */
        for (int a = 0; a < m; a++) {
            for (int b = 0; b <= a; b++) {
                double s = 0.0;
                const double *va = &V[a * n], *hvb = &HV[b * n];
                for (int i = 0; i < n; i++) s += va[i] * hvb[i];
                T[b * m + a] = T[a * m + b] = s;
            }
        }
        if (diag_sym_lowest(m, 1, T, tevals, tevecs) != 0) break;
        e_best = tevals[0];

        /* Ritz vector x and residual r = H*x - e_best*x */
        for (int i = 0; i < n; i++) {
            double xi = 0.0, hxi = 0.0;
            for (int a = 0; a < m; a++) {
                double ca = tevecs[a];
                xi += ca * V[a * n + i];
                hxi += ca * HV[a * n + i];
            }
            vec0[i] = xi;
            r[i] = hxi - e_best * xi;
        }
        double rnorm = 0.0;
        for (int i = 0; i < n; i++) rnorm += r[i] * r[i];
        if (sqrt(rnorm) < 1.0e-9) break;

        /* Restart if subspace full */
        if (m >= max_sub) {
            memcpy(V, vec0, (size_t)n * sizeof(double));
            m = 1;
            double *h0 = HV;
            for (int i = 0; i < n; i++) {
                double s = 0.0;
                for (int j = 0; j < n; j++) s += H[i * n + j] * V[j];
                h0[i] = s;
            }
        }

        /* Davidson preconditioner t_i = r_i / (e_best - H_ii) */
        double *tnew = &V[m * n];
        for (int i = 0; i < n; i++) {
            double denom = e_best - H[i * n + i];
            if (fabs(denom) < 0.05) denom = (denom >= 0.0) ? 0.05 : -0.05;
            tnew[i] = r[i] / denom;
        }
        /* Modified Gram-Schmidt twice against V[:, 0..m-1] */
        for (int pass = 0; pass < 2; pass++) {
            for (int a = 0; a < m; a++) {
                double dot = 0.0;
                const double *va = &V[a * n];
                for (int i = 0; i < n; i++) dot += va[i] * tnew[i];
                for (int i = 0; i < n; i++) tnew[i] -= dot * va[i];
            }
        }
        double tnrm = 0.0;
        for (int i = 0; i < n; i++) tnrm += tnew[i] * tnew[i];
        tnrm = sqrt(tnrm);
        if (tnrm < 1.0e-13) break;
        double inv = 1.0 / tnrm;
        for (int i = 0; i < n; i++) tnew[i] *= inv;
    }

    *eval0 = e_best;
    free(V); free(HV); free(T); free(tevals); free(tevecs); free(r);
    return 0;
}

/*----------------------------------------------------------------------
 * Wigner 3j and Gaunt coefficients
 *----------------------------------------------------------------------*/
static long double fact_ld(int n) {
    static long double cache[64];
    static int init = 0;
    if (!init) {
        cache[0] = 1.0L;
        for (int i = 1; i < 64; i++) cache[i] = cache[i - 1] * (long double)i;
        init = 1;
    }
    if (n < 0 || n >= 64) return 0.0L;
    return cache[n];
}

static double wigner3j(int j1, int j2, int j3, int m1, int m2, int m3) {
    if (m1 + m2 + m3 != 0) return 0.0;
    if (j3 < abs(j1 - j2) || j3 > j1 + j2) return 0.0;
    if (abs(m1) > j1 || abs(m2) > j2 || abs(m3) > j3) return 0.0;

    int kmin = 0;
    if (j2 - j3 - m1 > kmin) kmin = j2 - j3 - m1;
    if (j1 - j3 + m2 > kmin) kmin = j1 - j3 + m2;

    int kmax = j1 + j2 - j3;
    if (j1 - m1 < kmax) kmax = j1 - m1;
    if (j2 + m2 < kmax) kmax = j2 + m2;
    if (kmin > kmax) return 0.0;

    long double delta = sqrtl(
        fact_ld(j1 + j2 - j3) * fact_ld(j1 - j2 + j3) * fact_ld(-j1 + j2 + j3) /
        fact_ld(j1 + j2 + j3 + 1)
    );
    long double pref = delta * sqrtl(
        fact_ld(j1 + m1) * fact_ld(j1 - m1) *
        fact_ld(j2 + m2) * fact_ld(j2 - m2) *
        fact_ld(j3 + m3) * fact_ld(j3 - m3)
    );

    long double sum = 0.0L;
    for (int k = kmin; k <= kmax; k++) {
        long double den = fact_ld(k) * fact_ld(j1 + j2 - j3 - k) *
                          fact_ld(j1 - m1 - k) * fact_ld(j2 + m2 - k) *
                          fact_ld(j3 - j2 + m1 + k) * fact_ld(j3 - j1 - m2 + k);
        long double term = ((k & 1) ? -1.0L : 1.0L) / den;
        sum += term;
    }
    int sign = ((j1 - j2 - m3) & 1) ? -1 : 1;
    return (double)(sign * pref * sum);
}

static double gaunt_ck(int l, int m, int k, int lp, int mp) {
    if (((l + k + lp) & 1) != 0) return 0.0;
    if (k < abs(l - lp) || k > l + lp) return 0.0;
    double w0 = wigner3j(l, k, lp, 0, 0, 0);
    if (w0 == 0.0) return 0.0;
    double wm = wigner3j(l, k, lp, -m, m - mp, mp);
    double sign = (m & 1) ? -1.0 : 1.0;
    return sign * sqrt((2.0 * l + 1.0) * (2.0 * lp + 1.0)) * w0 * wm;
}

/*----------------------------------------------------------------------
 * B-Spline radial basis & Poisson Z^k quadrature
 *----------------------------------------------------------------------*/
typedef struct {
    int n_knots;
    int n_spl;
    int m_q;
    double rmax;
    double knots[NINT + 2 * KSP];
    double brk[NINT + 1];
    double r_q[NINT * NQ];
    double w_q[NINT * NQ];
    double B[NB_MAX][NINT * NQ];
    double dB[NB_MAX][NINT * NQ];

    int n_basis[L_BASIS_MAX + 1];
    int offset[L_BASIS_MAX + 1];
    /* Orthonormal radial basis functions U_l[i](r_q) per l channel */
    double *U[L_BASIS_MAX + 1];     /* size n_basis[l] * m_q */
    double *H1[L_BASIS_MAX + 1];    /* 1e matrix in orthonormal basis */
    /* Precomputed local sub-interval quadrature weights for O(m_q) Z^k */
    double W_lo[2 * L_BASIS_MAX + 1][NINT][NQ][NQ];
    double W_hi[2 * L_BASIS_MAX + 1][NINT][NQ][NQ];
} RadialBasis;

static void bspline_eval_all(const double *t, int n_spl, int iv, double x,
                             double *vals, double *derivs) {
    double b[KSP][KSP];
    memset(b, 0, sizeof(b));
    b[0][0] = 1.0;
    for (int p = 1; p < KSP; p++) {
        for (int r = 0; r <= p; r++) {
            double left = 0.0, right = 0.0;
            if (r > 0) {
                double denom = t[iv + r] - t[iv + r - p];
                if (denom > 0.0) left = (x - t[iv + r - p]) / denom * b[p - 1][r - 1];
            }
            if (r < p) {
                double denom = t[iv + r + 1] - t[iv + r + 1 - p];
                if (denom > 0.0) right = (t[iv + r + 1] - x) / denom * b[p - 1][r];
            }
            b[p][r] = left + right;
        }
    }
    for (int r = 0; r < KSP; r++) {
        int j = iv - KSP + 1 + r;
        if (j >= 0 && j < n_spl) {
            vals[r] = b[KSP - 1][r];
            double d = 0.0;
            if (r > 0) {
                double denom = t[iv + r] - t[iv + r - (KSP - 1)];
                if (denom > 0.0) d += (KSP - 1) / denom * b[KSP - 2][r - 1];
            }
            if (r < KSP - 1) {
                double denom = t[iv + r + 1] - t[iv + r + 1 - (KSP - 1)];
                if (denom > 0.0) d -= (KSP - 1) / denom * b[KSP - 2][r];
            }
            derivs[r] = d;
        } else {
            vals[r] = 0.0;
            derivs[r] = 0.0;
        }
    }
}

static int init_radial_basis(RadialBasis *rb, double z) {
    memset(rb, 0, sizeof(*rb));
    rb->rmax = 35.0;
    rb->n_spl = NINT + KSP - 1;
    rb->n_knots = rb->n_spl + KSP;
    rb->m_q = NINT * NQ;

    /* Hybrid exponential knot grid: resolves 1s cusp and valence/Rydberg region */
    double r0 = 0.005 / (z > 1.0 ? z : 1.0);
    double beta = 4.8;
    double eb = exp(beta) - 1.0;
    rb->brk[0] = 0.0;
    for (int i = 1; i <= NINT; i++) {
        double frac = (double)i / (double)NINT;
        rb->brk[i] = r0 * frac + (rb->rmax - r0) * (exp(beta * frac) - 1.0) / eb;
    }
    rb->brk[NINT] = rb->rmax;

    for (int i = 0; i < KSP; i++) rb->knots[i] = 0.0;
    for (int i = 1; i < NINT; i++) rb->knots[KSP - 1 + i] = rb->brk[i];
    for (int i = 0; i < KSP; i++) rb->knots[KSP - 1 + NINT + i] = rb->rmax;

    for (int iv = 0; iv < NINT; iv++) {
        double a = rb->brk[iv];
        double b = rb->brk[iv + 1];
        double mid = 0.5 * (a + b);
        double half = 0.5 * (b - a);
        int k_iv = KSP - 1 + iv;
        for (int q = 0; q < NQ; q++) {
            int idx = iv * NQ + q;
            double x = mid + half * GL_X[q];
            double w = half * GL_W[q];
            rb->r_q[idx] = x;
            rb->w_q[idx] = w;

            double vals[KSP], derivs[KSP];
            bspline_eval_all(rb->knots, rb->n_spl, k_iv, x, vals, derivs);
            for (int r = 0; r < KSP; r++) {
                int j = k_iv - KSP + 1 + r;
                if (j >= 0 && j < rb->n_spl) {
                    rb->B[j][idx] = vals[r];
                    rb->dB[j][idx] = derivs[r];
                }
            }
        }
    }

    /* Precompute local sub-interval quadrature matrices W_lo[k][iv][q][p] and W_hi[k][iv][q][p] */
    for (int iv = 0; iv < NINT; iv++) {
        double a = rb->brk[iv];
        double b = rb->brk[iv + 1];
        double mid = 0.5 * (a + b);
        double half = 0.5 * (b - a);
        for (int q = 0; q < NQ; q++) {
            double xq = GL_X[q];
            double h1 = 0.5 * (xq + 1.0), m1 = 0.5 * (xq - 1.0);
            double h2 = 0.5 * (1.0 - xq), m2 = 0.5 * (1.0 + xq);
            for (int g = 0; g < NQ; g++) {
                double xg1 = m1 + h1 * GL_X[g];
                double rg1 = mid + half * xg1;
                double wg1 = h1 * half * GL_W[g];

                double xg2 = m2 + h2 * GL_X[g];
                double rg2 = mid + half * xg2;
                double wg2 = h2 * half * GL_W[g];

                double lag1[NQ], lag2[NQ];
                for (int p = 0; p < NQ; p++) {
                    double l1 = 1.0, l2 = 1.0;
                    for (int s = 0; s < NQ; s++) {
                        if (s != p) {
                            l1 *= (xg1 - GL_X[s]) / (GL_X[p] - GL_X[s]);
                            l2 *= (xg2 - GL_X[s]) / (GL_X[p] - GL_X[s]);
                        }
                    }
                    lag1[p] = l1;
                    lag2[p] = l2;
                }
                double rk1 = 1.0, rk2 = 1.0 / rg2;
                for (int k = 0; k <= 2 * L_BASIS_MAX; k++) {
                    double f1 = wg1 * rk1;
                    double f2 = wg2 * rk2;
                    for (int p = 0; p < NQ; p++) {
                        rb->W_lo[k][iv][q][p] += f1 * lag1[p];
                        rb->W_hi[k][iv][q][p] += f2 * lag2[p];
                    }
                    rk1 *= rg1;
                    rk2 /= rg2;
                }
            }
        }
    }

    /* Build orthonormal basis U[l] and 1-electron Hamiltonian H1[l] for each l */
    for (int l = 0; l <= L_BASIS_MAX; l++) {
        int off = l + 1;
        if (off > KSP - 1) off = KSP - 1;
        int nb = rb->n_spl - 1 - off; /* drop 0..off-1 at r=0 and last at r=rmax */
        rb->offset[l] = off;
        rb->n_basis[l] = nb;

        double *S = (double *)calloc((size_t)(nb * nb), sizeof(double));
        double *H = (double *)calloc((size_t)(nb * nb), sizeof(double));
        double *sevals = (double *)malloc((size_t)nb * sizeof(double));
        double *sevecs = (double *)malloc((size_t)(nb * nb) * sizeof(double));
        if (!S || !H || !sevals || !sevecs) return -1;

        double l_term = 0.5 * l * (l + 1);
        for (int i = 0; i < nb; i++) {
            int si = off + i;
            for (int j = 0; j <= i; j++) {
                int sj = off + j;
                double s_ij = 0.0, h_ij = 0.0;
                for (int q = 0; q < rb->m_q; q++) {
                    double r = rb->r_q[q];
                    double w = rb->w_q[q];
                    double bi = rb->B[si][q], bj = rb->B[sj][q];
                    double dbi = rb->dB[si][q], dbj = rb->dB[sj][q];
                    s_ij += w * bi * bj;
                    h_ij += w * (0.5 * dbi * dbj + (l_term / (r * r) - z / r) * bi * bj);
                }
                S[j * nb + i] = S[i * nb + j] = s_ij;
                H[j * nb + i] = H[i * nb + j] = h_ij;
            }
        }

        if (diag_sym_full(nb, S, sevals, sevecs) != 0) return -1;

        /* Symmetric/canonical orthogonalization X = V * diag(1/sqrt(s)) */
        double *X = (double *)malloc((size_t)(nb * nb) * sizeof(double));
        double *H_orth = (double *)calloc((size_t)(nb * nb), sizeof(double));
        double *T = (double *)calloc((size_t)(nb * nb), sizeof(double));
        double *hevals = (double *)malloc((size_t)nb * sizeof(double));
        double *hevecs = (double *)malloc((size_t)(nb * nb) * sizeof(double));
        if (!X || !H_orth || !T || !hevals || !hevecs) return -1;

        for (int j = 0; j < nb; j++) {
            double inv_s = (sevals[j] > 1.0e-12) ? 1.0 / sqrt(sevals[j]) : 0.0;
            for (int i = 0; i < nb; i++) {
                X[j * nb + i] = sevecs[j * nb + i] * inv_s;
            }
        }
        /* T = H * X; H_orth = X^T * T */
        for (int i = 0; i < nb; i++) {
            for (int j = 0; j < nb; j++) {
                double sum = 0.0;
                for (int k = 0; k < nb; k++) sum += H[k * nb + i] * X[j * nb + k];
                T[j * nb + i] = sum;
            }
        }
        for (int i = 0; i < nb; i++) {
            for (int j = 0; j <= i; j++) {
                double sum = 0.0;
                for (int k = 0; k < nb; k++) sum += X[i * nb + k] * T[j * nb + k];
                H_orth[j * nb + i] = H_orth[i * nb + j] = sum;
            }
        }
        /* Diagonalize H_orth so initial basis vectors are exact hydrogenic eigenstates! */
        if (diag_sym_full(nb, H_orth, hevals, hevecs) != 0) return -1;

        /* C_bas = X * hevecs */
        double *C_bas = (double *)calloc((size_t)(nb * nb), sizeof(double));
        for (int i = 0; i < nb; i++) {
            for (int j = 0; j < nb; j++) {
                double sum = 0.0;
                for (int k = 0; k < nb; k++) sum += X[k * nb + i] * hevecs[j * nb + k];
                C_bas[j * nb + i] = sum;
            }
        }

        rb->U[l] = (double *)calloc((size_t)(nb * rb->m_q), sizeof(double));
        rb->H1[l] = (double *)calloc((size_t)(nb * nb), sizeof(double));
        for (int p = 0; p < nb; p++) {
            rb->H1[l][p * nb + p] = hevals[p];
            for (int q = 0; q < rb->m_q; q++) {
                double sum = 0.0;
                for (int i = 0; i < nb; i++) sum += C_bas[p * nb + i] * rb->B[off + i][q];
                rb->U[l][p * rb->m_q + q] = sum;
            }
        }

        free(S); free(H); free(sevals); free(sevecs);
        free(X); free(H_orth); free(T); free(hevals); free(hevecs); free(C_bas);
    }

    return 0;
}

static void free_radial_basis(RadialBasis *rb) {
    for (int l = 0; l <= L_BASIS_MAX; l++) {
        free(rb->U[l]);
        free(rb->H1[l]);
    }
}

/* Compute radial potential Z^k(b, d; r_q) on the quadrature grid in O(m_q) */
static void compute_Zk(const RadialBasis *rb, int k, const double *u_b,
                       const double *u_d, double *zk_q) {
    int mq = rb->m_q;
    double I_lo[NINT], I_hi[NINT];
    double rho[NINT * NQ];

    for (int q = 0; q < mq; q++) rho[q] = u_b[q] * u_d[q];

    /* Interval totals */
    for (int iv = 0; iv < NINT; iv++) {
        double s_lo = 0.0, s_hi = 0.0;
        for (int q = 0; q < NQ; q++) {
            int idx = iv * NQ + q;
            double r = rb->r_q[idx];
            double w = rb->w_q[idx];
            double rk = (k == 0) ? 1.0 : pow(r, k);
            double rkp1 = rk * r;
            s_lo += w * rk * rho[idx];
            s_hi += w * rho[idx] / rkp1;
        }
        I_lo[iv] = s_lo;
        I_hi[iv] = s_hi;
    }

    double pref_lo[NINT], suff_hi[NINT];
    double acc = 0.0;
    for (int iv = 0; iv < NINT; iv++) {
        pref_lo[iv] = acc;
        acc += I_lo[iv];
    }
    acc = 0.0;
    for (int iv = NINT - 1; iv >= 0; iv--) {
        suff_hi[iv] = acc;
        acc += I_hi[iv];
    }

    /* Fast local sub-quadrature using precomputed W_lo and W_hi */
    for (int iv = 0; iv < NINT; iv++) {
        const double *rp = &rho[iv * NQ];
        for (int q = 0; q < NQ; q++) {
            const double *wlo = rb->W_lo[k][iv][q];
            const double *whi = rb->W_hi[k][iv][q];
            double sum_lo = 0.0, sum_hi = 0.0;
            for (int p = 0; p < NQ; p++) {
                sum_lo += wlo[p] * rp[p];
                sum_hi += whi[p] * rp[p];
            }
            double rq = rb->r_q[iv * NQ + q];
            double rqk = (k == 0) ? 1.0 : pow(rq, k);
            zk_q[iv * NQ + q] = (pref_lo[iv] + sum_lo) / (rqk * rq)
                              + rqk * (suff_hi[iv] + sum_hi);
        }
    }
}

static double eval_Rk(const RadialBasis *rb, int k, const double *u_a,
                      const double *u_c, const double *zk_bd) {
    double sum = 0.0;
    for (int q = 0; q < rb->m_q; q++) {
        sum += rb->w_q[q] * u_a[q] * u_c[q] * zk_bd[q];
    }
    return sum;
}

/*----------------------------------------------------------------------
 * Initial AOC-HF (Average of Configuration Hartree-Fock) in B-spline basis
 *----------------------------------------------------------------------*/
typedef struct {
    int n_sh;
    int n_qn[MAX_SH];
    int l_qn[MAX_SH];
    double occ[MAX_SH];
    int is_core[MAX_SH];
    double *C[L_BASIS_MAX + 1]; /* nb x nb orthogonal coeff matrix in U[l] */
    double eig_hf[MAX_SH];
    double e_hf;
} HFState;

static int solve_aoc_hf(const RadialBasis *rb, int nc, int nv,
                        const int *n_in, const int *l_in, const double *f_in,
                        HFState *hf) {
    memset(hf, 0, sizeof(*hf));
    int mq = rb->m_q;

    /* Order shells per l so principal quantum number ordering matches n_in */
    hf->n_sh = nc + nv;
    for (int i = 0; i < hf->n_sh; i++) {
        hf->n_qn[i] = n_in[i];
        hf->l_qn[i] = l_in[i];
        hf->occ[i] = f_in[i];
        hf->is_core[i] = (i < nc) ? 1 : 0;
    }

    for (int l = 0; l <= L_BASIS_MAX; l++) {
        int nb = rb->n_basis[l];
        hf->C[l] = (double *)calloc((size_t)(nb * nb), sizeof(double));
        for (int p = 0; p < nb; p++) hf->C[l][p * nb + p] = 1.0;
    }

    /* Map shell i -> index within its l channel (sorted by energy/order) */
    int sh_idx_in_l[MAX_SH];
    int cnt_l[L_BASIS_MAX + 1];
    memset(cnt_l, 0, sizeof(cnt_l));
    for (int i = 0; i < hf->n_sh; i++) {
        int l = hf->l_qn[i];
        sh_idx_in_l[i] = cnt_l[l]++;
    }

    double *u_sh[MAX_SH];
    for (int i = 0; i < hf->n_sh; i++) u_sh[i] = (double *)malloc((size_t)mq * sizeof(double));

    double *zk = (double *)malloc((size_t)mq * sizeof(double));
    double *v_dir = (double *)malloc((size_t)mq * sizeof(double));
    double *F_prev[L_BASIS_MAX + 1];
    for (int l = 0; l <= L_BASIS_MAX; l++) {
        int nb = rb->n_basis[l];
        F_prev[l] = (double *)calloc((size_t)(nb * nb), sizeof(double));
    }

    double e_old = 0.0;
    for (int it = 0; it < 60; it++) {
        /* Build current radial orbitals on quadrature grid */
        for (int i = 0; i < hf->n_sh; i++) {
            int l = hf->l_qn[i];
            int nb = rb->n_basis[l];
            int p = sh_idx_in_l[i];
            for (int q = 0; q < mq; q++) {
                double s = 0.0;
                for (int b = 0; b < nb; b++) s += hf->C[l][p * nb + b] * rb->U[l][b * mq + q];
                u_sh[i][q] = s;
            }
        }

        /* Total direct potential Y^0_tot */
        memset(v_dir, 0, (size_t)mq * sizeof(double));
        for (int j = 0; j < hf->n_sh; j++) {
            if (hf->occ[j] <= 0.0) continue;
            compute_Zk(rb, 0, u_sh[j], u_sh[j], zk);
            for (int q = 0; q < mq; q++) v_dir[q] += hf->occ[j] * zk[q];
        }

        double mix = (it == 0) ? 1.0 : 0.65;
        for (int l = 0; l <= L_BASIS_MAX; l++) {
            int nb = rb->n_basis[l];
            double *F = (double *)calloc((size_t)(nb * nb), sizeof(double));
            double *evals = (double *)malloc((size_t)nb * sizeof(double));
            double *evecs = (double *)malloc((size_t)(nb * nb) * sizeof(double));

            /* H1 + direct */
            for (int a = 0; a < nb; a++) {
                F[a * nb + a] += rb->H1[l][a * nb + a];
                for (int b = 0; b <= a; b++) {
                    double val = 0.0;
                    for (int q = 0; q < mq; q++) {
                        val += rb->w_q[q] * rb->U[l][a * mq + q] * rb->U[l][b * mq + q] * v_dir[q];
                    }
                    F[b * nb + a] += val;
                    if (b != a) F[a * nb + b] += val;
                }
            }

            /* AOC exchange: -sum_j occ_j * sum_k 0.5 * (3j(l,k,lj;0,0,0))^2 * R^k(a,j; j,b)
             * Note: for a singly-occupied shell (fj <= 1.0) in the same l, remove full self-Coulomb */
            for (int j = 0; j < hf->n_sh; j++) {
                double fj = hf->occ[j];
                if (fj <= 0.0) continue;
                int lj = hf->l_qn[j];
                for (int k = abs(l - lj); k <= l + lj; k += 2) {
                    double w0 = wigner3j(l, k, lj, 0, 0, 0);
                    if (w0 == 0.0) continue;
                    double c_ex = -0.5 * fj * w0 * w0;
                    if (l == lj && k == 0 && fj <= 1.0 + 1.0e-8) {
                        c_ex = -fj * w0 * w0; /* exact self-Coulomb cancellation for 1e open shell */
                    }
                    for (int a = 0; a < nb; a++) {
                        compute_Zk(rb, k, &rb->U[l][a * mq], u_sh[j], zk);
                        for (int b = 0; b <= a; b++) {
                            double rk = eval_Rk(rb, k, u_sh[j], &rb->U[l][b * mq], zk);
                            double val = c_ex * rk;
                            F[b * nb + a] += val;
                            if (b != a) F[a * nb + b] += val;
                        }
                    }
                }
            }

            if (it > 0) {
                for (int m = 0; m < nb * nb; m++) {
                    F[m] = mix * F[m] + (1.0 - mix) * F_prev[l][m];
                }
            }
            memcpy(F_prev[l], F, (size_t)(nb * nb) * sizeof(double));

            diag_sym_full(nb, F, evals, evecs);
            for (int p = 0; p < nb; p++) {
                for (int a = 0; a < nb; a++) hf->C[l][p * nb + a] = evecs[p * nb + a];
            }
            for (int i = 0; i < hf->n_sh; i++) {
                if (hf->l_qn[i] == l) {
                    hf->eig_hf[i] = evals[sh_idx_in_l[i]];
                }
            }

            free(F); free(evals); free(evecs);
        }

            /* Compute total AOC-HF energy for convergence check */
        double e_tot = 0.0;
        for (int i = 0; i < hf->n_sh; i++) {
            if (hf->occ[i] <= 0.0) continue;
            int l = hf->l_qn[i];
            int nb = rb->n_basis[l];
            int p = sh_idx_in_l[i];
            double h1_i = 0.0;
            for (int a = 0; a < nb; a++) h1_i += hf->C[l][p * nb + a] * hf->C[l][p * nb + a] * rb->H1[l][a * nb + a];
            e_tot += 0.5 * hf->occ[i] * (h1_i + hf->eig_hf[i]);
        }
        hf->e_hf = e_tot;
        if (it > 4 && fabs(e_tot - e_old) < 1.0e-10) break;
        e_old = e_tot;
    }

    for (int i = 0; i < hf->n_sh; i++) free(u_sh[i]);
    free(zk); free(v_dir);
    for (int l = 0; l <= L_BASIS_MAX; l++) free(F_prev[l]);

    /* Replace neutral-atom diffuse virtuals with compact V^{N_core} virtuals
     * orthogonal to the occupied HF shells in each l channel, so MCSCF correlation
     * starts inside the valence region rather than on diffuse box-state saddle points */
    double *u_core[MAX_SH];
    for (int i = 0; i < nc; i++) {
        u_core[i] = (double *)malloc((size_t)mq * sizeof(double));
        int l = hf->l_qn[i], nb = rb->n_basis[l], p = sh_idx_in_l[i];
        for (int q = 0; q < mq; q++) {
            double s = 0.0;
            for (int b = 0; b < nb; b++) s += hf->C[l][p * nb + b] * rb->U[l][b * mq + q];
            u_core[i][q] = s;
        }
    }
    double *v_core_dir = (double *)calloc((size_t)mq, sizeof(double));
    double *zk_c = (double *)malloc((size_t)mq * sizeof(double));
    for (int c = 0; c < nc; c++) {
        compute_Zk(rb, 0, u_core[c], u_core[c], zk_c);
        for (int q = 0; q < mq; q++) v_core_dir[q] += hf->occ[c] * zk_c[q];
    }
    for (int l = 0; l <= L_BASIS_MAX; l++) {
        int n_occ_l = 0;
        for (int i = 0; i < hf->n_sh; i++) {
            if (hf->l_qn[i] == l && hf->occ[i] > 0.01) n_occ_l++;
        }
        int nb = rb->n_basis[l];
        int nvirt = nb - n_occ_l;
        if (nvirt <= 1) continue;
        double *Fcore = (double *)calloc((size_t)(nb * nb), sizeof(double));
        for (int a = 0; a < nb; a++) {
            Fcore[a * nb + a] += rb->H1[l][a * nb + a];
            for (int b = 0; b <= a; b++) {
                double val = 0.0;
                for (int q = 0; q < mq; q++) {
                    val += rb->w_q[q] * rb->U[l][a * mq + q] * rb->U[l][b * mq + q] * v_core_dir[q];
                }
                Fcore[b * nb + a] += val;
                if (b != a) Fcore[a * nb + b] += val;
            }
        }
        for (int c = 0; c < nc; c++) {
            int lc = hf->l_qn[c];
            double fc = hf->occ[c];
            for (int k = abs(l - lc); k <= l + lc; k += 2) {
                double w0 = wigner3j(l, k, lc, 0, 0, 0);
                if (w0 == 0.0) continue;
                double c_ex = -0.5 * fc * w0 * w0;
                for (int a = 0; a < nb; a++) {
                    compute_Zk(rb, k, &rb->U[l][a * mq], u_core[c], zk_c);
                    for (int b = 0; b <= a; b++) {
                        double val = c_ex * eval_Rk(rb, k, u_core[c], &rb->U[l][b * mq], zk_c);
                        Fcore[b * nb + a] += val;
                        if (b != a) Fcore[a * nb + b] += val;
                    }
                }
            }
        }
        /* Transform Fcore into current C[l] basis and diagonalize ONLY the virtual block [n_occ_l..nb-1] */
        double *T = (double *)calloc((size_t)(nb * nvirt), sizeof(double));
        double *Fv = (double *)calloc((size_t)(nvirt * nvirt), sizeof(double));
        double *vevals = (double *)malloc((size_t)nvirt * sizeof(double));
        double *vevecs = (double *)malloc((size_t)(nvirt * nvirt) * sizeof(double));
        for (int a = 0; a < nb; a++) {
            for (int iv = 0; iv < nvirt; iv++) {
                int p = n_occ_l + iv;
                double s = 0.0;
                for (int b = 0; b < nb; b++) s += Fcore[a * nb + b] * hf->C[l][p * nb + b];
                T[iv * nb + a] = s;
            }
        }
        for (int iv = 0; iv < nvirt; iv++) {
            int pi = n_occ_l + iv;
            for (int jv = 0; jv <= iv; jv++) {
                double s = 0.0;
                for (int a = 0; a < nb; a++) s += hf->C[l][pi * nb + a] * T[jv * nb + a];
                Fv[jv * nvirt + iv] = Fv[iv * nvirt + jv] = s;
            }
        }
        if (diag_sym_full(nvirt, Fv, vevals, vevecs) == 0) {
            double *C_new_v = (double *)calloc((size_t)(nvirt * nb), sizeof(double));
            for (int iv = 0; iv < nvirt; iv++) {
                for (int b = 0; b < nb; b++) {
                    double s = 0.0;
                    for (int jv = 0; jv < nvirt; jv++) {
                        s += vevecs[iv * nvirt + jv] * hf->C[l][(n_occ_l + jv) * nb + b];
                    }
                    C_new_v[iv * nb + b] = s;
                }
            }
            for (int iv = 0; iv < nvirt; iv++) {
                memcpy(&hf->C[l][(n_occ_l + iv) * nb], &C_new_v[iv * nb], (size_t)nb * sizeof(double));
            }
            free(C_new_v);
        }
        free(Fcore); free(T); free(Fv); free(vevals); free(vevecs);
    }
    for (int i = 0; i < nc; i++) free(u_core[i]);
    free(v_core_dir); free(zk_c);
    return 0;
}

/*----------------------------------------------------------------------
 * Slater-Determinant CI + Orbital-Rotation MCSCF
 *----------------------------------------------------------------------*/
typedef struct {
    uint64_t a;
    uint64_t b;
} Det;

typedef struct {
    int n_orb;          /* spatial (n,l) shells included in CI (core + active) */
    int n_core_sh;      /* frozen core shells in CI (still optimized in MCSCF!) */
    int n_act_sh;       /* active shells in CI */
    int n_sp;           /* active spatial (n,l,m) orbitals <= 64 */
    int sp_sh[MAX_SPATIAL];
    int sp_l[MAX_SPATIAL];
    int sp_m[MAX_SPATIAL];

    int n_act_e;
    int n_alpha;
    int n_beta;
    int target_ML;
    int target_twoS;

    int n_det;
    Det *dets;
    double *ci_vec;
    double e_total;
} CIState;

static void generate_dets_rec(int sp_idx, int n_sp, int rem_a, int rem_b,
                              int cur_ml, int target_ml,
                              const int *sp_m, uint64_t ma, uint64_t mb,
                              int max_exc, const uint64_t *ref_a, const uint64_t *ref_b, int n_ref,
                              Det *out, int *n_det, int cap) {
    if (rem_a == 0 && rem_b == 0) {
        if (cur_ml != target_ml) return;
        if (max_exc >= 0) {
            int ok = 0;
            for (int r = 0; r < n_ref; r++) {
                int da = __builtin_popcountll(ma ^ ref_a[r]) / 2;
                int db = __builtin_popcountll(mb ^ ref_b[r]) / 2;
                if (da + db <= max_exc) { ok = 1; break; }
            }
            if (!ok) return;
        }
        if (*n_det < cap) {
            out[*n_det].a = ma;
            out[*n_det].b = mb;
        }
        (*n_det)++;
        return;
    }
    if (sp_idx >= n_sp) return;
    int rem_slots = n_sp - sp_idx;
    if (rem_a > rem_slots || rem_b > rem_slots) return;

    /* Branch: occupy alpha, beta, both, or neither */
    int m = sp_m[sp_idx];
    uint64_t bit = 1ULL << sp_idx;

    if (rem_a > 0 && rem_b > 0) {
        generate_dets_rec(sp_idx + 1, n_sp, rem_a - 1, rem_b - 1,
                          cur_ml + 2 * m, target_ml, sp_m, ma | bit, mb | bit,
                          max_exc, ref_a, ref_b, n_ref, out, n_det, cap);
    }
    if (rem_a > 0) {
        generate_dets_rec(sp_idx + 1, n_sp, rem_a - 1, rem_b,
                          cur_ml + m, target_ml, sp_m, ma | bit, mb,
                          max_exc, ref_a, ref_b, n_ref, out, n_det, cap);
    }
    if (rem_b > 0) {
        generate_dets_rec(sp_idx + 1, n_sp, rem_a, rem_b - 1,
                          cur_ml + m, target_ml, sp_m, ma, mb | bit,
                          max_exc, ref_a, ref_b, n_ref, out, n_det, cap);
    }
    generate_dets_rec(sp_idx + 1, n_sp, rem_a, rem_b,
                      cur_ml, target_ml, sp_m, ma, mb,
                      max_exc, ref_a, ref_b, n_ref, out, n_det, cap);
}

static int parity_between(uint64_t mask, int p, int q) {
    if (p == q) return 1;
    int lo = (p < q) ? p : q;
    int hi = (p < q) ? q : p;
    uint64_t between = mask & (((1ULL << hi) - 1ULL) ^ ((1ULL << (lo + 1)) - 1ULL));
    return (__builtin_popcountll(between) & 1) ? -1 : 1;
}

/* Determine Hund's rule ground-state (ML, 2S) for a set of valence shell occupations */
static void hund_term(int n_val_sh, const int *l_sh, const double *f_sh,
                      int *out_ml, int *out_twoS) {
    int ml = 0, twoS = 0;
    for (int s = 0; s < n_val_sh; s++) {
        int l = l_sh[s];
        int ne = (int)llround(f_sh[s]);
        int cap = 2 * l + 1;
        if (ne <= 0 || ne >= 2 * cap) continue;
        if (ne <= cap) {
            twoS += ne;
            for (int k = 0; k < ne; k++) ml += (l - k);
        } else {
            int nh = 2 * cap - ne;
            twoS += nh;
            for (int k = 0; k < nh; k++) ml += (l - k);
        }
    }
    *out_ml = ml;
    *out_twoS = twoS;
}

/* Evaluate CI + 1-RDM + k-multipole 2-RDM given radial orbitals u_sh[0..n_orb-1] */
static int eval_ci_and_rdms(const RadialBasis *rb, CIState *ci,
                            double * const *u_sh, const int *sh_l,
                            const double * const *C_l, const int *sh_pos_in_l,
                            double *out_e, double *gamma_sh, double *gamma_k2) {
    int n_orb = ci->n_orb;
    int n_core = ci->n_core_sh;
    int n_sp = ci->n_sp;
    int mq = rb->m_q;

    /* 1. Compute 1-electron integrals I_sh[a, b] and 2-electron R^k[a, b, c, d] */
    double I_sh[MAX_SH][MAX_SH];
    memset(I_sh, 0, sizeof(I_sh));
    for (int a = 0; a < n_orb; a++) {
        int la = sh_l[a];
        int nb = rb->n_basis[la];
        int pa = sh_pos_in_l[a];
        for (int b = 0; b <= a; b++) {
            if (sh_l[b] != la) continue;
            int pb = sh_pos_in_l[b];
            double sum = 0.0;
            for (int k = 0; k < nb; k++) {
                sum += C_l[la][pa * nb + k] * C_l[la][pb * nb + k] * rb->H1[la][k * nb + k];
            }
            I_sh[a][b] = I_sh[b][a] = sum;
        }
    }

    int max_l = 0;
    for (int a = 0; a < n_orb; a++) if (sh_l[a] > max_l) max_l = sh_l[a];
    int k_max = 2 * max_l;

    /* R^k(a, b, c, d) = int u_a(1) u_c(1) r_<^k/r_>^{k+1} u_b(2) u_d(2) */
    size_t r_sz = (size_t)(k_max + 1) * n_orb * n_orb * n_orb * n_orb;
    double *Rk = (double *)calloc(r_sz, sizeof(double));
    double *zk = (double *)malloc((size_t)mq * sizeof(double));
    if (!Rk || !zk) { free(Rk); free(zk); return -1; }

    #define RK(k, a, b, c, d) Rk[((((size_t)(k) * n_orb + (a)) * n_orb + (b)) * n_orb + (c)) * n_orb + (d)]

    for (int k = 0; k <= k_max; k++) {
        for (int b = 0; b < n_orb; b++) {
            for (int d = 0; d <= b; d++) {
                if (((sh_l[b] + sh_l[d] + k) & 1) != 0) continue;
                if (k < abs(sh_l[b] - sh_l[d]) || k > sh_l[b] + sh_l[d]) continue;
                compute_Zk(rb, k, u_sh[b], u_sh[d], zk);
                for (int a = 0; a < n_orb; a++) {
                    for (int c = 0; c <= a; c++) {
                        if (((sh_l[a] + sh_l[c] + k) & 1) != 0) continue;
                        if (k < abs(sh_l[a] - sh_l[c]) || k > sh_l[a] + sh_l[c]) continue;
                        double val = eval_Rk(rb, k, u_sh[a], u_sh[c], zk);
                        RK(k, a, b, c, d) = val;
                        RK(k, c, b, a, d) = val;
                        RK(k, a, d, c, b) = val;
                        RK(k, c, d, a, b) = val;
                    }
                }
            }
        }
    }
    free(zk);

    /* 2. Frozen-core energy + core-active effective 1-electron operator */
    double e_core = 0.0;
    for (int c = 0; c < n_core; c++) {
        int lc = sh_l[c];
        double fc = 2.0 * (2 * lc + 1);
        e_core += fc * I_sh[c][c];
        for (int d = 0; d < n_core; d++) {
            int ld = sh_l[d];
            double fd = 2.0 * (2 * ld + 1);
            e_core += 0.5 * fc * fd * RK(0, c, d, c, d);
            for (int k = abs(lc - ld); k <= lc + ld; k += 2) {
                double w0 = wigner3j(lc, k, ld, 0, 0, 0);
                e_core -= (2 * lc + 1) * (2 * ld + 1) * w0 * w0 * RK(k, c, d, d, c);
            }
        }
    }

    double H_eff[MAX_SH][MAX_SH];
    memcpy(H_eff, I_sh, sizeof(H_eff));
    for (int a = n_core; a < n_orb; a++) {
        int la = sh_l[a];
        for (int b = n_core; b <= a; b++) {
            if (sh_l[b] != la) continue;
            double v = 0.0;
            for (int c = 0; c < n_core; c++) {
                int lc = sh_l[c];
                double fc = 2.0 * (2 * lc + 1);
                v += fc * RK(0, a, c, b, c);
                for (int k = abs(la - lc); k <= la + lc; k += 2) {
                    double w0 = wigner3j(la, k, lc, 0, 0, 0);
                    v -= (2 * lc + 1) * w0 * w0 * RK(k, a, c, c, b);
                }
            }
            H_eff[a][b] += v;
            if (b != a) H_eff[b][a] += v;
        }
    }

    /* Precompute spatial 2-electron integrals <p q | r s> in active m-basis */
    double *eri = (double *)calloc((size_t)n_sp * n_sp * n_sp * n_sp, sizeof(double));
    if (!eri) { free(Rk); return -1; }
    #define ERI(p, q, r, s) eri[(((size_t)(p) * n_sp + (q)) * n_sp + (r)) * n_sp + (s)]

    for (int p = 0; p < n_sp; p++) {
        int ap = ci->sp_sh[p], lp = ci->sp_l[p], mp = ci->sp_m[p];
        for (int r = 0; r < n_sp; r++) {
            int ar = ci->sp_sh[r], lr = ci->sp_l[r], mr = ci->sp_m[r];
            for (int q = 0; q < n_sp; q++) {
                int aq = ci->sp_sh[q], lq = ci->sp_l[q], mq = ci->sp_m[q];
                for (int s = 0; s < n_sp; s++) {
                    int as = ci->sp_sh[s], ls = ci->sp_l[s], ms = ci->sp_m[s];
                    if (mp + mq != mr + ms) continue;
                    double val = 0.0;
                    int kmin = abs(lp - lr);
                    if (abs(lq - ls) > kmin) kmin = abs(lq - ls);
                    int kmax = lp + lr;
                    if (lq + ls < kmax) kmax = lq + ls;
                    for (int k = kmin; k <= kmax; k++) {
                        double c1 = gaunt_ck(lp, mp, k, lr, mr);
                        if (c1 == 0.0) continue;
                        double c2 = gaunt_ck(ls, ms, k, lq, mq);
                        if (c2 == 0.0) continue;
                        val += c1 * c2 * RK(k, ap, aq, ar, as);
                    }
                    ERI(p, q, r, s) = val;
                }
            }
        }
    }

    /* 3. Build CI Hamiltonian matrix */
    int nd = ci->n_det;
    double *H_ci = (double *)calloc((size_t)nd * nd, sizeof(double));
    double *evals = (double *)malloc((size_t)nd * sizeof(double));
    if (!H_ci || !evals) { free(H_ci); free(evals); free(eri); free(Rk); return -1; }

    for (int I = 0; I < nd; I++) {
        uint64_t Ia = ci->dets[I].a, Ib = ci->dets[I].b;
        /* Diagonal */
        double hd = e_core;
        for (int p = 0; p < n_sp; p++) {
            int ap = ci->sp_sh[p];
            int oa = (int)((Ia >> p) & 1ULL);
            int ob = (int)((Ib >> p) & 1ULL);
            if (oa) hd += H_eff[ap][ap];
            if (ob) hd += H_eff[ap][ap];
            for (int q = p + 1; q < n_sp; q++) {
                int oa2 = (int)((Ia >> q) & 1ULL);
                int ob2 = (int)((Ib >> q) & 1ULL);
                if (oa && oa2) hd += ERI(p, q, p, q) - ERI(p, q, q, p);
                if (ob && ob2) hd += ERI(p, q, p, q) - ERI(p, q, q, p);
            }
            for (int q = 0; q < n_sp; q++) {
                if (oa && ((Ib >> q) & 1ULL)) hd += ERI(p, q, p, q);
            }
        }
        H_ci[I * nd + I] = hd;

        /* Off-diagonals (J < I) */
        for (int J = 0; J < I; J++) {
            uint64_t Ja = ci->dets[J].a, Jb = ci->dets[J].b;
            uint64_t da = Ia ^ Ja, db = Ib ^ Jb;
            int na = __builtin_popcountll(da) / 2;
            int nb_d = __builtin_popcountll(db) / 2;
            if (na + nb_d > 2) continue;

            double val = 0.0;
            if (na == 1 && nb_d == 0) {
                int p = __builtin_ctzll(Ia & da);
                int r = __builtin_ctzll(Ja & da);
                int sgn = parity_between(Ia, p, r);
                if (ci->sp_l[p] == ci->sp_l[r] && ci->sp_m[p] == ci->sp_m[r]) {
                    val += H_eff[ci->sp_sh[p]][ci->sp_sh[r]];
                }
                uint64_t comm_a = Ia & Ja;
                for (int q = 0; q < n_sp; q++) {
                    if ((comm_a >> q) & 1ULL) val += ERI(p, q, r, q) - ERI(p, q, q, r);
                    if ((Ib >> q) & 1ULL)     val += ERI(p, q, r, q);
                }
                val *= sgn;
            } else if (na == 0 && nb_d == 1) {
                int p = __builtin_ctzll(Ib & db);
                int r = __builtin_ctzll(Jb & db);
                int sgn = parity_between(Ib, p, r);
                if (ci->sp_l[p] == ci->sp_l[r] && ci->sp_m[p] == ci->sp_m[r]) {
                    val += H_eff[ci->sp_sh[p]][ci->sp_sh[r]];
                }
                uint64_t comm_b = Ib & Jb;
                for (int q = 0; q < n_sp; q++) {
                    if ((comm_b >> q) & 1ULL) val += ERI(p, q, r, q) - ERI(p, q, q, r);
                    if ((Ia >> q) & 1ULL)     val += ERI(p, q, r, q);
                }
                val *= sgn;
            } else if (na == 2 && nb_d == 0) {
                uint64_t x1 = Ia & da, x2 = Ja & da;
                int p = __builtin_ctzll(x1);
                int q = __builtin_ctzll(x1 ^ (1ULL << p));
                int r = __builtin_ctzll(x2);
                int s = __builtin_ctzll(x2 ^ (1ULL << r));
                int sgn = parity_between(Ia, p, r) * parity_between(Ia ^ (1ULL << p) ^ (1ULL << r), q, s);
                val = sgn * (ERI(p, q, r, s) - ERI(p, q, s, r));
            } else if (na == 0 && nb_d == 2) {
                uint64_t x1 = Ib & db, x2 = Jb & db;
                int p = __builtin_ctzll(x1);
                int q = __builtin_ctzll(x1 ^ (1ULL << p));
                int r = __builtin_ctzll(x2);
                int s = __builtin_ctzll(x2 ^ (1ULL << r));
                int sgn = parity_between(Ib, p, r) * parity_between(Ib ^ (1ULL << p) ^ (1ULL << r), q, s);
                val = sgn * (ERI(p, q, r, s) - ERI(p, q, s, r));
            } else if (na == 1 && nb_d == 1) {
                int p = __builtin_ctzll(Ia & da);
                int r = __builtin_ctzll(Ja & da);
                int q = __builtin_ctzll(Ib & db);
                int s = __builtin_ctzll(Jb & db);
                int sgn = parity_between(Ia, p, r) * parity_between(Ib, q, s);
                val = sgn * ERI(p, q, r, s);
            }
            H_ci[I * nd + J] = H_ci[J * nd + I] = val;
        }
    }

    if (diag_ci_lowest(nd, H_ci, &evals[0], ci->ci_vec) != 0) {
        free(H_ci); free(evals); free(eri); free(Rk);
        return -1;
    }
    *out_e = evals[0];
    ci->e_total = evals[0];

    /* 4. If RDMs requested, build active 1-RDM & 2-RDM and expand with frozen core */
    if (gamma_sh && gamma_k2) {
        memset(gamma_sh, 0, (size_t)(n_orb * n_orb) * sizeof(double));
        size_t gk_sz = (size_t)(k_max + 1) * n_orb * n_orb * n_orb * n_orb;
        memset(gamma_k2, 0, gk_sz * sizeof(double));
        #define GK2(k, a, b, c, d) gamma_k2[((((size_t)(k) * n_orb + (a)) * n_orb + (b)) * n_orb + (c)) * n_orb + (d)]

        double *g1_sp = (double *)calloc((size_t)(n_sp * n_sp), sizeof(double));
        double *g2_sp = (double *)calloc((size_t)n_sp * n_sp * n_sp * n_sp, sizeof(double));
        #define G2SP(p, q, r, s) g2_sp[(((size_t)(p) * n_sp + (q)) * n_sp + (r)) * n_sp + (s)]

        const double *cv = ci->ci_vec;
        for (int I = 0; I < nd; I++) {
            uint64_t Ia = ci->dets[I].a, Ib = ci->dets[I].b;
            double cI = cv[I];
            if (fabs(cI) < 1.0e-15) continue;
            double wII = cI * cI;

            for (int p = 0; p < n_sp; p++) {
                int oa = (int)((Ia >> p) & 1ULL);
                int ob = (int)((Ib >> p) & 1ULL);
                if (oa) g1_sp[p * n_sp + p] += wII;
                if (ob) g1_sp[p * n_sp + p] += wII;
                for (int q = 0; q < n_sp; q++) {
                    if (p != q) {
                        int oa2 = (int)((Ia >> q) & 1ULL);
                        int ob2 = (int)((Ib >> q) & 1ULL);
                        if (oa && oa2) { G2SP(p, q, p, q) += 0.5 * wII; G2SP(p, q, q, p) -= 0.5 * wII; }
                        if (ob && ob2) { G2SP(p, q, p, q) += 0.5 * wII; G2SP(p, q, q, p) -= 0.5 * wII; }
                    }
                    if (oa && ((Ib >> q) & 1ULL)) G2SP(p, q, p, q) += 0.5 * wII;
                    if (ob && ((Ia >> q) & 1ULL)) G2SP(p, q, p, q) += 0.5 * wII;
                }
            }

            for (int J = 0; J < I; J++) {
                double cJ = cv[J];
                if (fabs(cJ) < 1.0e-15) continue;
                double wIJ = cI * cJ;
                uint64_t Ja = ci->dets[J].a, Jb = ci->dets[J].b;
                uint64_t da = Ia ^ Ja, db = Ib ^ Jb;
                int na = __builtin_popcountll(da) / 2;
                int nb_d = __builtin_popcountll(db) / 2;
                if (na + nb_d > 2) continue;

                if (na == 1 && nb_d == 0) {
                    int p = __builtin_ctzll(Ia & da);
                    int r = __builtin_ctzll(Ja & da);
                    double sw = parity_between(Ia, p, r) * wIJ;
                    g1_sp[p * n_sp + r] += sw;
                    g1_sp[r * n_sp + p] += sw;
                    uint64_t comm_a = Ia & Ja;
                    for (int q = 0; q < n_sp; q++) {
                        if ((comm_a >> q) & 1ULL) {
                            G2SP(p, q, r, q) += 0.5 * sw; G2SP(r, q, p, q) += 0.5 * sw;
                            G2SP(q, p, q, r) += 0.5 * sw; G2SP(q, r, q, p) += 0.5 * sw;
                            G2SP(p, q, q, r) -= 0.5 * sw; G2SP(q, r, p, q) -= 0.5 * sw;
                            G2SP(q, p, r, q) -= 0.5 * sw; G2SP(r, q, q, p) -= 0.5 * sw;
                        }
                        if ((Ib >> q) & 1ULL) {
                            G2SP(p, q, r, q) += 0.5 * sw; G2SP(r, q, p, q) += 0.5 * sw;
                            G2SP(q, p, q, r) += 0.5 * sw; G2SP(q, r, q, p) += 0.5 * sw;
                        }
                    }
                } else if (na == 0 && nb_d == 1) {
                    int p = __builtin_ctzll(Ib & db);
                    int r = __builtin_ctzll(Jb & db);
                    double sw = parity_between(Ib, p, r) * wIJ;
                    g1_sp[p * n_sp + r] += sw;
                    g1_sp[r * n_sp + p] += sw;
                    uint64_t comm_b = Ib & Jb;
                    for (int q = 0; q < n_sp; q++) {
                        if ((comm_b >> q) & 1ULL) {
                            G2SP(p, q, r, q) += 0.5 * sw; G2SP(r, q, p, q) += 0.5 * sw;
                            G2SP(q, p, q, r) += 0.5 * sw; G2SP(q, r, q, p) += 0.5 * sw;
                            G2SP(p, q, q, r) -= 0.5 * sw; G2SP(q, r, p, q) -= 0.5 * sw;
                            G2SP(q, p, r, q) -= 0.5 * sw; G2SP(r, q, q, p) -= 0.5 * sw;
                        }
                        if ((Ia >> q) & 1ULL) {
                            G2SP(p, q, r, q) += 0.5 * sw; G2SP(r, q, p, q) += 0.5 * sw;
                            G2SP(q, p, q, r) += 0.5 * sw; G2SP(q, r, q, p) += 0.5 * sw;
                        }
                    }
                } else if (na == 2 && nb_d == 0) {
                    uint64_t x1 = Ia & da, x2 = Ja & da;
                    int p = __builtin_ctzll(x1);
                    int q = __builtin_ctzll(x1 ^ (1ULL << p));
                    int r = __builtin_ctzll(x2);
                    int s = __builtin_ctzll(x2 ^ (1ULL << r));
                    double sw = parity_between(Ia, p, r) *
                                parity_between(Ia ^ (1ULL << p) ^ (1ULL << r), q, s) * wIJ;
                    G2SP(p, q, r, s) += 0.5 * sw; G2SP(q, p, s, r) += 0.5 * sw;
                    G2SP(r, s, p, q) += 0.5 * sw; G2SP(s, r, q, p) += 0.5 * sw;
                    G2SP(p, q, s, r) -= 0.5 * sw; G2SP(q, p, r, s) -= 0.5 * sw;
                    G2SP(s, r, p, q) -= 0.5 * sw; G2SP(r, s, q, p) -= 0.5 * sw;
                } else if (na == 0 && nb_d == 2) {
                    uint64_t x1 = Ib & db, x2 = Jb & db;
                    int p = __builtin_ctzll(x1);
                    int q = __builtin_ctzll(x1 ^ (1ULL << p));
                    int r = __builtin_ctzll(x2);
                    int s = __builtin_ctzll(x2 ^ (1ULL << r));
                    double sw = parity_between(Ib, p, r) *
                                parity_between(Ib ^ (1ULL << p) ^ (1ULL << r), q, s) * wIJ;
                    G2SP(p, q, r, s) += 0.5 * sw; G2SP(q, p, s, r) += 0.5 * sw;
                    G2SP(r, s, p, q) += 0.5 * sw; G2SP(s, r, q, p) += 0.5 * sw;
                    G2SP(p, q, s, r) -= 0.5 * sw; G2SP(q, p, r, s) -= 0.5 * sw;
                    G2SP(s, r, p, q) -= 0.5 * sw; G2SP(r, s, q, p) -= 0.5 * sw;
                } else if (na == 1 && nb_d == 1) {
                    int p = __builtin_ctzll(Ia & da);
                    int r = __builtin_ctzll(Ja & da);
                    int q = __builtin_ctzll(Ib & db);
                    int s = __builtin_ctzll(Jb & db);
                    double sw = parity_between(Ia, p, r) * parity_between(Ib, q, s) * wIJ;
                    G2SP(p, q, r, s) += 0.5 * sw; G2SP(q, p, s, r) += 0.5 * sw;
                    G2SP(r, s, p, q) += 0.5 * sw; G2SP(s, r, q, p) += 0.5 * sw;
                }
            }
        }

        /* Contract active spatial m-RDMs into radial-shell RDMs */
        for (int p = 0; p < n_sp; p++) {
            int ap = ci->sp_sh[p], mp = ci->sp_m[p];
            for (int r = 0; r < n_sp; r++) {
                int ar = ci->sp_sh[r], mr = ci->sp_m[r];
                if (ci->sp_l[p] == ci->sp_l[r] && mp == mr) {
                    gamma_sh[ap * n_orb + ar] += g1_sp[p * n_sp + r];
                }
            }
        }

        for (int p = 0; p < n_sp; p++) {
            int ap = ci->sp_sh[p], lp = ci->sp_l[p], mp = ci->sp_m[p];
            for (int q = 0; q < n_sp; q++) {
                int aq = ci->sp_sh[q], lq = ci->sp_l[q], mq = ci->sp_m[q];
                for (int r = 0; r < n_sp; r++) {
                    int ar = ci->sp_sh[r], lr = ci->sp_l[r], mr = ci->sp_m[r];
                    for (int s = 0; s < n_sp; s++) {
                        int as = ci->sp_sh[s], ls = ci->sp_l[s], ms = ci->sp_m[s];
                        if (mp + mq != mr + ms) continue;
                        double g2v = G2SP(p, q, r, s);
                        if (fabs(g2v) < 1.0e-16) continue;
                        int kmin = abs(lp - lr);
                        if (abs(lq - ls) > kmin) kmin = abs(lq - ls);
                        int kmax = lp + lr;
                        if (lq + ls < kmax) kmax = lq + ls;
                        for (int k = kmin; k <= kmax; k++) {
                            double c1 = gaunt_ck(lp, mp, k, lr, mr);
                            if (c1 == 0.0) continue;
                            double c2 = gaunt_ck(ls, ms, k, lq, mq);
                            if (c2 == 0.0) continue;
                            GK2(k, ap, aq, ar, as) += g2v * c1 * c2;
                        }
                    }
                }
            }
        }

        /* Add frozen core 1-RDM and core-core / core-active 2-RDM contributions */
        for (int c = 0; c < n_core; c++) {
            int lc = sh_l[c];
            double fc = 2.0 * (2 * lc + 1);
            gamma_sh[c * n_orb + c] = fc;

            for (int d = 0; d < n_core; d++) {
                int ld = sh_l[d];
                double fd = 2.0 * (2 * ld + 1);
                GK2(0, c, d, c, d) += 0.5 * fc * fd;
                for (int k = abs(lc - ld); k <= lc + ld; k += 2) {
                    double w0 = wigner3j(lc, k, ld, 0, 0, 0);
                    GK2(k, c, d, d, c) -= (2 * lc + 1) * (2 * ld + 1) * w0 * w0;
                }
            }

            /* Core-active interactions */
            for (int a = n_core; a < n_orb; a++) {
                int la = sh_l[a];
                for (int b = n_core; b < n_orb; b++) {
                    if (sh_l[b] != la) continue;
                    double gab = gamma_sh[a * n_orb + b];
                    if (fabs(gab) < 1.0e-16) continue;
                    GK2(0, a, c, b, c) += 0.5 * fc * gab;
                    GK2(0, c, a, c, b) += 0.5 * fc * gab;
                    for (int k = abs(la - lc); k <= la + lc; k += 2) {
                        double w0 = wigner3j(la, k, lc, 0, 0, 0);
                        double cx = -(2 * lc + 1) * w0 * w0 * gab;
                        GK2(k, a, c, c, b) += 0.5 * cx;
                        GK2(k, c, a, b, c) += 0.5 * cx;
                    }
                }
            }
        }

        free(g1_sp);
        free(g2_sp);
        #undef G2SP
    }

    free(eri);
    free(Rk);
    #undef RK
    #undef ERI
    #undef GK2
    return 0;
}

/* Fast fixed-CI energy evaluation using current RDMs (for backtracking line search) */
static double eval_fixed_ci_energy(const RadialBasis *rb, int n_orb,
                                   double * const *u_sh, const int *sh_l,
                                   const double * const *C_l, const int *sh_pos_in_l,
                                   const double *gamma_sh, const double *gamma_k2) {
    int mq = rb->m_q;
    double e_tot = 0.0;

    for (int a = 0; a < n_orb; a++) {
        int la = sh_l[a], nb = rb->n_basis[la], pa = sh_pos_in_l[a];
        for (int b = 0; b < n_orb; b++) {
            if (sh_l[b] != la) continue;
            double gab = gamma_sh[a * n_orb + b];
            if (fabs(gab) < 1.0e-15) continue;
            int pb = sh_pos_in_l[b];
            double i_ab = 0.0;
            for (int k = 0; k < nb; k++) {
                i_ab += C_l[la][pa * nb + k] * C_l[la][pb * nb + k] * rb->H1[la][k * nb + k];
            }
            e_tot += gab * i_ab;
        }
    }

    int max_l = 0;
    for (int a = 0; a < n_orb; a++) if (sh_l[a] > max_l) max_l = sh_l[a];
    int k_max = 2 * max_l;
    double *zk = (double *)malloc((size_t)mq * sizeof(double));
    #define GK2F(k, a, b, c, d) gamma_k2[((((size_t)(k) * n_orb + (a)) * n_orb + (b)) * n_orb + (c)) * n_orb + (d)]

    for (int k = 0; k <= k_max; k++) {
        for (int b = 0; b < n_orb; b++) {
            for (int d = 0; d <= b; d++) {
                if (((sh_l[b] + sh_l[d] + k) & 1) != 0) continue;
                if (k < abs(sh_l[b] - sh_l[d]) || k > sh_l[b] + sh_l[d]) continue;
                int any = 0;
                for (int a = 0; a < n_orb && !any; a++) {
                    for (int c = 0; c < n_orb; c++) {
                        if (fabs(GK2F(k, a, b, c, d)) > 1.0e-15 ||
                            (b != d && fabs(GK2F(k, a, d, c, b)) > 1.0e-15)) {
                            any = 1; break;
                        }
                    }
                }
                if (!any) continue;
                compute_Zk(rb, k, u_sh[b], u_sh[d], zk);
                for (int a = 0; a < n_orb; a++) {
                    for (int c = 0; c <= a; c++) {
                        if (((sh_l[a] + sh_l[c] + k) & 1) != 0) continue;
                        if (k < abs(sh_l[a] - sh_l[c]) || k > sh_l[a] + sh_l[c]) continue;
                        double w = GK2F(k, a, b, c, d);
                        if (a != c) w += GK2F(k, c, b, a, d);
                        if (b != d) {
                            w += GK2F(k, a, d, c, b);
                            if (a != c) w += GK2F(k, c, d, a, b);
                        }
                        if (fabs(w) < 1.0e-15) continue;
                        e_tot += w * eval_Rk(rb, k, u_sh[a], u_sh[c], zk);
                    }
                }
            }
        }
    }
    free(zk);
    #undef GK2F
    return e_tot;
}

/* Cayley orthogonal transform: C_new = M * C_old where M = (I + 0.5*K)(I - 0.5*K)^{-1} */
static void apply_cayley(int nb, const double *C_old, const double *K, double *C_new) {
    /* Solve (I - 0.5*K) * M = (I + 0.5*K) using simple Gaussian elimination */
    double *A = (double *)malloc((size_t)(nb * nb) * sizeof(double));
    double *B = (double *)malloc((size_t)(nb * nb) * sizeof(double));
    for (int i = 0; i < nb; i++) {
        for (int j = 0; j < nb; j++) {
            double id = (i == j) ? 1.0 : 0.0;
            A[i * nb + j] = id - 0.5 * K[i * nb + j];
            B[i * nb + j] = id + 0.5 * K[i * nb + j];
        }
    }
    for (int p = 0; p < nb; p++) {
        int piv = p;
        double mx = fabs(A[p * nb + p]);
        for (int i = p + 1; i < nb; i++) {
            if (fabs(A[i * nb + p]) > mx) { mx = fabs(A[i * nb + p]); piv = i; }
        }
        if (piv != p) {
            for (int j = 0; j < nb; j++) {
                double t = A[p * nb + j]; A[p * nb + j] = A[piv * nb + j]; A[piv * nb + j] = t;
                t = B[p * nb + j]; B[p * nb + j] = B[piv * nb + j]; B[piv * nb + j] = t;
            }
        }
        double inv = 1.0 / A[p * nb + p];
        for (int j = p; j < nb; j++) A[p * nb + j] *= inv;
        for (int j = 0; j < nb; j++) B[p * nb + j] *= inv;
        for (int i = 0; i < nb; i++) {
            if (i == p) continue;
            double f = A[i * nb + p];
            if (f == 0.0) continue;
            for (int j = p; j < nb; j++) A[i * nb + j] -= f * A[p * nb + j];
            for (int j = 0; j < nb; j++) B[i * nb + j] -= f * B[p * nb + j];
        }
    }
    /* C_new[p, a] = sum_k B[p, k] * C_old[k, a] */
    for (int p = 0; p < nb; p++) {
        for (int a = 0; a < nb; a++) {
            double s = 0.0;
            for (int k = 0; k < nb; k++) s += B[p * nb + k] * C_old[k * nb + a];
            C_new[p * nb + a] = s;
        }
    }
    free(A);
    free(B);
}

/* Build active/CI space and run orbital-optimized MCSCF */
typedef struct {
    int n_sh_tot;
    int sh_n[MAX_SH];
    int sh_l[MAX_SH];
    double sh_occ_in[MAX_SH];
    double sh_eig_hf[MAX_SH];
    double sh_nat_occ[MAX_SH];
    double sh_fock_eig[MAX_SH];
    double sh_ekt[MAX_SH];
    double e_hf;
    double e_mcscf;
    double e_corr;
    int n_det;
    int target_ML;
    int target_twoS;
    int iters;
    double grad_norm;
} MCSCFResult;

static int run_mcscf_state(const RadialBasis *rb, int nc, int nv,
                           const int *n_in, const int *l_in, const double *f_in,
                           int n_act_corr_shells, const int *corr_n, const int *corr_l,
                           int override_ML, int override_twoS, int do_orb_opt,
                           int single_config_only, MCSCFResult *res) {
    memset(res, 0, sizeof(*res));
    HFState hf;
    if (solve_aoc_hf(rb, nc, nv, n_in, l_in, f_in, &hf) != 0) return -1;

    int mq = rb->m_q;
    int n_orb = nc + nv + n_act_corr_shells;
    if (n_orb > MAX_SH) n_orb = MAX_SH;

    int sh_n[MAX_SH], sh_l[MAX_SH], sh_pos[MAX_SH];
    int cnt_l[L_BASIS_MAX + 1];
    memset(cnt_l, 0, sizeof(cnt_l));
    for (int i = 0; i < nc + nv; i++) {
        sh_n[i] = n_in[i];
        sh_l[i] = l_in[i];
        sh_pos[i] = cnt_l[sh_l[i]]++;
    }
    for (int i = 0; i < n_act_corr_shells; i++) {
        int idx = nc + nv + i;
        if (idx >= n_orb) break;
        sh_n[idx] = corr_n[i];
        sh_l[idx] = corr_l[i];
        sh_pos[idx] = cnt_l[sh_l[idx]]++;
    }

    CIState ci;
    memset(&ci, 0, sizeof(ci));
    ci.n_orb = n_orb;
    ci.n_core_sh = nc;
    ci.n_act_sh = n_orb - nc;

    /* Count active electrons */
    int n_act_e = 0;
    for (int i = nc; i < nc + nv; i++) n_act_e += (int)llround(f_in[i]);
    ci.n_act_e = n_act_e;

    if (override_twoS >= 0) {
        ci.target_ML = override_ML;
        ci.target_twoS = override_twoS;
    } else {
        hund_term(nv, &l_in[nc], &f_in[nc], &ci.target_ML, &ci.target_twoS);
    }
    ci.n_alpha = (ci.n_act_e + ci.target_twoS) / 2;
    ci.n_beta = ci.n_act_e - ci.n_alpha;

    int sp = 0;
    for (int s = nc; s < n_orb; s++) {
        int l = sh_l[s];
        for (int m = -l; m <= l; m++) {
            if (sp >= MAX_SPATIAL) break;
            ci.sp_sh[sp] = s;
            ci.sp_l[sp] = l;
            ci.sp_m[sp] = m;
            sp++;
        }
    }
    ci.n_sp = sp;

    /* Build minimal valence reference determinants (in first nv valence shells) for MR-CISD fallback */
    int n_val_sp = 0;
    for (int s = nc; s < nc + nv; s++) n_val_sp += 2 * sh_l[s] + 1;
    Det ref_dets[128];
    int n_ref = 0;
    generate_dets_rec(0, n_val_sp, ci.n_alpha, ci.n_beta, 0, ci.target_ML,
                      ci.sp_m, 0ULL, 0ULL, -1, NULL, NULL, 0, ref_dets, &n_ref, 128);
    if (single_config_only && n_ref > 0) {
        int keep = 0;
        for (int r = 0; r < n_ref; r++) {
            int ok = 1;
            int sp_off = 0;
            for (int s = nc; s < nc + nv; s++) {
                int cap = 2 * sh_l[s] + 1;
                uint64_t smask = ((1ULL << cap) - 1ULL) << sp_off;
                int occ_s = __builtin_popcountll(ref_dets[r].a & smask) +
                            __builtin_popcountll(ref_dets[r].b & smask);
                if (occ_s != (int)llround(f_in[s])) { ok = 0; break; }
                sp_off += cap;
            }
            if (ok) ref_dets[keep++] = ref_dets[r];
        }
        if (keep > 0) n_ref = keep;
    }
    uint64_t ref_a[128], ref_b[128];
    for (int r = 0; r < n_ref; r++) { ref_a[r] = ref_dets[r].a; ref_b[r] = ref_dets[r].b; }

    /* Try Full CAS first (or 0-excitation single-config if requested); if > MAX_DET, MR-CISD */
    ci.dets = (Det *)malloc((size_t)MAX_DET * sizeof(Det));
    if (!ci.dets) return -1;
    int nd_count = 0;
    if (single_config_only) {
        for (int r = 0; r < n_ref && r < MAX_DET; r++) ci.dets[nd_count++] = ref_dets[r];
    } else {
        generate_dets_rec(0, ci.n_sp, ci.n_alpha, ci.n_beta, 0, ci.target_ML,
                          ci.sp_m, 0ULL, 0ULL, -1, NULL, NULL, 0, ci.dets, &nd_count, MAX_DET);
        if (nd_count > MAX_DET || nd_count == 0) {
            nd_count = 0;
            generate_dets_rec(0, ci.n_sp, ci.n_alpha, ci.n_beta, 0, ci.target_ML,
                              ci.sp_m, 0ULL, 0ULL, 2, ref_a, ref_b, n_ref, ci.dets, &nd_count, MAX_DET);
        }
    }
    if (nd_count > MAX_DET) nd_count = MAX_DET;
    ci.n_det = nd_count;
    ci.ci_vec = (double *)calloc((size_t)ci.n_det, sizeof(double));

    double *C_l[L_BASIS_MAX + 1], *C_try[L_BASIS_MAX + 1], *K_l[L_BASIS_MAX + 1];
    for (int l = 0; l <= L_BASIS_MAX; l++) {
        int nb = rb->n_basis[l];
        C_l[l] = (double *)malloc((size_t)(nb * nb) * sizeof(double));
        C_try[l] = (double *)malloc((size_t)(nb * nb) * sizeof(double));
        K_l[l] = (double *)calloc((size_t)(nb * nb), sizeof(double));
        memcpy(C_l[l], hf.C[l], (size_t)(nb * nb) * sizeof(double));
    }

    double *u_sh[MAX_SH];
    for (int i = 0; i < n_orb; i++) u_sh[i] = (double *)malloc((size_t)mq * sizeof(double));

    int max_l = 0;
    for (int a = 0; a < n_orb; a++) if (sh_l[a] > max_l) max_l = sh_l[a];
    int k_max = 2 * max_l;

    double *gamma_sh = (double *)calloc((size_t)(n_orb * n_orb), sizeof(double));
    double *gamma_k2 = (double *)calloc((size_t)(k_max + 1) * n_orb * n_orb * n_orb * n_orb, sizeof(double));
    #define GK2(k, a, b, c, d) gamma_k2[((((size_t)(k) * n_orb + (a)) * n_orb + (b)) * n_orb + (c)) * n_orb + (d)]

    double e_cur = 0.0, g_norm = 0.0;
    int max_macro = do_orb_opt ? 25 : 1;
    double step_scale = 0.5;
    int it_done = 0;

    for (int macro = 0; macro < max_macro; macro++) {
        it_done = macro + 1;
        for (int i = 0; i < n_orb; i++) {
            int l = sh_l[i], nb = rb->n_basis[l], p = sh_pos[i];
            for (int q = 0; q < mq; q++) {
                double s = 0.0;
                for (int b = 0; b < nb; b++) s += C_l[l][p * nb + b] * rb->U[l][b * mq + q];
                u_sh[i][q] = s;
            }
        }

        if (eval_ci_and_rdms(rb, &ci, u_sh, sh_l, (const double * const *)C_l,
                             sh_pos, &e_cur, gamma_sh, gamma_k2) != 0) break;
        if (!do_orb_opt) break;

        /* Build generalized Fock matrix F_gen[p, q] for p in shells, q in full nb basis */
        g_norm = 0.0;
        double *zk = (double *)malloc((size_t)mq * sizeof(double));

        for (int l = 0; l <= max_l; l++) {
            int nb = rb->n_basis[l];
            int n_sh_l = cnt_l[l];
            memset(K_l[l], 0, (size_t)(nb * nb) * sizeof(double));
            if (n_sh_l == 0) continue;

            /* List shell indices belonging to channel l */
            int sh_list[MAX_SH];
            int idx_l = 0;
            for (int i = 0; i < n_orb; i++) {
                if (sh_l[i] == l) sh_list[idx_l++] = i;
            }

            /* F_gen[p_local, q_basis] for p_local = 0..n_sh_l-1, q_basis = 0..nb-1 */
            double *Fgen = (double *)calloc((size_t)(n_sh_l * nb), sizeof(double));
            double *U_l_cur = (double *)malloc((size_t)(nb * mq) * sizeof(double));
            for (int q = 0; q < nb; q++) {
                for (int x = 0; x < mq; x++) {
                    double s = 0.0;
                    for (int b = 0; b < nb; b++) s += C_l[l][q * nb + b] * rb->U[l][b * mq + x];
                    U_l_cur[q * mq + x] = s;
                }
            }

            /* 1-electron part */
            for (int ip = 0; ip < n_sh_l; ip++) {
                int p = sh_list[ip];
                for (int ib = 0; ib < n_sh_l; ib++) {
                    int b = sh_list[ib];
                    double gpb = gamma_sh[p * n_orb + b];
                    if (fabs(gpb) < 1.0e-15) continue;
                    for (int q = 0; q < nb; q++) {
                        double i_qb = 0.0;
                        for (int k = 0; k < nb; k++) {
                            i_qb += C_l[l][q * nb + k] * C_l[l][ib * nb + k] * rb->H1[l][k * nb + k];
                        }
                        Fgen[ip * nb + q] += gpb * i_qb;
                    }
                }
            }

            /* 2-electron part: precontract X_2e[ip](r_q) = 2 * sum_{b,c,d,k} GK2(k,p,b,c,d) * u_c(r_q) * Z^k(b,d; r_q) */
            double *X2e = (double *)calloc((size_t)(n_sh_l * mq), sizeof(double));
            for (int b = 0; b < n_orb; b++) {
                for (int d = 0; d < n_orb; d++) {
                    for (int k = abs(sh_l[b] - sh_l[d]); k <= sh_l[b] + sh_l[d]; k += 2) {
                        int any = 0;
                        for (int ip = 0; ip < n_sh_l && !any; ip++) {
                            int p = sh_list[ip];
                            for (int c = 0; c < n_orb; c++) {
                                if (((l + sh_l[c] + k) & 1) == 0 &&
                                    k >= abs(l - sh_l[c]) && k <= l + sh_l[c] &&
                                    fabs(GK2(k, p, b, c, d)) > 1.0e-15) {
                                    any = 1; break;
                                }
                            }
                        }
                        if (!any) continue;
                        compute_Zk(rb, k, u_sh[b], u_sh[d], zk);
                        for (int c = 0; c < n_orb; c++) {
                            if (((l + sh_l[c] + k) & 1) != 0) continue;
                            if (k < abs(l - sh_l[c]) || k > l + sh_l[c]) continue;
                            for (int ip = 0; ip < n_sh_l; ip++) {
                                int p = sh_list[ip];
                                double gk = GK2(k, p, b, c, d);
                                if (fabs(gk) < 1.0e-15) continue;
                                double fac = 2.0 * gk;
                                double *xp = &X2e[ip * mq];
                                const double *uc = u_sh[c];
                                for (int x = 0; x < mq; x++) xp[x] += fac * uc[x] * zk[x];
                            }
                        }
                    }
                }
            }
            for (int ip = 0; ip < n_sh_l; ip++) {
                const double *xp = &X2e[ip * mq];
                for (int q = 0; q < nb; q++) {
                    const double *uq = &U_l_cur[q * mq];
                    double s = 0.0;
                    for (int x = 0; x < mq; x++) s += rb->w_q[x] * uq[x] * xp[x];
                    Fgen[ip * nb + q] += s;
                }
            }
            free(X2e);

            /* Orbital gradient g_{pq} = 2 * (Fgen[p,q] - Fgen[q,p]) with q >= n_sh_l -> Fgen[q,p]=0 */
            for (int ip = 0; ip < n_sh_l; ip++) {
                double gp_occ = gamma_sh[sh_list[ip] * n_orb + sh_list[ip]];
                for (int q = ip + 1; q < nb; q++) {
                    double fq = (q < n_sh_l) ? Fgen[q * nb + ip] : 0.0;
                    double grad = 2.0 * (Fgen[ip * nb + q] - fq);
                    double gq_occ = (q < n_sh_l) ? gamma_sh[sh_list[q] * n_orb + sh_list[q]] : 0.0;
                    double ag = fabs(grad);
                    if (ag > g_norm) g_norm = ag;

                    /* Preconditioned step with Fock energy denominator */
                    double eps_p = 0.0, eps_q = 0.0;
                    for (int k = 0; k < nb; k++) {
                        eps_p += C_l[l][ip * nb + k] * C_l[l][ip * nb + k] * rb->H1[l][k * nb + k];
                        eps_q += C_l[l][q  * nb + k] * C_l[l][q  * nb + k] * rb->H1[l][k * nb + k];
                    }
                    double h_diag = 2.0 * fabs(gp_occ - gq_occ) * fabs(eps_q - eps_p) + 0.5 * (gp_occ + gq_occ);
                    if (h_diag < 0.25) h_diag = 0.25;
                    double k_step = -grad / h_diag;
                    if (k_step > 0.25) k_step = 0.25;
                    if (k_step < -0.25) k_step = -0.25;
                    K_l[l][ip * nb + q] = k_step;
                    K_l[l][q * nb + ip] = -k_step;
                }
            }

            free(Fgen);
            free(U_l_cur);
        }
        free(zk);

        if (g_norm < 1.0e-5) break;

        /* Backtracking line search with Cayley orthogonal updates */
        double alpha = step_scale;
        int accepted = 0;
        for (int ls = 0; ls < 12; ls++) {
            for (int l = 0; l <= L_BASIS_MAX; l++) {
                int nb = rb->n_basis[l];
                double *K_sc = (double *)malloc((size_t)(nb * nb) * sizeof(double));
                for (int m = 0; m < nb * nb; m++) K_sc[m] = alpha * K_l[l][m];
                apply_cayley(nb, C_l[l], K_sc, C_try[l]);
                free(K_sc);
            }
            for (int i = 0; i < n_orb; i++) {
                int l = sh_l[i], nb = rb->n_basis[l], p = sh_pos[i];
                for (int q = 0; q < mq; q++) {
                    double s = 0.0;
                    for (int b = 0; b < nb; b++) s += C_try[l][p * nb + b] * rb->U[l][b * mq + q];
                    u_sh[i][q] = s;
                }
            }
            double e_try = eval_fixed_ci_energy(rb, n_orb, u_sh, sh_l,
                                                (const double * const *)C_try,
                                                sh_pos, gamma_sh, gamma_k2);
            if (e_try <= e_cur + 1.0e-12) {
                for (int l = 0; l <= L_BASIS_MAX; l++) {
                    int nb = rb->n_basis[l];
                    memcpy(C_l[l], C_try[l], (size_t)(nb * nb) * sizeof(double));
                }
                if (fabs(e_cur - e_try) < 1.0e-8 && g_norm < 5.0e-4) {
                    e_cur = e_try;
                    accepted = 1;
                    macro = max_macro; /* converged */
                    break;
                }
                e_cur = e_try;
                if (ls == 0 && step_scale < 1.0) step_scale *= 1.25;
                accepted = 1;
                break;
            }
            alpha *= 0.5;
        }
        if (!accepted) break;
    }

    /* Final CI & RDMs to compute Natural Orbitals, Generalized Fock levels, and EKT IPs */
    for (int i = 0; i < n_orb; i++) {
        int l = sh_l[i], nb = rb->n_basis[l], p = sh_pos[i];
        for (int q = 0; q < mq; q++) {
            double s = 0.0;
            for (int b = 0; b < nb; b++) s += C_l[l][p * nb + b] * rb->U[l][b * mq + q];
            u_sh[i][q] = s;
        }
    }
    eval_ci_and_rdms(rb, &ci, u_sh, sh_l, (const double * const *)C_l,
                     sh_pos, &e_cur, gamma_sh, gamma_k2);

    /* Compute shell-to-shell Generalized Fock matrix Fgen_sh[p, q] for EKT & Fock eigenvalues */
    double *Fsh = (double *)calloc((size_t)(n_orb * n_orb), sizeof(double));
    double *zk = (double *)malloc((size_t)mq * sizeof(double));
    for (int a = 0; a < n_orb; a++) {
        int la = sh_l[a], nb = rb->n_basis[la], pa = sh_pos[a];
        for (int b = 0; b < n_orb; b++) {
            if (sh_l[b] != la) continue;
            double g_ab = 0.0;
            for (int x = 0; x < n_orb; x++) {
                if (sh_l[x] != la) continue;
                int px = sh_pos[x], pb = sh_pos[b];
                double i_bx = 0.0;
                for (int r = 0; r < nb; r++) i_bx += C_l[la][pb * nb + r] * C_l[la][px * nb + r] * rb->H1[la][r * nb + r];
                g_ab += gamma_sh[a * n_orb + x] * i_bx;
            }
            Fsh[a * n_orb + b] += g_ab;
        }
    }
    for (int b = 0; b < n_orb; b++) {
        for (int d = 0; d < n_orb; d++) {
            for (int k = abs(sh_l[b] - sh_l[d]); k <= sh_l[b] + sh_l[d]; k += 2) {
                compute_Zk(rb, k, u_sh[b], u_sh[d], zk);
                for (int a = 0; a < n_orb; a++) {
                    int la = sh_l[a];
                    for (int q = 0; q < n_orb; q++) {
                        if (sh_l[q] != la) continue;
                        for (int c = 0; c < n_orb; c++) {
                            if (((la + sh_l[c] + k) & 1) != 0) continue;
                            if (k < abs(la - sh_l[c]) || k > la + sh_l[c]) continue;
                            double gk = GK2(k, a, b, c, d);
                            if (fabs(gk) < 1.0e-15) continue;
                            double r_q = eval_Rk(rb, k, u_sh[q], u_sh[c], zk);
                            Fsh[a * n_orb + q] += 2.0 * gk * r_q;
                        }
                    }
                }
            }
        }
    }
    free(zk);

    /* Per-l channel Natural Orbitals + EKT (generalized eigenvalue Fsh * v = e * gamma * v) */
    for (int l = 0; l <= max_l; l++) {
        int m_l = cnt_l[l];
        if (m_l == 0) continue;
        int sh_list[MAX_SH];
        int idx_l = 0;
        for (int i = 0; i < n_orb; i++) if (sh_l[i] == l) sh_list[idx_l++] = i;

        double *Gsub = (double *)calloc((size_t)(m_l * m_l), sizeof(double));
        double *Fsub = (double *)calloc((size_t)(m_l * m_l), sizeof(double));
        double *no_occ = (double *)malloc((size_t)m_l * sizeof(double));
        double *no_vec = (double *)malloc((size_t)(m_l * m_l) * sizeof(double));
        for (int i = 0; i < m_l; i++) {
            for (int j = 0; j < m_l; j++) {
                Gsub[j * m_l + i] = gamma_sh[sh_list[i] * n_orb + sh_list[j]];
                Fsub[j * m_l + i] = 0.5 * (Fsh[sh_list[i] * n_orb + sh_list[j]] +
                                           Fsh[sh_list[j] * n_orb + sh_list[i]]);
            }
        }
        diag_sym_full(m_l, Gsub, no_occ, no_vec);

        /* Notice dspevx returns eigenvalues in ascending order; keep primary occupied
         * natural orbitals (occ > 0.25) for EKT to avoid small-occupation intruder poles */
        int n_occ_no = 0;
        int idx_no[MAX_SH];
        for (int k = m_l - 1; k >= 0; k--) {
            if (no_occ[k] > 0.25) idx_no[n_occ_no++] = k;
        }

        if (n_occ_no > 0) {
            double *EKT_M = (double *)calloc((size_t)(n_occ_no * n_occ_no), sizeof(double));
            double *ekt_e = (double *)malloc((size_t)n_occ_no * sizeof(double));
            double *ekt_v = (double *)malloc((size_t)(n_occ_no * n_occ_no) * sizeof(double));
            for (int a = 0; a < n_occ_no; a++) {
                int ka = idx_no[a];
                for (int b = 0; b <= a; b++) {
                    int kb = idx_no[b];
                    double sum = 0.0;
                    for (int p = 0; p < m_l; p++) {
                        for (int q = 0; q < m_l; q++) {
                            sum += no_vec[ka * m_l + p] * Fsub[q * m_l + p] * no_vec[kb * m_l + q];
                        }
                    }
                    double val = sum / sqrt(no_occ[ka] * no_occ[kb]);
                    EKT_M[b * n_occ_no + a] = EKT_M[a * n_occ_no + b] = val;
                }
            }
            diag_sym_full(n_occ_no, EKT_M, ekt_e, ekt_v);

            /* Assign Fock diagonal, natural occ, and EKT back to shells in this l channel */
            int n_prim = 0;
            for (int i = 0; i < m_l; i++) if (sh_list[i] < nc + nv) n_prim++;
            for (int i = 0; i < m_l; i++) {
                int sh = sh_list[i];
                double g_ii = gamma_sh[sh * n_orb + sh];
                res->sh_fock_eig[sh] = (g_ii > 1.0e-8) ? Fsh[sh * n_orb + sh] / g_ii : 0.0;
                res->sh_nat_occ[sh] = no_occ[m_l - 1 - i];
                if (i < n_occ_no) res->sh_ekt[sh] = ekt_e[i];
            }
            (void)n_prim;
            free(EKT_M); free(ekt_e); free(ekt_v);
        }
        free(Gsub); free(Fsub); free(no_occ); free(no_vec);
    }

    res->n_sh_tot = n_orb;
    for (int i = 0; i < n_orb; i++) {
        res->sh_n[i] = sh_n[i];
        res->sh_l[i] = sh_l[i];
        res->sh_occ_in[i] = (i < nc + nv) ? f_in[i] : 0.0;
        res->sh_eig_hf[i] = (i < nc + nv) ? hf.eig_hf[i] : 0.0;
    }
    res->e_hf = hf.e_hf;
    res->e_mcscf = e_cur;
    res->e_corr = e_cur - hf.e_hf;
    res->n_det = ci.n_det;
    res->target_ML = ci.target_ML;
    res->target_twoS = ci.target_twoS;
    res->iters = it_done;
    res->grad_norm = g_norm;

    free(Fsh);
    free(gamma_sh);
    free(gamma_k2);
    free(ci.dets);
    free(ci.ci_vec);
    for (int i = 0; i < n_orb; i++) free(u_sh[i]);
    for (int l = 0; l <= L_BASIS_MAX; l++) {
        free(hf.C[l]);
        free(C_l[l]);
        free(C_try[l]);
        free(K_l[l]);
    }
    #undef GK2
    return 0;
}

/*----------------------------------------------------------------------
 * C entry point callable from Fortran (fhipp.x) or standalone mcscf.x
 *----------------------------------------------------------------------*/
void c_mcscf_verify(const double *z_in, const int *nc_in, const int *nv_in,
                    const int *n_arr, const int *l_arr, const double *f_arr,
                    int *n_sh_out, int *sh_n_out, int *sh_l_out,
                    double *sh_occ_out, double *sh_hf_out, double *sh_ekt_out,
                    double *sh_nat_out, double *sh_dmcscf_out,
                    double *e_hf_out, double *e_mcscf_out, double *e_corr_out,
                    int *n_det_out, int *ml_out, int *twos_out,
                    int *iters_out, int *ierr_out) {
    double z = *z_in;
    int nc = *nc_in, nv = *nv_in;

    RadialBasis rb;
    if (init_radial_basis(&rb, z) != 0) {
        *ierr_out = 1;
        return;
    }

    /* Build correlating virtual shells (at least 1 virtual per s, p, d beyond occupied shells) */
    int max_occ_n_for_l[5] = {0, 0, 0, 0, 0};
    int eff_nv_occ = 0;
    int eff_n[MAX_SH], eff_l[MAX_SH];
    double eff_f[MAX_SH];
    for (int i = 0; i < nc; i++) {
        eff_n[i] = n_arr[i];
        eff_l[i] = l_arr[i];
        eff_f[i] = f_arr[i];
        if (l_arr[i] <= 4 && n_arr[i] > max_occ_n_for_l[l_arr[i]]) {
            max_occ_n_for_l[l_arr[i]] = n_arr[i];
        }
    }
    for (int i = nc; i < nc + nv; i++) {
        if (f_arr[i] > 0.01) {
            eff_n[nc + eff_nv_occ] = n_arr[i];
            eff_l[nc + eff_nv_occ] = l_arr[i];
            eff_f[nc + eff_nv_occ] = f_arr[i];
            eff_nv_occ++;
            if (l_arr[i] <= 4 && n_arr[i] > max_occ_n_for_l[l_arr[i]]) {
                max_occ_n_for_l[l_arr[i]] = n_arr[i];
            }
        }
    }
    int corr_n[16], corr_l[16], n_corr = 0;
    for (int l = 0; l <= 2; l++) {
        int next_n = (max_occ_n_for_l[l] > l) ? max_occ_n_for_l[l] + 1 : l + 1;
        corr_n[n_corr] = next_n;
        corr_l[n_corr] = l;
        n_corr++;
    }

    /* Special case: 1-electron atom (H) -> no 2e correlation */
    double tot_e = 0.0;
    for (int i = 0; i < nc + nv; i++) tot_e += f_arr[i];

    int eff_nc = nc, eff_nv = eff_nv_occ;

    /* If tot_e <= 4 (e.g. Li, Be), correlate all electrons (core + valence) */
    if (tot_e <= 4.0 && nc > 0) {
        eff_nc = 0;
        eff_nv = nc + eff_nv_occ;
    }

    MCSCFResult res, rohf_res;
    int do_opt = (tot_e > 1.5) ? 1 : 0;
    if (tot_e <= 1.5) n_corr = 0;

    /* Exact LS-term ROHF reference (single-configuration orbital-optimized) */
    double e_rohf = 0.0;
    if (tot_e > 1.5 && run_mcscf_state(&rb, eff_nc, eff_nv, eff_n, eff_l, eff_f,
                                       0, NULL, NULL, -1, -1, 1, 1, &rohf_res) == 0) {
        e_rohf = rohf_res.e_mcscf;
    }

    if (run_mcscf_state(&rb, eff_nc, eff_nv, eff_n, eff_l, eff_f,
                        n_corr, corr_n, corr_l, -1, -1, do_opt, 0, &res) != 0) {
        free_radial_basis(&rb);
        *ierr_out = 1;
        return;
    }
    if (tot_e > 1.5 && e_rohf < 0.0) {
        res.e_hf = e_rohf;
        res.e_corr = res.e_mcscf - e_rohf;
        for (int i = 0; i < eff_nc + eff_nv; i++) res.sh_eig_hf[i] = rohf_res.sh_ekt[i];
    }

    *n_sh_out = nc + nv;
    for (int i = 0; i < nc + nv; i++) {
        sh_n_out[i] = n_arr[i];
        sh_l_out[i] = l_arr[i];
        sh_occ_out[i] = f_arr[i];
        sh_hf_out[i] = 0.0;
        sh_ekt_out[i] = 0.0;
        sh_nat_out[i] = 0.0;
        sh_dmcscf_out[i] = 0.0;
        for (int j = 0; j < eff_nc + eff_nv; j++) {
            if (eff_n[j] == n_arr[i] && eff_l[j] == l_arr[i]) {
                sh_hf_out[i] = res.sh_eig_hf[j];
                sh_ekt_out[i] = res.sh_ekt[j];
                sh_nat_out[i] = res.sh_nat_occ[j];
                break;
            }
        }
    }

    /* Compute Delta-MCSCF removal energies for each occupied valence shell where
     * removing 1 electron reaches the lowest state of its (ML, 2S) symmetry */
    for (int iv = nc; iv < nc + nv; iv++) {
        if (f_arr[iv] < 0.99) continue;
        if (tot_e <= 1.5) {
            sh_dmcscf_out[iv] = res.e_mcscf; /* H 1s -> 0 */
            continue;
        }
        int ion_n[MAX_SH], ion_l[MAX_SH];
        double ion_f[MAX_SH];
        int ion_nc = eff_nc, ion_nv = 0;
        for (int j = 0; j < nc + nv; j++) {
            double fj = f_arr[j] - ((j == iv) ? 1.0 : 0.0);
            if (j < eff_nc) {
                ion_n[j] = n_arr[j];
                ion_l[j] = l_arr[j];
                ion_f[j] = fj;
            } else if (fj > 0.01) {
                ion_n[eff_nc + ion_nv] = n_arr[j];
                ion_l[eff_nc + ion_nv] = l_arr[j];
                ion_f[eff_nc + ion_nv] = fj;
                ion_nv++;
            }
        }
        int ion_ml = 0, ion_twoS = 0;
        hund_term(ion_nv, &ion_l[ion_nc], &ion_f[ion_nc], &ion_ml, &ion_twoS);
        /* Avoid variational collapse if ion has an inner hole with same (ML, 2S) as a lower ion */
        int same_sym_lower = 0;
        if (iv < nc + nv - 1) {
            int g_ml = 0, g_twoS = 0;
            double g_f[MAX_SH];
            int g_l[MAX_SH], g_nv = 0;
            for (int j = eff_nc; j < nc + nv; j++) {
                double fj = f_arr[j] - ((j == nc + nv - 1) ? 1.0 : 0.0);
                if (fj > 0.01) { g_l[g_nv] = l_arr[j]; g_f[g_nv] = fj; g_nv++; }
            }
            hund_term(g_nv, g_l, g_f, &g_ml, &g_twoS);
            if (g_ml == ion_ml && g_twoS == ion_twoS) same_sym_lower = 1;
        }
        if (same_sym_lower) {
            sh_dmcscf_out[iv] = res.sh_ekt[iv];
            continue;
        }
        double ion_e_tot = 0.0;
        for (int j = 0; j < ion_nc + ion_nv; j++) ion_e_tot += ion_f[j];
        MCSCFResult ion_res;
        int ion_do_opt = (ion_e_tot > 1.5) ? 1 : 0;
        int ion_ncorr = (ion_e_tot > 1.5) ? n_corr : 0;
        if (ion_e_tot < 0.5) {
            ion_res.e_mcscf = 0.0;
        } else if (run_mcscf_state(&rb, ion_nc, ion_nv, ion_n, ion_l, ion_f,
                                   ion_ncorr, corr_n, corr_l,
                                   ion_ml, ion_twoS, ion_do_opt, 0, &ion_res) != 0) {
            continue;
        }
        sh_dmcscf_out[iv] = res.e_mcscf - ion_res.e_mcscf;
    }

    *e_hf_out = res.e_hf;
    *e_mcscf_out = res.e_mcscf;
    *e_corr_out = res.e_corr;
    *n_det_out = res.n_det;
    *ml_out = res.target_ML;
    *twos_out = res.target_twoS;
    *iters_out = res.iters;
    *ierr_out = 0;

    free_radial_basis(&rb);
}
