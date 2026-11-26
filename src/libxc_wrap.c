#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <xc.h>

#define MAX_LIBXC_FUNCS 2
#define PAIR_SCALE 10000
#define DENS_EPS 1.0e-15

static int cached_iexc = 0;
static int cached_nfunc = 0;
static xc_func_type cached_funcs[MAX_LIBXC_FUNCS];

static int cached_pol_iexc = 0;
static int cached_pol_nfunc = 0;
static xc_func_type cached_pol_funcs[MAX_LIBXC_FUNCS];

static int builtin_igr(int iexc) {
    switch (iexc) {
        case 4:
        case 5:
        case 6:
        case 9:
        case 10:
            return 1;
        default:
            return 0;
    }
}

static void decode_iexc(int iexc, int *id1, int *id2) {
    if (iexc >= 0) {
        *id1 = 0;
        *id2 = 0;
        return;
    }
    int v = -iexc;
    if (v >= PAIR_SCALE) {
        *id1 = v / PAIR_SCALE;
        *id2 = v % PAIR_SCALE;
    } else {
        *id1 = v;
        *id2 = 0;
    }
}

static const char *family_name(int fam) {
    switch (fam) {
        case XC_FAMILY_LDA:      return "LDA";
        case XC_FAMILY_GGA:      return "GGA";
        case XC_FAMILY_MGGA:     return "MGGA";
        case XC_FAMILY_LCA:      return "LCA";
        case XC_FAMILY_OEP:      return "OEP";
        case XC_FAMILY_HYB_LDA:  return "HYB_LDA";
        case XC_FAMILY_HYB_GGA:  return "HYB_GGA";
        case XC_FAMILY_HYB_MGGA: return "HYB_MGGA";
        default:                 return "UNKNOWN";
    }
}

static void clear_cache(void) {
    for (int i = 0; i < cached_nfunc; i++) {
        xc_func_end(&cached_funcs[i]);
    }
    cached_nfunc = 0;
    cached_iexc = 0;
}

static void clear_pol_cache(void) {
    for (int i = 0; i < cached_pol_nfunc; i++) {
        xc_func_end(&cached_pol_funcs[i]);
    }
    cached_pol_nfunc = 0;
    cached_pol_iexc = 0;
}

static void decode_pol_ids(int iexc, int *id1, int *id2) {
    if (iexc < 0) {
        decode_iexc(iexc, id1, id2);
        return;
    }
    switch (iexc) {
        case 1:  *id1 = 1; *id2 = 2;   break; /* LDA_X + LDA_C_WIGNER */
        case 2:  *id1 = 1; *id2 = 4;   break; /* LDA_X + LDA_C_HL */
        case 3:  *id1 = 1; *id2 = 9;   break; /* LDA_X + LDA_C_PZ */
        case 4:  *id1 = 109; *id2 = 134; break; /* GGA_X_PW91 + GGA_C_PW91 */
        case 5:  *id1 = 106; *id2 = 132; break; /* GGA_X_B88 + GGA_C_P86 */
        case 6:  *id1 = 101; *id2 = 130; break; /* GGA_X_PBE + GGA_C_PBE */
        case 8:  *id1 = 1; *id2 = 12;  break; /* LDA_X + LDA_C_PW */
        case 9:  *id1 = 106; *id2 = 131; break; /* GGA_X_B88 + GGA_C_LYP */
        case 10: *id1 = 109; *id2 = 131; break; /* GGA_X_PW91 + GGA_C_LYP */
        case 11: *id1 = 1; *id2 = 0;   break; /* LDA_X */
        default: *id1 = 1; *id2 = 12;  break;
    }
}

static int ensure_pol_init(int iexc, int *igr) {
    if (cached_pol_iexc == iexc && cached_pol_nfunc > 0) {
        int g = 0;
        for (int i = 0; i < cached_pol_nfunc; i++) {
            if (cached_pol_funcs[i].info->family == XC_FAMILY_GGA) g = 1;
        }
        *igr = g;
        return 0;
    }

    clear_pol_cache();

    int ids[MAX_LIBXC_FUNCS];
    decode_pol_ids(iexc, &ids[0], &ids[1]);

    int nfunc = (ids[1] > 0) ? 2 : 1;
    int g = 0;

    for (int i = 0; i < nfunc; i++) {
        if (ids[i] <= 0) {
            clear_pol_cache();
            return 1;
        }
        if (xc_func_init(&cached_pol_funcs[i], ids[i], XC_POLARIZED) != 0) {
            cached_pol_nfunc = i;
            clear_pol_cache();
            return 1;
        }
        cached_pol_nfunc = i + 1;

        const xc_func_info_type *info = cached_pol_funcs[i].info;
        int fam = info->family;
        if (fam != XC_FAMILY_LDA && fam != XC_FAMILY_GGA) {
            clear_pol_cache();
            return 1;
        }
        if (fam == XC_FAMILY_GGA) g = 1;
    }

    cached_pol_iexc = iexc;
    *igr = g;
    return 0;
}

static int ensure_init(int iexc, int *igr) {
    if (iexc >= 0) {
        *igr = builtin_igr(iexc);
        return 0;
    }

    if (cached_iexc == iexc && cached_nfunc > 0) {
        int g = 0;
        for (int i = 0; i < cached_nfunc; i++) {
            if (cached_funcs[i].info->family == XC_FAMILY_GGA) g = 1;
        }
        *igr = g;
        return 0;
    }

    clear_cache();

    int ids[MAX_LIBXC_FUNCS];
    decode_iexc(iexc, &ids[0], &ids[1]);

    int nfunc = (ids[1] > 0) ? 2 : 1;
    int g = 0;

    for (int i = 0; i < nfunc; i++) {
        if (ids[i] <= 0) {
            fprintf(stderr, "& libxc - invalid functional id: %d\n", ids[i]);
            clear_cache();
            return 1;
        }
        if (xc_func_init(&cached_funcs[i], ids[i], XC_UNPOLARIZED) != 0) {
            fprintf(stderr, "& libxc - unknown functional id: %d\n", ids[i]);
            cached_nfunc = i;
            clear_cache();
            return 1;
        }
        cached_nfunc = i + 1;

        const xc_func_info_type *info = cached_funcs[i].info;
        int fam = info->family;
        int kind = info->kind;
        int flags = info->flags;

        if (fam != XC_FAMILY_LDA && fam != XC_FAMILY_GGA) {
            fprintf(stderr,
                "& libxc - unsupported functional family %s for '%s' (id=%d).\n"
                "&         fhi98PP only supports local/semilocal LDA and GGA functionals.\n",
                family_name(fam), info->name, ids[i]);
            clear_cache();
            return 1;
        }
        if (kind == XC_KINETIC) {
            fprintf(stderr,
                "& libxc - kinetic functional '%s' (id=%d) cannot be used as XC.\n",
                info->name, ids[i]);
            clear_cache();
            return 1;
        }
        if (!(flags & XC_FLAGS_HAVE_EXC) || !(flags & XC_FLAGS_HAVE_VXC)) {
            fprintf(stderr,
                "& libxc - functional '%s' (id=%d) lacks EXC or VXC support.\n",
                info->name, ids[i]);
            clear_cache();
            return 1;
        }
        if (fam == XC_FAMILY_GGA) g = 1;
    }

    cached_iexc = iexc;
    *igr = g;
    return 0;
}

static int is_int_token(const char *s, int *val) {
    if (!s || !*s) return 0;
    const char *p = s;
    if (*p == '+' || *p == '-') p++;
    if (!isdigit((unsigned char)*p)) return 0;
    while (*p) {
        if (!isdigit((unsigned char)*p)) return 0;
        p++;
    }
    *val = atoi(s);
    return 1;
}

static int resolve_single_token(const char *tok) {
    int id = 0;
    if (is_int_token(tok, &id)) {
        return (id > 0) ? id : -1;
    }
    id = xc_functional_get_number(tok);
    return id;
}

static void write_fortran_str(char *dst, int dst_len, const char *src) {
    int slen = (int)strlen(src);
    int n = (slen < dst_len) ? slen : dst_len;
    if (n > 0) memcpy(dst, src, (size_t)n);
    for (int i = n; i < dst_len; i++) dst[i] = ' ';
}

static void format_label(int iexc, char *label, int label_len) {
    int id1 = 0, id2 = 0;
    decode_iexc(iexc, &id1, &id2);
    if (id1 <= 0) {
        write_fortran_str(label, label_len, "libxc: unknown");
        return;
    }
    char *n1 = xc_functional_get_name(id1);
    char *n2 = (id2 > 0) ? xc_functional_get_name(id2) : NULL;
    char buf[256];
    if (n2) {
        snprintf(buf, sizeof(buf), "libxc: %s+%s", n1 ? n1 : "?", n2);
    } else {
        snprintf(buf, sizeof(buf), "libxc: %s", n1 ? n1 : "?");
    }
    free(n1);
    free(n2);
    write_fortran_str(label, label_len, buf);
}

void c_xc_parse(const char *tok_in, int tok_len, int *iexc, int *igr,
                char *label, int label_len, int *ierr) {
    char tok[256];
    int n = (tok_len < (int)sizeof(tok) - 1) ? tok_len : (int)sizeof(tok) - 1;
    memcpy(tok, tok_in, (size_t)n);
    tok[n] = '\0';

    /* Trim leading/trailing whitespace and optional quotes */
    char *s = tok;
    while (*s && isspace((unsigned char)*s)) s++;
    int len = (int)strlen(s);
    while (len > 0 && isspace((unsigned char)s[len - 1])) s[--len] = '\0';
    if (len >= 2 && ((s[0] == '\'' && s[len - 1] == '\'') ||
                     (s[0] == '"'  && s[len - 1] == '"'))) {
        s[len - 1] = '\0';
        s++;
        len -= 2;
    }

    if (len == 0) {
        *ierr = 1;
        return;
    }

    /* Pure integer token */
    int ival = 0;
    if (is_int_token(s, &ival)) {
        if (ival == 0) ival = 8;
        if (ival >= 1 && ival <= 11) {
            *iexc = ival;
            *igr = builtin_igr(ival);
            *ierr = 0;
            return;
        }
        *iexc = (ival > 11) ? -ival : ival;
        if (ensure_init(*iexc, igr) != 0) {
            *ierr = 1;
            return;
        }
        format_label(*iexc, label, label_len);
        *ierr = 0;
        return;
    }

    /* Optional libxc: or xc: prefix (case-insensitive) */
    if (strncasecmp(s, "libxc:", 6) == 0) {
        s += 6;
    } else if (strncasecmp(s, "xc:", 3) == 0) {
        s += 3;
    }

    /* Split on '+', ',', or '/' into at most 2 parts */
    char *sep = strpbrk(s, "+,/");
    int id1 = -1, id2 = 0;
    if (sep == NULL) {
        id1 = resolve_single_token(s);
        if (id1 <= 0) {
            fprintf(stderr, "& libxc - unknown functional name/id: '%s'\n", s);
            *ierr = 1;
            return;
        }
        *iexc = -id1;
    } else {
        *sep = '\0';
        char *p1 = s;
        char *p2 = sep + 1;
        if (strpbrk(p2, "+,/") != NULL) {
            fprintf(stderr, "& libxc - at most 2 functionals (X+C) supported: '%s'\n", p2);
            *ierr = 1;
            return;
        }
        while (*p1 && isspace((unsigned char)*p1)) p1++;
        int l1 = (int)strlen(p1);
        while (l1 > 0 && isspace((unsigned char)p1[l1 - 1])) p1[--l1] = '\0';

        while (*p2 && isspace((unsigned char)*p2)) p2++;
        int l2 = (int)strlen(p2);
        while (l2 > 0 && isspace((unsigned char)p2[l2 - 1])) p2[--l2] = '\0';

        id1 = resolve_single_token(p1);
        id2 = resolve_single_token(p2);
        if (id1 <= 0) {
            fprintf(stderr, "& libxc - unknown functional name/id: '%s'\n", p1);
            *ierr = 1;
            return;
        }
        if (id2 <= 0) {
            fprintf(stderr, "& libxc - unknown functional name/id: '%s'\n", p2);
            *ierr = 1;
            return;
        }
        if (id1 >= PAIR_SCALE || id2 >= PAIR_SCALE) {
            fprintf(stderr, "& libxc - functional id >= %d out of encoding range\n", PAIR_SCALE);
            *ierr = 1;
            return;
        }
        *iexc = -(PAIR_SCALE * id1 + id2);
    }

    if (ensure_init(*iexc, igr) != 0) {
        *ierr = 1;
        return;
    }
    format_label(*iexc, label, label_len);
    *ierr = 0;
}

void c_xc_igr(int *iexc, int *igr, int *ierr) {
    *ierr = ensure_init(*iexc, igr);
}

void c_xc_label(int *iexc, char *label, int label_len) {
    format_label(*iexc, label, label_len);
}

void c_xc_eval(int *iexc_in, int *mmax_in, const double *r, const double *rho,
               const double *rhop, const double *rhopp, double *vpxc,
               double *dex, double *dec, int *ierr) {
    int iexc = *iexc_in;
    int mmax = *mmax_in;
    int igr = 0;

    if (ensure_init(iexc, &igr) != 0) {
        *ierr = 1;
        return;
    }

    for (int i = 0; i < mmax; i++) {
        vpxc[i] = 0.0;
        dex[i]  = 0.0;
        dec[i]  = 0.0;
    }

    if (mmax <= 0) {
        *ierr = 0;
        return;
    }

    const double pi4 = 16.0 * atan(1.0);

    int *act = (int *)malloc((size_t)mmax * sizeof(int));
    double *n_arr      = (double *)malloc((size_t)mmax * sizeof(double));
    double *sigma_arr  = (double *)malloc((size_t)mmax * sizeof(double));
    double *npp_arr    = (double *)malloc((size_t)mmax * sizeof(double));
    double *lapl_arr   = (double *)malloc((size_t)mmax * sizeof(double));
    double *zk         = (double *)malloc((size_t)mmax * sizeof(double));
    double *vrho       = (double *)malloc((size_t)mmax * sizeof(double));
    double *vsigma     = (double *)malloc((size_t)mmax * sizeof(double));
    double *v2rho2     = (double *)malloc((size_t)mmax * sizeof(double));
    double *v2rhosigma = (double *)malloc((size_t)mmax * sizeof(double));
    double *v2sigma2   = (double *)malloc((size_t)mmax * sizeof(double));

    if (!act || !n_arr || !sigma_arr || !npp_arr || !lapl_arr ||
        !zk || !vrho || !vsigma || !v2rho2 || !v2rhosigma || !v2sigma2) {
        fprintf(stderr, "& libxc - out of memory\n");
        free(act); free(n_arr); free(sigma_arr); free(npp_arr); free(lapl_arr);
        free(zk); free(vrho); free(vsigma); free(v2rho2); free(v2rhosigma); free(v2sigma2);
        *ierr = 1;
        return;
    }

    int n_act = 0;
    for (int i = 0; i < mmax; i++) {
        double n_val = rho[i] / pi4;
        if (n_val > DENS_EPS) {
            double np_val  = rhop[i]  / pi4;
            double npp_val = rhopp[i] / pi4;
            act[n_act]       = i;
            n_arr[n_act]     = n_val;
            sigma_arr[n_act] = np_val * np_val;
            npp_arr[n_act]   = npp_val;
            lapl_arr[n_act]  = npp_val + 2.0 * np_val / r[i];
            n_act++;
        }
    }

    if (n_act > 0) {
        for (int m = 0; m < cached_nfunc; m++) {
            xc_func_type *f = &cached_funcs[m];
            int fam  = f->info->family;
            int kind = f->info->kind;

            if (fam == XC_FAMILY_LDA) {
                xc_lda_exc_vxc(f, (size_t)n_act, n_arr, zk, vrho);
                for (int k = 0; k < n_act; k++) {
                    int idx = act[k];
                    double vxc_k = isfinite(vrho[k]) ? vrho[k] : 0.0;
                    double zk_k  = isfinite(zk[k])   ? zk[k]   : 0.0;
                    vpxc[idx] += vxc_k;
                    if (kind == XC_CORRELATION) {
                        dec[idx] += zk_k;
                    } else {
                        dex[idx] += zk_k;
                    }
                }
            } else if (fam == XC_FAMILY_GGA) {
                xc_gga_exc_vxc(f, (size_t)n_act, n_arr, sigma_arr, zk, vrho, vsigma);
                if (f->info->flags & XC_FLAGS_HAVE_FXC) {
                    xc_gga_fxc(f, (size_t)n_act, n_arr, sigma_arr, v2rho2, v2rhosigma, v2sigma2);
                    for (int k = 0; k < n_act; k++) {
                        int idx = act[k];
                        double s     = sigma_arr[k];
                        double npp   = npp_arr[k];
                        double lapl  = lapl_arr[k];
                        double term1 = vrho[k];
                        double term2 = -2.0 * vsigma[k] * lapl;
                        double term3 = (s > 0.0) ? (-2.0 * s * v2rhosigma[k] - 4.0 * s * npp * v2sigma2[k]) : 0.0;
                        double vxc_k = term1 + term2 + term3;
                        if (!isfinite(vxc_k)) {
                            vxc_k = isfinite(term1 + term2) ? (term1 + term2) : (isfinite(term1) ? term1 : 0.0);
                        }
                        double zk_k = isfinite(zk[k]) ? zk[k] : 0.0;
                        vpxc[idx] += vxc_k;
                        if (kind == XC_CORRELATION) {
                            dec[idx] += zk_k;
                        } else {
                            dex[idx] += zk_k;
                        }
                    }
                } else {
                    /* Numerical radial divergence fallback if HAVE_FXC is unset */
                    double *flux = (double *)calloc((size_t)mmax, sizeof(double));
                    double al = (mmax >= 2) ? log(r[1] / r[0]) : 1.0;
                    for (int k = 0; k < n_act; k++) {
                        int idx = act[k];
                        double np_val = rhop[idx] / pi4;
                        flux[idx] = 2.0 * r[idx] * r[idx] * vsigma[k] * np_val;
                    }
                    for (int k = 0; k < n_act; k++) {
                        int idx = act[k];
                        double df_di = 0.0;
                        if (idx == 0 && mmax >= 2) {
                            df_di = flux[1] - flux[0];
                        } else if (idx == mmax - 1 && mmax >= 2) {
                            df_di = flux[mmax - 1] - flux[mmax - 2];
                        } else if (mmax >= 3) {
                            df_di = 0.5 * (flux[idx + 1] - flux[idx - 1]);
                        }
                        double div_term = df_di / (al * r[idx] * r[idx] * r[idx]);
                        double vxc_k = vrho[k] - div_term;
                        if (!isfinite(vxc_k)) vxc_k = 0.0;
                        double zk_k = isfinite(zk[k]) ? zk[k] : 0.0;
                        vpxc[idx] += vxc_k;
                        if (kind == XC_CORRELATION) {
                            dec[idx] += zk_k;
                        } else {
                            dex[idx] += zk_k;
                        }
                    }
                    free(flux);
                }
            }
        }
    }

    free(act); free(n_arr); free(sigma_arr); free(npp_arr); free(lapl_arr);
    free(zk); free(vrho); free(vsigma); free(v2rho2); free(v2rhosigma); free(v2sigma2);
    *ierr = 0;
}

/* Fully spin-polarized evaluation (n_up = rho/4pi, n_dn = 0) for SIC */
void c_xc_eval_pol(int *iexc_in, int *mmax_in, const double *r, const double *rho,
                   const double *rhop, const double *rhopp, double *vpxc_up,
                   double *dex, double *dec, int *ierr) {
    int iexc = *iexc_in;
    int mmax = *mmax_in;
    int igr = 0;

    if (ensure_pol_init(iexc, &igr) != 0) {
        *ierr = 1;
        return;
    }

    for (int i = 0; i < mmax; i++) {
        vpxc_up[i] = 0.0;
        dex[i]     = 0.0;
        dec[i]     = 0.0;
    }

    if (mmax <= 0) {
        *ierr = 0;
        return;
    }

    const double pi4 = 16.0 * atan(1.0);

    int *act = (int *)malloc((size_t)mmax * sizeof(int));
    double *n_arr      = (double *)calloc((size_t)(2 * mmax), sizeof(double));
    double *sigma_arr  = (double *)calloc((size_t)(3 * mmax), sizeof(double));
    double *npp_arr    = (double *)malloc((size_t)mmax * sizeof(double));
    double *lapl_arr   = (double *)malloc((size_t)mmax * sizeof(double));
    double *zk         = (double *)malloc((size_t)mmax * sizeof(double));
    double *vrho       = (double *)malloc((size_t)(2 * mmax) * sizeof(double));
    double *vsigma     = (double *)malloc((size_t)(3 * mmax) * sizeof(double));
    double *v2rho2     = (double *)malloc((size_t)(3 * mmax) * sizeof(double));
    double *v2rhosigma = (double *)malloc((size_t)(6 * mmax) * sizeof(double));
    double *v2sigma2   = (double *)malloc((size_t)(6 * mmax) * sizeof(double));

    if (!act || !n_arr || !sigma_arr || !npp_arr || !lapl_arr ||
        !zk || !vrho || !vsigma || !v2rho2 || !v2rhosigma || !v2sigma2) {
        free(act); free(n_arr); free(sigma_arr); free(npp_arr); free(lapl_arr);
        free(zk); free(vrho); free(vsigma); free(v2rho2); free(v2rhosigma); free(v2sigma2);
        *ierr = 1;
        return;
    }

    int n_act = 0;
    for (int i = 0; i < mmax; i++) {
        double n_val = rho[i] / pi4;
        if (n_val > DENS_EPS) {
            double np_val  = rhop[i]  / pi4;
            double npp_val = rhopp[i] / pi4;
            act[n_act]           = i;
            n_arr[2 * n_act]     = n_val;
            n_arr[2 * n_act + 1] = 0.0;
            sigma_arr[3 * n_act]     = np_val * np_val;
            sigma_arr[3 * n_act + 1] = 0.0;
            sigma_arr[3 * n_act + 2] = 0.0;
            npp_arr[n_act]       = npp_val;
            lapl_arr[n_act]      = npp_val + 2.0 * np_val / r[i];
            n_act++;
        }
    }

    if (n_act > 0) {
        for (int m = 0; m < cached_pol_nfunc; m++) {
            xc_func_type *f = &cached_pol_funcs[m];
            int fam  = f->info->family;
            int kind = f->info->kind;

            if (fam == XC_FAMILY_LDA) {
                xc_lda_exc_vxc(f, (size_t)n_act, n_arr, zk, vrho);
                for (int k = 0; k < n_act; k++) {
                    int idx = act[k];
                    double vxc_k = isfinite(vrho[2 * k]) ? vrho[2 * k] : 0.0;
                    double zk_k  = isfinite(zk[k])       ? zk[k]       : 0.0;
                    vpxc_up[idx] += vxc_k;
                    if (kind == XC_CORRELATION) {
                        dec[idx] += zk_k;
                    } else {
                        dex[idx] += zk_k;
                    }
                }
            } else if (fam == XC_FAMILY_GGA) {
                xc_gga_exc_vxc(f, (size_t)n_act, n_arr, sigma_arr, zk, vrho, vsigma);
                if (f->info->flags & XC_FLAGS_HAVE_FXC) {
                    xc_gga_fxc(f, (size_t)n_act, n_arr, sigma_arr, v2rho2, v2rhosigma, v2sigma2);
                    for (int k = 0; k < n_act; k++) {
                        int idx = act[k];
                        double s     = sigma_arr[3 * k];
                        double npp   = npp_arr[k];
                        double lapl  = lapl_arr[k];
                        double term1 = vrho[2 * k];
                        double term2 = -2.0 * vsigma[3 * k] * lapl;
                        double term3 = (s > 0.0) ? (-2.0 * s * v2rhosigma[6 * k] - 4.0 * s * npp * v2sigma2[6 * k]) : 0.0;
                        double vxc_k = term1 + term2 + term3;
                        if (!isfinite(vxc_k)) {
                            vxc_k = isfinite(term1 + term2) ? (term1 + term2) : (isfinite(term1) ? term1 : 0.0);
                        }
                        double zk_k = isfinite(zk[k]) ? zk[k] : 0.0;
                        vpxc_up[idx] += vxc_k;
                        if (kind == XC_CORRELATION) {
                            dec[idx] += zk_k;
                        } else {
                            dex[idx] += zk_k;
                        }
                    }
                } else {
                    double *flux = (double *)calloc((size_t)mmax, sizeof(double));
                    double al = (mmax >= 2) ? log(r[1] / r[0]) : 1.0;
                    for (int k = 0; k < n_act; k++) {
                        int idx = act[k];
                        double np_val = rhop[idx] / pi4;
                        flux[idx] = 2.0 * r[idx] * r[idx] * vsigma[3 * k] * np_val;
                    }
                    for (int k = 0; k < n_act; k++) {
                        int idx = act[k];
                        double df_di = 0.0;
                        if (idx == 0 && mmax >= 2) {
                            df_di = flux[1] - flux[0];
                        } else if (idx == mmax - 1 && mmax >= 2) {
                            df_di = flux[mmax - 1] - flux[mmax - 2];
                        } else if (mmax >= 3) {
                            df_di = 0.5 * (flux[idx + 1] - flux[idx - 1]);
                        }
                        double div_term = df_di / (al * r[idx] * r[idx] * r[idx]);
                        double vxc_k = vrho[2 * k] - div_term;
                        if (!isfinite(vxc_k)) vxc_k = 0.0;
                        double zk_k = isfinite(zk[k]) ? zk[k] : 0.0;
                        vpxc_up[idx] += vxc_k;
                        if (kind == XC_CORRELATION) {
                            dec[idx] += zk_k;
                        } else {
                            dex[idx] += zk_k;
                        }
                    }
                    free(flux);
                }
            }
        }
    }

    free(act); free(n_arr); free(sigma_arr); free(npp_arr); free(lapl_arr);
    free(zk); free(vrho); free(vsigma); free(v2rho2); free(v2rhosigma); free(v2sigma2);
    *ierr = 0;
}
