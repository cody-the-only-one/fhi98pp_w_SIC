#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

void c_xc_parse(const char *tok_in, int tok_len, int *iexc, int *igr,
                char *label, int label_len, int *ierr) {
    (void)label;
    (void)label_len;
    char tok[256];
    int n = (tok_len < (int)sizeof(tok) - 1) ? tok_len : (int)sizeof(tok) - 1;
    memcpy(tok, tok_in, (size_t)n);
    tok[n] = '\0';

    char *s = tok;
    while (*s && isspace((unsigned char)*s)) s++;
    int len = (int)strlen(s);
    while (len > 0 && isspace((unsigned char)s[len - 1])) s[--len] = '\0';

    if (len == 0) {
        *ierr = 1;
        return;
    }

    const char *p = s;
    if (*p == '+' || *p == '-') p++;
    int all_digits = (*p != '\0');
    while (*p) {
        if (!isdigit((unsigned char)*p)) { all_digits = 0; break; }
        p++;
    }

    if (all_digits) {
        int val = atoi(s);
        if (val == 0) val = 8;
        if (val >= 1 && val <= 11) {
            *iexc = val;
            *igr = builtin_igr(val);
            *ierr = 0;
            return;
        }
    }

    fprintf(stderr, "& xc - LibXC functional '%s' requested, but built without LibXC.\n", s);
    *ierr = 1;
}

void c_xc_igr(int *iexc, int *igr, int *ierr) {
    if (*iexc >= 1 && *iexc <= 11) {
        *igr = builtin_igr(*iexc);
        *ierr = 0;
        return;
    }
    fprintf(stderr, "& xc - LibXC functional requested, but built without LibXC.\n");
    *ierr = 1;
}

void c_xc_label(int *iexc, char *label, int label_len) {
    (void)iexc;
    for (int i = 0; i < label_len; i++) label[i] = ' ';
}

void c_xc_eval(int *iexc_in, int *mmax_in, const double *r, const double *rho,
               const double *rhop, const double *rhopp, double *vpxc,
               double *dex, double *dec, int *ierr) {
    (void)iexc_in; (void)mmax_in; (void)r; (void)rho; (void)rhop; (void)rhopp;
    (void)vpxc; (void)dex; (void)dec;
    fprintf(stderr, "& xc - LibXC functional requested, but built without LibXC.\n");
    *ierr = 1;
}

void c_xc_eval_pol(int *iexc_in, int *mmax_in, const double *r, const double *rho,
                   const double *rhop, const double *rhopp, double *vpxc_up,
                   double *dex, double *dec, int *ierr) {
    (void)iexc_in; (void)mmax_in; (void)r; (void)rho; (void)rhop; (void)rhopp;
    (void)vpxc_up; (void)dex; (void)dec;
    fprintf(stderr, "& xc - LibXC spin-polarized evaluation requested, but built without LibXC.\n");
    *ierr = 1;
}
