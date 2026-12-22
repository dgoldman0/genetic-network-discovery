
#include <math.h>
#include <stddef.h>
#include <stdlib.h>

double phmm_chr_hs(
    int n,
    const double *cm,
    const float *d,
    const float *hs,
    double scale,
    double lam01,
    double lam10,
    double pi1,
    float *post1_out
) {
    if (n <= 0) return 0.0;

    double *a0 = (double *)malloc((size_t)n * sizeof(double));
    double *a1 = (double *)malloc((size_t)n * sizeof(double));
    double *em0_arr = (double *)malloc((size_t)n * sizeof(double));
    double *em1_arr = (double *)malloc((size_t)n * sizeof(double));
    if (!a0 || !a1 || !em0_arr || !em1_arr) {
        free(a0); free(a1); free(em0_arr); free(em1_arr);
        return 0.0;
    }

    double ll_ibd0 = 0.0;
    double ll_hmm = 0.0;

    for (int i = 0; i < n; ++i) {
        double e0 = scale * (double)hs[i];
        if (e0 < 0.005) e0 = 0.005;
        if (e0 > 0.495) e0 = 0.495;
        double e1 = 0.75 * e0;

        float di = d[i];
        double em0, em1;
        if (di > 0.75f) {
            em0 = log(e0);
            em1 = log(e1);
        } else if (di < 0.25f) {
            em0 = log(1.0 - e0);
            em1 = log(1.0 - e1);
        } else {
            em0 = 0.5 * (log(e0) + log(1.0 - e0));
            em1 = 0.5 * (log(e1) + log(1.0 - e1));
        }
        em0_arr[i] = em0;
        em1_arr[i] = em1;
        ll_ibd0 += em0;

        if (i == 0) {
            double p0 = log(1.0 - pi1) + em0;
            double p1 = log(pi1) + em1;
            double mx = (p0 > p1) ? p0 : p1;
            double s0 = exp(p0 - mx), s1 = exp(p1 - mx);
            double z = s0 + s1;
            a0[0] = s0 / z;
            a1[0] = s1 / z;
            ll_hmm += mx + log(z);
        } else {
            double dm = (cm[i] - cm[i - 1]) * 0.01;
            if (dm < 1e-6) dm = 1e-6;
            if (dm > 0.5) dm = 0.5;
            double t01 = 1.0 - exp(-lam01 * dm);
            double t10 = 1.0 - exp(-lam10 * dm);
            if (t01 < 1e-12) t01 = 1e-12;
            if (t10 < 1e-12) t10 = 1e-12;
            double t00 = 1.0 - t01;
            double t11 = 1.0 - t10;

            double f0 = a0[i - 1] * t00 + a1[i - 1] * t10;
            double f1 = a0[i - 1] * t01 + a1[i - 1] * t11;
            double lp0 = log(f0) + em0;
            double lp1 = log(f1) + em1;
            double mx = (lp0 > lp1) ? lp0 : lp1;
            double s0 = exp(lp0 - mx), s1 = exp(lp1 - mx);
            double z = s0 + s1;
            a0[i] = s0 / z;
            a1[i] = s1 / z;
            ll_hmm += mx + log(z);
        }
    }

    double b0 = 1.0, b1 = 1.0;
    post1_out[n - 1] = (float)a1[n - 1];
    for (int i = n - 2; i >= 0; --i) {
        double dm = (cm[i + 1] - cm[i]) * 0.01;
        if (dm < 1e-6) dm = 1e-6;
        if (dm > 0.5) dm = 0.5;
        double t01 = 1.0 - exp(-lam01 * dm);
        double t10 = 1.0 - exp(-lam10 * dm);
        if (t01 < 1e-12) t01 = 1e-12;
        if (t10 < 1e-12) t10 = 1e-12;
        double t00 = 1.0 - t01;
        double t11 = 1.0 - t10;

        double em0 = em0_arr[i + 1], em1 = em1_arr[i + 1];
        double mx = (em0 > em1) ? em0 : em1;
        double e0v = exp(em0 - mx), e1v = exp(em1 - mx);

        double nb0 = t00 * e0v * b0 + t01 * e1v * b1;
        double nb1 = t10 * e0v * b0 + t11 * e1v * b1;
        double bz = nb0 + nb1;
        if (bz > 0.0) { b0 = nb0 / bz; b1 = nb1 / bz; }
        double p0 = a0[i] * b0;
        double p1 = a1[i] * b1;
        double pz = p0 + p1;
        post1_out[i] = (pz > 0.0) ? (float)(p1 / pz) : 0.0f;
    }

    free(a0); free(a1); free(em0_arr); free(em1_arr);
    return ll_hmm - ll_ibd0;
}

int greedy_thin_cm(int n, const double *cm, double min_gap_cm, int *keep_idx_out) {
    if (n <= 0) return 0;
    int m = 0;
    double last = -1e9;
    for (int i = 0; i < n; ++i) {
        if (cm[i] - last >= min_gap_cm) {
            keep_idx_out[m++] = i;
            last = cm[i];
        }
    }
    return m;
}
