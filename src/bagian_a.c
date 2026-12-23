#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Deklarasi fungsi laju transisi (Eq 5 - Eq 10) */
double alpha_n(double V);
double beta_n(double V);
double alpha_m(double V);
double beta_m(double V);
double alpha_h(double V);
double beta_h(double V);

/* Eq 5: alpha_n(V) dengan penanganan singularitas di V = -55 mV */
double alpha_n(double V) {
    if (fabs(V + 55.0) < 1e-7) {
        return 0.1;
    }
    return 0.01 * (V + 55.0) / (1.0 - exp(-(V + 55.0) / 10.0));
}

/* Eq 6: beta_n(V) */
double beta_n(double V) {
    return 0.125 * exp(-(V + 65.0) / 80.0);
}

/* Eq 7: alpha_m(V) dengan penanganan singularitas di V = -40 mV */
double alpha_m(double V) {
    if (fabs(V + 40.0) < 1e-7) {
        return 1.0;
    }
    return 0.1 * (V + 40.0) / (1.0 - exp(-(V + 40.0) / 10.0));
}

/* Eq 8: beta_m(V) */
double beta_m(double V) {
    return 4.0 * exp(-(V + 65.0) / 18.0);
}

/* Eq 9: alpha_h(V) */
double alpha_h(double V) {
    return 0.07 * exp(-(V + 65.0) / 20.0);
}

/* Eq 10: beta_h(V) */
double beta_h(double V) {
    return 1.0 / (1.0 + exp(-(V + 35.0) / 10.0));
}

int main(void) {
    FILE *fp;
    double V_min, V_max, dV, V;
    double an, bn, am, bm, ah, bh;
    double n_inf, tau_n, m_inf, tau_m, h_inf, tau_h;
    int k, n_steps;

    V_min = -100.0;
    V_max = 50.0;
    dV = 0.5;
    n_steps = (int)((V_max - V_min) / dV + 0.5); /* 300 langkah -> 301 titik */

    fp = fopen("bagian_a.csv", "w");
    if (fp == NULL) {
        fprintf(stderr, "Gagal membuka berkas bagian_a.csv untuk ditulis.\n");
        return EXIT_FAILURE;
    }

    /* Header CSV */
    fprintf(fp, "V,n_inf,m_inf,h_inf,tau_n,tau_m,tau_h\n");

    for (k = 0; k <= n_steps; k++) {
        V = V_min + k * dV;

        an = alpha_n(V);
        bn = beta_n(V);
        am = alpha_m(V);
        bm = beta_m(V);
        ah = alpha_h(V);
        bh = beta_h(V);

        /* Eq 11 - Eq 16 */
        n_inf = an / (an + bn);
        tau_n = 1.0 / (an + bn);

        m_inf = am / (am + bm);
        tau_m = 1.0 / (am + bm);

        h_inf = ah / (ah + bh);
        tau_h = 1.0 / (ah + bh);

        fprintf(fp, "%.1f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f\n",
                V, n_inf, m_inf, h_inf, tau_n, tau_m, tau_h);
    }

    fclose(fp);
    printf("Selesai! %d titik data tersimpan di bagian_a.csv\n", n_steps + 1);

    return EXIT_SUCCESS;
}
