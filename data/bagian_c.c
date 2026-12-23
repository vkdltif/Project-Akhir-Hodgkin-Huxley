/* =========================================================================
 * bagian_c.c : Simulasi Numerik Potensial Aksi Model Hodgkin-Huxley
 * Standar    : ANSI C89 (-std=c89 -pedantic -Wall -Wextra)
 * Kompilasi  : gcc -std=c89 -pedantic -Wall -Wextra src/bagian_c.c -o bagian_c -lm
 * Jalankan   : ./bagian_c
 * Keluaran   : data/bagian_c.csv
 * ========================================================================= */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define NVAR 4 /* y[0]=V, y[1]=n, y[2]=m, y[3]=h (urutan Eq. 1-4) */

/* Parameter biofisik model Hodgkin-Huxley (Subbab 2.2) */
#define C_M   1.0
#define G_NA  120.0
#define G_K   36.0
#define G_L   0.3
#define E_NA  50.0
#define E_K   -77.0
#define E_L   -54.4

/* Nilai V_rest diambil dari hasil Newton-Raphson Bagian B */
#define V_REST_B  (-64.9997224337)

/* Deklarasi fungsi laju transisi */
double alpha_n(double V);
double beta_n(double V);
double alpha_m(double V);
double beta_m(double V);
double alpha_h(double V);
double beta_h(double V);
double I_stim(double t);

/* Deklarasi fungsi nilai tunak variabel gerbang */
double n_inf(double V);
double m_inf(double V);
double h_inf(double V);

/* Ruas kanan sistem PDB: dydt = f(t, y) */
void hh_rhs(double t, const double y[], double dydt[]);

/* Satu langkah setiap metode: y diperbarui di tempat */
void euler_step(double t, double y[], double dt);
void rk4_step(double t, double y[], double dt);

/* Prosedur simulasi dan penyimpanan hasil */
void run_bagian_c(const char *nama_file);

/* =========================================================================
 * 1. FUNGSI LAJU TRANSISI GERBANG (Eq. 5-10)
 * ========================================================================= */

double alpha_n(double V)
{
    double u;

    u = V + 55.0;
    if (fabs(u) < 1e-7) {
        return 0.1; /* Limit pada V = -55 mV */
    }
    return 0.01 * u / (1.0 - exp(-u / 10.0));
}

double beta_n(double V)
{
    return 0.125 * exp(-(V + 65.0) / 80.0);
}

double alpha_m(double V)
{
    double u;

    u = V + 40.0;
    if (fabs(u) < 1e-7) {
        return 1.0; /* Limit pada V = -40 mV */
    }
    return 0.1 * u / (1.0 - exp(-u / 10.0));
}

double beta_m(double V)
{
    return 4.0 * exp(-(V + 65.0) / 18.0);
}

double alpha_h(double V)
{
    return 0.07 * exp(-(V + 65.0) / 20.0);
}

double beta_h(double V)
{
    return 1.0 / (1.0 + exp(-(V + 35.0) / 10.0));
}

/* =========================================================================
 * 2. FUNGSI NILAI TUNAK UNTUK KONDISI AWAL (Eq. 11, 13, dan 15)
 * ========================================================================= */

double n_inf(double V)
{
    double an, bn;

    an = alpha_n(V);
    bn = beta_n(V);
    return an / (an + bn);
}

double m_inf(double V)
{
    double am, bm;

    am = alpha_m(V);
    bm = beta_m(V);
    return am / (am + bm);
}

double h_inf(double V)
{
    double ah, bh;

    ah = alpha_h(V);
    bh = beta_h(V);
    return ah / (ah + bh);
}

/* =========================================================================
 * 3. ARUS STIMULUS DAN RUAS KANAN SISTEM PDB (Eq. 1-4)
 * ========================================================================= */

double I_stim(double t)
{
    if (t >= 5.0 && t < 6.0) {
        return 10.0;
    }
    return 0.0;
}

void hh_rhs(double t, const double y[], double dydt[])
{
    double V, n, m, h;
    double i_na, i_k, i_l;

    V = y[0];
    n = y[1];
    m = y[2];
    h = y[3];

    i_na = G_NA * (m * m * m) * h * (V - E_NA);
    i_k = G_K * (n * n * n * n) * (V - E_K);
    i_l = G_L * (V - E_L);

    dydt[0] = (I_stim(t) - i_na - i_k - i_l) / C_M;
    dydt[1] = alpha_n(V) * (1.0 - n) - beta_n(V) * n;
    dydt[2] = alpha_m(V) * (1.0 - m) - beta_m(V) * m;
    dydt[3] = alpha_h(V) * (1.0 - h) - beta_h(V) * h;
}

/* =========================================================================
 * 4. METODE EULER EKSPLISIT (Orde Satu)
 * ========================================================================= */

void euler_step(double t, double y[], double dt)
{
    double dydt[NVAR];
    int i;

    hh_rhs(t, y, dydt);
    for (i = 0; i < NVAR; i++) {
        y[i] += dt * dydt[i];
    }
}

/* =========================================================================
 * 5. METODE RUNGE-KUTTA ORDE EMPAT (RK4) TERVEKTORISASI
 * ========================================================================= */

void rk4_step(double t, double y[], double dt)
{
    double k1[NVAR], k2[NVAR], k3[NVAR], k4[NVAR];
    double ytmp[NVAR];
    int i;

    /* Tahap 1 */
    hh_rhs(t, y, k1);

    /* Tahap 2 */
    for (i = 0; i < NVAR; i++) {
        ytmp[i] = y[i] + 0.5 * dt * k1[i];
    }
    hh_rhs(t + 0.5 * dt, ytmp, k2);

    /* Tahap 3 */
    for (i = 0; i < NVAR; i++) {
        ytmp[i] = y[i] + 0.5 * dt * k2[i];
    }
    hh_rhs(t + 0.5 * dt, ytmp, k3);

    /* Tahap 4 */
    for (i = 0; i < NVAR; i++) {
        ytmp[i] = y[i] + dt * k3[i];
    }
    hh_rhs(t + dt, ytmp, k4);

    /* Gabungkan dengan bobot 1:2:2:1 */
    for (i = 0; i < NVAR; i++) {
        y[i] += (dt / 6.0) * (k1[i] + 2.0 * k2[i]
                              + 2.0 * k3[i] + k4[i]);
    }
}

/* =========================================================================
 * 6. SIMULASI, PERHITUNGAN KONDUKTANSI, DAN EKSPOR CSV
 * ========================================================================= */

void run_bagian_c(const char *nama_file)
{
    FILE *fp;
    double y_eul[NVAR], y_rk4[NVAR];
    double dt, t_max, t;
    double n0, m0, h0;
    double gna_eul, gk_eul, gna_rk4, gk_rk4;
    double vmax_eul, tpeak_eul, vmin_eul;
    double gnamax_eul, gkmax_eul;
    double vmax_rk4, tpeak_rk4, vmin_rk4;
    double gnamax_rk4, gkmax_rk4;
    int nsteps, k, i;

    dt = 0.01;
    t_max = 30.0;
    nsteps = (int)(t_max / dt + 0.5);

    /* Kondisi awal dihitung dari V_rest hasil Bagian B */
    n0 = n_inf(V_REST_B);
    m0 = m_inf(V_REST_B);
    h0 = h_inf(V_REST_B);

    y_eul[0] = V_REST_B;
    y_eul[1] = n0;
    y_eul[2] = m0;
    y_eul[3] = h0;

    for (i = 0; i < NVAR; i++) {
        y_rk4[i] = y_eul[i];
    }

    vmax_eul = y_eul[0];
    vmin_eul = y_eul[0];
    vmax_rk4 = y_rk4[0];
    vmin_rk4 = y_rk4[0];
    tpeak_eul = 0.0;
    tpeak_rk4 = 0.0;
    gnamax_eul = 0.0;
    gkmax_eul = 0.0;
    gnamax_rk4 = 0.0;
    gkmax_rk4 = 0.0;

    fp = fopen(nama_file, "w");
    if (fp == NULL) {
        fprintf(stderr, "Gagal membuka berkas %s untuk ditulis.\n",
                nama_file);
        exit(EXIT_FAILURE);
    }

    fprintf(fp, "t,I_stim,V_eul,n_eul,m_eul,h_eul,gNa_eul,gK_eul,");
    fprintf(fp, "V_rk4,n_rk4,m_rk4,h_rk4,gNa_rk4,gK_rk4\n");

    for (k = 0; k <= nsteps; k++) {
        t = k * dt; /* Waktu dihitung dari indeks agar batas pulsa tepat */

        gna_eul = G_NA * y_eul[2] * y_eul[2] * y_eul[2] * y_eul[3];
        gk_eul = G_K * y_eul[1] * y_eul[1] * y_eul[1] * y_eul[1];

        gna_rk4 = G_NA * y_rk4[2] * y_rk4[2] * y_rk4[2] * y_rk4[3];
        gk_rk4 = G_K * y_rk4[1] * y_rk4[1] * y_rk4[1] * y_rk4[1];

        fprintf(fp,
                "%.4f,%.2f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,",
                t, I_stim(t), y_eul[0], y_eul[1], y_eul[2], y_eul[3],
                gna_eul, gk_eul);
        fprintf(fp, "%.8f,%.8f,%.8f,%.8f,%.8f,%.8f\n",
                y_rk4[0], y_rk4[1], y_rk4[2], y_rk4[3],
                gna_rk4, gk_rk4);

        /* Catat nilai maksimum dan minimum untuk ringkasan */
        if (y_eul[0] > vmax_eul) {
            vmax_eul = y_eul[0];
            tpeak_eul = t;
        }
        if (y_eul[0] < vmin_eul) {
            vmin_eul = y_eul[0];
        }
        if (gna_eul > gnamax_eul) {
            gnamax_eul = gna_eul;
        }
        if (gk_eul > gkmax_eul) {
            gkmax_eul = gk_eul;
        }

        if (y_rk4[0] > vmax_rk4) {
            vmax_rk4 = y_rk4[0];
            tpeak_rk4 = t;
        }
        if (y_rk4[0] < vmin_rk4) {
            vmin_rk4 = y_rk4[0];
        }
        if (gna_rk4 > gnamax_rk4) {
            gnamax_rk4 = gna_rk4;
        }
        if (gk_rk4 > gkmax_rk4) {
            gkmax_rk4 = gk_rk4;
        }

        if (k < nsteps) {
            euler_step(t, y_eul, dt);
            rk4_step(t, y_rk4, dt);
        }
    }

    fclose(fp);

    printf("============================================================\n");
    printf("PROJECT AKHIR METODE NUMERIK - BAGIAN C\n");
    printf("SIMULASI POTENSIAL AKSI MODEL HODGKIN-HUXLEY\n");
    printf("============================================================\n");
    printf("V_rest dari Bagian B : %.10f mV\n", V_REST_B);
    printf("n0 = %.10f, m0 = %.10f, h0 = %.10f\n", n0, m0, h0);
    printf("Rentang simulasi     : 0 sampai %.2f ms\n", t_max);
    printf("Ukuran langkah       : %.2f ms\n", dt);
    printf("Jumlah langkah       : %d\n", nsteps);
    printf("Pulsa stimulus       : 10 uA/cm2 untuk 5 <= t < 6 ms\n");
    printf("Data disimpan ke     : %s (%d baris data)\n",
           nama_file, nsteps + 1);

    printf("\nRingkasan Perbandingan Euler dan RK4:\n");
    printf("V_max   : Euler = %.6f mV (t = %.2f ms)\n",
           vmax_eul, tpeak_eul);
    printf("          RK4   = %.6f mV (t = %.2f ms)\n",
           vmax_rk4, tpeak_rk4);
    printf("V_min   : Euler = %.6f mV | RK4 = %.6f mV\n",
           vmin_eul, vmin_rk4);
    printf("gNa_max : Euler = %.6f mS/cm2 | RK4 = %.6f mS/cm2\n",
           gnamax_eul, gnamax_rk4);
    printf("gK_max  : Euler = %.6f mS/cm2 | RK4 = %.6f mS/cm2\n",
           gkmax_eul, gkmax_rk4);
    printf("============================================================\n");
}

/* =========================================================================
 * 7. PROGRAM UTAMA
 * ========================================================================= */

int main(int argc, char *argv[])
{
    const char *nama_file;

    nama_file = "data/bagian_c.csv";
    if (argc > 1) {
        nama_file = argv[1];
    }

    run_bagian_c(nama_file);
    return EXIT_SUCCESS;
}
