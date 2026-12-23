/* =========================================================================
 * bagian_b.c : Pencarian Akar Potensial Istirahat Model Hodgkin-Huxley
 * Standar    : ANSI C89 (-std=c89 -pedantic -Wall -Wextra)
 * Kompilasi  : gcc -std=c89 -pedantic -Wall -Wextra bagian_b.c -o bagian_b -lm
 * Jalankan   : ./bagian_b
 * ========================================================================= */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Parameter biofisik model Hodgkin-Huxley */
#define G_NA  120.0
#define G_K   36.0
#define G_L   0.3
#define E_NA  50.0
#define E_K   -77.0
#define E_L   -54.4

/* Deklarasi fungsi laju transisi */
double alpha_n(double V);
double beta_n(double V);
double alpha_m(double V);
double beta_m(double V);
double alpha_h(double V);
double beta_h(double V);

/* Deklarasi fungsi nilai tunak gerbang */
double n_inf(double V);
double m_inf(double V);
double h_inf(double V);

/* Deklarasi fungsi pencarian akar */
double F_rest(double V);
double dF_rest(double V);
double bisection(double a, double b, double tol, int maxit);
double newton(double x0, double tol, int maxit);

/* Deklarasi fungsi penyimpanan data */
void simpan_csv(const char *nama_file);

/* Variabel untuk menyimpan ringkasan iterasi kedua metode */
static int iter_bisection = 0;
static int iter_newton = 0;
static double error_bisection = 0.0;
static double error_newton = 0.0;

/* =========================================================================
 * 1. DEFINISIKAN FUNGSI LAJU TRANSISI
 * ========================================================================= */

/* Eq. 5: alpha_n(V), dengan penanganan singularitas di V = -55 mV */
double alpha_n(double V)
{
    double u;

    u = V + 55.0;
    if (fabs(u) < 1e-7) {
        return 0.1;
    }
    return 0.01 * u / (1.0 - exp(-u / 10.0));
}

/* Eq. 6: beta_n(V) */
double beta_n(double V)
{
    return 0.125 * exp(-(V + 65.0) / 80.0);
}

/* Eq. 7: alpha_m(V), dengan penanganan singularitas di V = -40 mV */
double alpha_m(double V)
{
    double u;

    u = V + 40.0;
    if (fabs(u) < 1e-7) {
        return 1.0;
    }
    return 0.1 * u / (1.0 - exp(-u / 10.0));
}

/* Eq. 8: beta_m(V) */
double beta_m(double V)
{
    return 4.0 * exp(-(V + 65.0) / 18.0);
}

/* Eq. 9: alpha_h(V) */
double alpha_h(double V)
{
    return 0.07 * exp(-(V + 65.0) / 20.0);
}

/* Eq. 10: beta_h(V) */
double beta_h(double V)
{
    return 1.0 / (1.0 + exp(-(V + 35.0) / 10.0));
}

/* =========================================================================
 * 2. DEFINISIKAN FUNGSI NILAI TUNAK GERBANG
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
 * 3. DEFINISIKAN FUNGSI KESETIMBANGAN F(V)
 * ========================================================================= */

double F_rest(double V)
{
    double m, h, n;
    double m3, n4;

    m = m_inf(V);
    h = h_inf(V);
    n = n_inf(V);

    m3 = m * m * m;
    n4 = n * n * n * n;

    return -G_NA * m3 * h * (V - E_NA)
           - G_K * n4 * (V - E_K)
           - G_L * (V - E_L);
}

/* =========================================================================
 * 4. TURUNAN F(V) DENGAN BEDA TERPUSAT
 * ========================================================================= */

double dF_rest(double V)
{
    double h;

    h = 1e-5;
    return (F_rest(V + h) - F_rest(V - h)) / (2.0 * h);
}

/* =========================================================================
 * 5. METODE BISEKSI
 * ========================================================================= */

double bisection(double a, double b, double tol, int maxit)
{
    double fa, fb, c, fc, error;
    int iter;

    fa = F_rest(a);
    fb = F_rest(b);

    if (fa * fb >= 0.0) {
        fprintf(stderr,
                "Error Biseksi: F(a) dan F(b) tidak berlawanan tanda.\n");
        return 0.0;
    }

    printf("\n============================================================\n");
    printf("METODE BISEKSI - PENCARIAN AKAR V_rest\n");
    printf("============================================================\n");
    printf("%5s %15s %15s %15s %15s %15s\n",
           "Iterasi", "a", "b", "c", "F(c)", "Error");
    printf("------------------------------------------------------------\n");

    c = 0.5 * (a + b);
    for (iter = 1; iter <= maxit; iter++) {
        c = 0.5 * (a + b);
        fc = F_rest(c);
        error = 0.5 * (b - a);

        printf("%5d %15.8f %15.8f %15.8f %15.6e %15.6e\n",
               iter, a, b, c, fc, error);

        if (fc == 0.0 || error < tol) {
            iter_bisection = iter;
            error_bisection = error;
            printf("------------------------------------------------------------\n");
            printf("Metode BISEKSI KONVERGEN pada iterasi ke-%d.\n", iter);
            printf("V_rest = %.10f mV\n", c);
            return c;
        }

        if (fa * fc < 0.0) {
            b = c;
            fb = fc;
        } else {
            a = c;
            fa = fc;
        }
    }

    iter_bisection = maxit;
    error_bisection = error;
    printf("------------------------------------------------------------\n");
    printf("Metode BISEKSI belum memenuhi toleransi setelah %d iterasi.\n",
           maxit);
    return c;
}

/* =========================================================================
 * 6. METODE NEWTON-RAPHSON
 * ========================================================================= */

double newton(double x0, double tol, int maxit)
{
    double x, fx, dfx, dx, x_new;
    int iter;

    x = x0;

    printf("\n============================================================\n");
    printf("METODE NEWTON-RAPHSON - PENCARIAN AKAR V_rest\n");
    printf("============================================================\n");
    printf("%5s %16s %15s %15s %15s\n",
           "Iterasi", "V", "F(V)", "F'(V)", "Error");
    printf("------------------------------------------------------------\n");

    for (iter = 1; iter <= maxit; iter++) {
        fx = F_rest(x);
        dfx = dF_rest(x);

        if (fabs(dfx) < 1e-14) {
            fprintf(stderr,
                    "Error Newton-Raphson: turunan mendekati nol.\n");
            return x;
        }

        dx = -fx / dfx;
        x_new = x + dx;

        printf("%5d %16.10f %15.6e %15.6f %15.6e\n",
               iter, x_new, F_rest(x_new), dfx, fabs(dx));

        x = x_new;
        if (fabs(dx) < tol) {
            iter_newton = iter;
            error_newton = fabs(dx);
            printf("------------------------------------------------------------\n");
            printf("Metode NEWTON-RAPHSON KONVERGEN pada iterasi ke-%d.\n",
                   iter);
            printf("V_rest = %.10f mV\n", x);
            return x;
        }
    }

    iter_newton = maxit;
    error_newton = fabs(dx);
    printf("------------------------------------------------------------\n");
    printf("Metode NEWTON-RAPHSON belum memenuhi toleransi setelah %d iterasi.\n",
           maxit);
    return x;
}

/* =========================================================================
 * 7. SIMPAN DATA F(V) KE DALAM FILE CSV
 * ========================================================================= */

void simpan_csv(const char *nama_file)
{
    FILE *fp;
    double V_min, V_max, dV, V;
    int k, n_steps;

    V_min = -80.0;
    V_max = -50.0;
    dV = 0.1;
    n_steps = (int)((V_max - V_min) / dV + 0.5);

    fp = fopen(nama_file, "w");
    if (fp == NULL) {
        fprintf(stderr, "Gagal membuka berkas %s untuk ditulis.\n",
                nama_file);
        exit(EXIT_FAILURE);
    }

    fprintf(fp, "V,F_rest\n");
    for (k = 0; k <= n_steps; k++) {
        V = V_min + k * dV;
        fprintf(fp, "%.2f,%.10f\n", V, F_rest(V));
    }

    fclose(fp);
    printf("\nData F(V) berhasil disimpan ke %s (%d titik data).\n",
           nama_file, n_steps + 1);
}

/* =========================================================================
 * 8. PROGRAM UTAMA
 * ========================================================================= */

int main(void)
{
    double a, b, x0, tol;
    double v_bis, v_newt, selisih;
    double n0, m0, h0;
    int maxit;

    /* Parameter sesuai instruksi project akhir */
    a = -80.0;
    b = -50.0;
    x0 = -70.0;
    tol = 1e-6;
    maxit = 100;

    printf("============================================================\n");
    printf("PROJECT AKHIR METODE NUMERIK\n");
    printf("BAGIAN B: POTENSIAL ISTIRAHAT MODEL HODGKIN-HUXLEY\n");
    printf("============================================================\n");
    printf("Selang Biseksi       : [%.2f, %.2f] mV\n", a, b);
    printf("Tebakan awal Newton  : %.2f mV\n", x0);
    printf("Toleransi            : %.1e mV\n", tol);

    /* Pemeriksaan perubahan tanda pada interval awal */
    printf("\nPemeriksaan interval awal:\n");
    printf("F(a) = %.10e\n", F_rest(a));
    printf("F(b) = %.10e\n", F_rest(b));

    /* Jalankan metode Biseksi dan Newton-Raphson */
    v_bis = bisection(a, b, tol, maxit);
    v_newt = newton(x0, tol, maxit);

    /* Perbandingan hasil kedua metode */
    selisih = fabs(v_bis - v_newt);

    printf("\n============================================================\n");
    printf("RINGKASAN HASIL BAGIAN B\n");
    printf("============================================================\n");
    printf("Metode             Jumlah Iterasi       V_rest (mV)\n");
    printf("Biseksi            %5d                 %.10f\n",
           iter_bisection, v_bis);
    printf("Newton-Raphson     %5d                 %.10f\n",
           iter_newton, v_newt);
    printf("------------------------------------------------------------\n");
    printf("Galat hampiran Biseksi        : %.6e mV\n", error_bisection);
    printf("Galat hampiran Newton-Raphson : %.6e mV\n", error_newton);
    printf("Residual |F(V_rest)| Biseksi  : %.6e\n", fabs(F_rest(v_bis)));
    printf("Residual |F(V_rest)| Newton  : %.6e\n", fabs(F_rest(v_newt)));
    printf("Selisih kedua akar            : %.6e mV\n", selisih);

    /* Hitung kondisi awal untuk simulasi Bagian C */
    n0 = n_inf(v_newt);
    m0 = m_inf(v_newt);
    h0 = h_inf(v_newt);

    printf("\nKondisi awal dari V_rest Newton-Raphson:\n");
    printf("V0 = V_rest = %.10f mV\n", v_newt);
    printf("n0 = n_inf(V_rest) = %.10f\n", n0);
    printf("m0 = m_inf(V_rest) = %.10f\n", m0);
    printf("h0 = h_inf(V_rest) = %.10f\n", h0);

    /* Simpan kurva F(V) untuk dibuat grafik */
    simpan_csv("bagian_b.csv");

    printf("\nProgram Bagian B selesai.\n");
    return EXIT_SUCCESS;
}
