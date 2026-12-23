# Simulasi Numerik Model Hodgkin–Huxley

Repository ini berisi implementasi Project Akhir mata kuliah Metode Numerik, Program Studi Teknik Robotika dan Kecerdasan Buatan, Universitas Airlangga. Model Hodgkin–Huxley diselesaikan melalui tiga bagian: perhitungan karakteristik variabel gerbang, pencarian potensial istirahat, dan simulasi potensial aksi.

## Ruang Lingkup

| Bagian | Perhitungan | Metode |
|---|---|---|
| A | Nilai tunak dan konstanta waktu variabel gerbang `n`, `m`, dan `h` | Evaluasi fungsi laju transisi pada rentang tegangan yang ditentukan |
| B | Potensial istirahat, `V_rest` | Biseksi dan Newton–Raphson dengan turunan beda terpusat |
| C | Respons potensial membran dan variabel gerbang terhadap pulsa stimulus | Euler dan Runge–Kutta orde empat (RK4) |

Seluruh perhitungan numerik utama dilakukan menggunakan program C dengan standar C89. Python digunakan untuk membaca data CSV dan menghasilkan grafik.

## Struktur Repository

```text
Project-Akhir-Hodgkin-Huxley/
├── README.md
├── data/
│   ├── bagian_a.csv
│   ├── bagian_b.csv
│   └── bagian_c.csv
├── figures/
│   ├── grafik_a1_steady_state.png
│   ├── grafik_a2_tau.png
│   ├── grafik_b_frest.png
│   ├── grafik_c1_tegangan.png
│   ├── grafik_c2_gerbang.png
│   └── grafik_c3_konduktansi.png
├── scripts/
│   ├── CSVtoGraph_A.py
│   ├── CSVtoGraph_B.py
│   └── CSVtoGraph_C.py
└── src/
    ├── bagian_a.c
    ├── bagian_b.c
    └── bagian_c.c
```

## Persyaratan

- GCC atau compiler C lain yang mendukung standar C89.
- Python 3.
- Pustaka Python `matplotlib` dan `pandas`.

Instal pustaka Python yang diperlukan dengan perintah berikut:

```bash
python3 -m pip install matplotlib pandas
```

## Kompilasi dan Menjalankan Program

Jalankan perintah dari direktori utama repository.

### Bagian A — Nilai Tunak dan Konstanta Waktu

Kompilasi program:

```bash
gcc -std=c89 -pedantic -Wall -Wextra src/bagian_a.c -o bagian_a -lm
```

Jalankan program dari direktori `data` agar berkas CSV tersimpan di lokasi tersebut:

```bash
(cd data && ../bagian_a)
```

Buat grafik:

```bash
(cd data && python3 ../scripts/CSVtoGraph_A.py)
```

Script menghasilkan `grafik_nilai_tunak.png` dan `grafik_konstanta_waktu.png`. Pindahkan atau sesuaikan nama kedua berkas tersebut ke direktori `figures` apabila ingin mempertahankan penamaan pada struktur repository:

```bash
mv data/grafik_nilai_tunak.png figures/grafik_a1_steady_state.png
mv data/grafik_konstanta_waktu.png figures/grafik_a2_tau.png
```

### Bagian B — Potensial Istirahat

Kompilasi program:

```bash
gcc -std=c89 -pedantic -Wall -Wextra src/bagian_b.c -o bagian_b -lm
```

Jalankan program dari direktori `data`:

```bash
(cd data && ../bagian_b)
```

Program menghitung akar fungsi kesetimbangan menggunakan metode Biseksi dan Newton–Raphson, menampilkan ringkasan iterasi, serta menyimpan data `F(V)` ke `bagian_b.csv`.

Buat grafik:

```bash
(cd data && python3 ../scripts/CSVtoGraph_B.py)
mv data/grafik_b_frest.png figures/grafik_b_frest.png
```

### Bagian C — Simulasi Potensial Aksi

Kompilasi program:

```bash
gcc -std=c89 -pedantic -Wall -Wextra src/bagian_c.c -o bagian_c -lm
```

Jalankan program dari direktori utama repository:

```bash
./bagian_c
```

Program menyimpan hasil simulasi ke `data/bagian_c.csv`. Grafik dibuat dengan perintah:

```bash
python3 scripts/CSVtoGraph_C.py
```

Script menghasilkan tiga berkas grafik di direktori `figures`.

## Berkas Hasil

- `data/` menyimpan data numerik dalam format CSV yang dihasilkan oleh program C.
- `figures/` menyimpan grafik hasil pengolahan data CSV.
- `src/` berisi source code C untuk masing-masing bagian.
- `scripts/` berisi script Python khusus untuk visualisasi setiap bagian.

Berkas CSV dan grafik dapat dibuat ulang dengan menjalankan program dan script pada bagian terkait.

## Referensi

1. A. L. Hodgkin and A. F. Huxley, “A quantitative description of membrane current and its application to conduction and excitation in nerve,” *The Journal of Physiology*, vol. 117, no. 4, pp. 500–544, 1952.
2. S. C. Chapra and R. P. Canale, *Numerical Methods for Engineers*, 6th ed. New York: McGraw-Hill, 2010.
3. R. L. Burden, J. D. Faires, and A. M. Burden, *Numerical Analysis*, 10th ed. Boston: Cengage Learning, 2016.

## Anggota Kelompok

- Ahmad Faishal
- Immanuel Simorangkir
- Luther Sanders Medra

Program Studi Teknik Robotika dan Kecerdasan Buatan  
Fakultas Teknologi Maju dan Multidisiplin  
Universitas Airlangga — 2026
