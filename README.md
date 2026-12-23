# Project Akhir Metode Numerik — Model Hodgkin–Huxley

Repository ini berisi implementasi numerik model Hodgkin–Huxley untuk project akhir mata kuliah Metode Numerik. Program perhitungan utama ditulis dalam bahasa C standar C89, sedangkan Python digunakan untuk membaca berkas CSV dan membuat grafik.

## Struktur repository

```text
Project-Akhir-Hodgkin-Huxley/
├── README.md
├── src/
│   ├── bagian_a.c
│   ├── bagian_b.c
│   └── bagian_c.c
├── data/
│   ├── bagian_a.csv
│   ├── bagian_b.csv
│   └── bagian_c.csv
├── scripts/
│   ├── CSVtoGraph_A.py
│   ├── CSVtoGraph_B.py
│   └── CSVtoGraph_C.py
└── figures/
    ├── grafik_a1_steady_state.png
    ├── grafik_a2_tau.png
    ├── grafik_b_frest.png
    ├── grafik_c1_tegangan.png
    ├── grafik_c2_gerbang.png
    └── grafik_c3_konduktansi.png
```

Setiap bagian memiliki program C, data CSV, dan script visualisasi masing-masing. Nama berkas pada repository sebaiknya dipertahankan agar sesuai dengan pemanggilan file di dalam program.

## Persyaratan

- GCC atau compiler C yang mendukung standar C89.
- Python 3.
- Pustaka `matplotlib` untuk membuat grafik.

Instalasi `matplotlib` (jika belum tersedia):

```bash
python3 -m pip install matplotlib
```

## Bagian A — Nilai tunak dan konstanta waktu gerbang

Program Bagian A menghitung nilai tunak dan konstanta waktu variabel gerbang pada rentang tegangan -100 sampai 50 mV dengan langkah 0,5 mV. Program juga menangani singularitas pada persamaan laju transisi.

Source code: `src/bagian_a.c`  
Data: `data/bagian_a.csv`  
Visualisasi: `scripts/CSVtoGraph_A.py`

Kompilasi dilakukan dengan standar C89. Perhatikan nama file keluaran CSV yang ditetapkan di dalam source code Bagian A dan pastikan hasilnya disimpan sebagai `data/bagian_a.csv` sebelum menjalankan script grafik.

## Bagian B — Pencarian potensial istirahat

Program Bagian B mencari akar fungsi kesetimbangan `F(V) = 0` menggunakan metode Biseksi dan Newton–Raphson. Turunan untuk Newton–Raphson dihampiri dengan beda terpusat.

Source code: `src/bagian_b.c`  
Data: `data/bagian_b.csv`  
Visualisasi: `scripts/CSVtoGraph_B.py`

Parameter utama sesuai instruksi project:

- Interval Biseksi: `[-80, -50]` mV.
- Tebakan awal Newton–Raphson: `-70` mV.
- Toleransi: `1e-6` mV.
- Ukuran langkah beda terpusat: `1e-5` mV.

Kompilasi dilakukan dengan standar C89. Perhatikan nama file keluaran CSV yang ditetapkan di dalam source code Bagian B dan pastikan hasilnya disimpan sebagai `data/bagian_b.csv` sebelum menjalankan script grafik.

## Bagian C — Simulasi potensial aksi

Program Bagian C menyelesaikan sistem persamaan diferensial Hodgkin–Huxley menggunakan metode Euler dan Runge–Kutta orde empat (RK4). Kondisi awal menggunakan nilai potensial istirahat dari hasil Bagian B.

Source code: `src/bagian_c.c`  
Data keluaran: `data/bagian_c.csv`  
Script grafik: `scripts/CSVtoGraph_C.py`

### Kompilasi dan menjalankan program C

Jalankan perintah berikut dari direktori utama repository:

```bash
gcc -std=c89 -pedantic -Wall -Wextra src/bagian_c.c -o bagian_c -lm
./bagian_c
```

Program akan menyimpan hasil simulasi secara otomatis ke `data/bagian_c.csv`. Lokasi keluaran dapat diganti dengan memberikan path sebagai argumen, misalnya:

```bash
./bagian_c data/bagian_c.csv
```

### Membuat grafik Bagian C

Setelah CSV berhasil dibuat, jalankan:

```bash
python3 scripts/CSVtoGraph_C.py
```

Tiga grafik akan disimpan ke direktori `figures/`:

1. `grafik_c1_tegangan.png` — perbandingan potensial membran `V(t)`.
2. `grafik_c2_gerbang.png` — perbandingan variabel gerbang `m(t)`, `h(t)`, dan `n(t)`.
3. `grafik_c3_konduktansi.png` — perbandingan konduktansi kanal `gNa(t)` dan `gK(t)`.

### Parameter simulasi

- Rentang waktu: `0` sampai `30` ms.
- Ukuran langkah: `0.01` ms.
- Pulsa stimulus: `10 µA/cm²` untuk `5 ≤ t < 6` ms.
- Metode integrasi: Euler dan RK4.
- Jumlah langkah: 3000 (3001 titik data, termasuk kondisi awal).

Seluruh perhitungan numerik dilakukan di program C. Script Python hanya membaca CSV dan menghasilkan grafik.

## Catatan

- Jalankan program dari direktori utama repository, kecuali jika petunjuk pada masing-masing source code menyatakan lain.
- Berkas CSV merupakan keluaran program C dan dapat dibuat ulang dengan menjalankan program terkait.
- Grafik dapat dibuat ulang dengan menjalankan script Python yang sesuai.
- Pastikan file CSV tersedia pada direktori `data/` sebelum menjalankan script visualisasi.
