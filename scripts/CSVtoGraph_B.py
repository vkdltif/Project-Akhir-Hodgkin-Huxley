import csv
import matplotlib.pyplot as plt

# ============================================================
# CSV TO GRAPH - BAGIAN B: POTENSIAL ISTIRAHAT
# ============================================================

# ------------------------------------------------------------
# 1. BACA DATA CSV HASIL PROGRAM C89
# ------------------------------------------------------------

def baca_csv(nama_file):
    data = {}

    with open(nama_file, mode='r', encoding='utf-8') as f:
        reader = csv.DictReader(f)

        for col in reader.fieldnames:
            data[col] = []

        for row in reader:
            for col in reader.fieldnames:
                data[col].append(float(row[col]))

    return data


data = baca_csv('bagian_b.csv')

V = data['V']
F = data['F_rest']

# ------------------------------------------------------------
# 2. MENENTUKAN POSISI AKAR UNTUK PENANDA GRAFIK
# ------------------------------------------------------------

V_rest = None

for i in range(len(V) - 1):
    if F[i] * F[i + 1] <= 0.0:
        # Interpolasi linear hanya digunakan untuk posisi penanda grafik.
        # Nilai akar numerik utama diperoleh dari program C89.
        V_rest = V[i] - F[i] * (V[i + 1] - V[i]) / (F[i + 1] - F[i])
        break

# ------------------------------------------------------------
# 3. MEMBUAT GRAFIK F(V)
# ------------------------------------------------------------

plt.figure(figsize=(7.5, 4.2))

plt.plot(V, F, color='tab:blue', linewidth=2, label=r'$F(V)$ (Eq. 18)')
plt.axhline(0.0, color='black', linewidth=1, linestyle='--')

if V_rest is not None:
    plt.plot(V_rest, 0.0, 'ro', markersize=7,
             label=rf'Akar $V_{{rest}} \approx {V_rest:.2f}$ mV')

plt.title(r'Fungsi Kesetimbangan $F(V)$ pada Selang $[-80, -50]$ mV')
plt.xlabel(r'Tegangan Membran $V$ (mV)')
plt.ylabel(r'$F(V)$ ($\mu\mathrm{A/cm}^2$)')
plt.grid(True, alpha=0.3)
plt.legend()
plt.tight_layout()
plt.savefig('grafik_b_frest.png', dpi=300)
plt.close()

print('Grafik Bagian B berhasil disimpan ke grafik_b_frest.png')
