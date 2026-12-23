import pandas as pd
import matplotlib.pyplot as plt

data = pd.read_csv("bagian_a.csv")

# Grafik 1: Nilai tunak (n_inf, m_inf, h_inf) vs V
plt.figure(figsize=(8, 5))
plt.plot(data["V"], data["n_inf"], label=r"$n_\infty(V)$", linewidth=2)
plt.plot(data["V"], data["m_inf"], label=r"$m_\infty(V)$", linewidth=2)
plt.plot(data["V"], data["h_inf"], label=r"$h_\infty(V)$", linewidth=2)
plt.title("Nilai Tunak Variabel Gerbang vs Tegangan Membran")
plt.xlabel("Tegangan membran, V (mV)")
plt.ylabel("Nilai tunak")
plt.ylim(-0.05, 1.05)
plt.grid(True, linestyle="--", alpha=0.6)
plt.legend()
plt.tight_layout()
plt.savefig("grafik_nilai_tunak.png", dpi=300)

# Grafik 2: Konstanta waktu (tau_n, tau_m, tau_h) vs V
plt.figure(figsize=(8, 5))
plt.plot(data["V"], data["tau_n"], label=r"$\tau_n(V)$", linewidth=2)
plt.plot(data["V"], data["tau_m"], label=r"$\tau_m(V)$", linewidth=2)
plt.plot(data["V"], data["tau_h"], label=r"$\tau_h(V)$", linewidth=2)
plt.title("Konstanta Waktu Variabel Gerbang vs Tegangan Membran")
plt.xlabel("Tegangan membran, V (mV)")
plt.ylabel("Konstanta waktu (ms)")
plt.grid(True, linestyle="--", alpha=0.6)
plt.legend()
plt.tight_layout()
plt.savefig("grafik_konstanta_waktu.png", dpi=300)

plt.show()
    
