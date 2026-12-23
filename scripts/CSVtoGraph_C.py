import csv
from pathlib import Path

import matplotlib.pyplot as plt

# ============================================================
# CSV TO GRAPH - BAGIAN C: SIMULASI POTENSIAL AKSI
# ============================================================

ROOT_DIR = Path(__file__).resolve().parents[1]
CSV_FILE = ROOT_DIR / 'data' / 'bagian_c.csv'
FIGURE_DIR = ROOT_DIR / 'figures'


def baca_csv(nama_file):
    """Membaca seluruh kolom numerik dari CSV hasil program C89."""
    data = {}

    with nama_file.open(mode='r', encoding='utf-8', newline='') as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None:
            raise ValueError('CSV tidak memiliki header.')

        for col in reader.fieldnames:
            data[col] = []

        for nomor_baris, row in enumerate(reader, start=2):
            for col in reader.fieldnames:
                try:
                    data[col].append(float(row[col]))
                except (TypeError, ValueError) as exc:
                    raise ValueError(
                        f'Nilai tidak valid pada baris {nomor_baris}, kolom {col}.'
                    ) from exc

    return data


def periksa_kolom(data, kolom):
    """Memastikan semua kolom yang diperlukan tersedia dan berisi data."""
    for nama in kolom:
        if nama not in data:
            raise ValueError(f'Kolom {nama} tidak ditemukan di CSV.')
        if not data[nama]:
            raise ValueError(f'Kolom {nama} tidak memiliki data.')


def buat_grafik(data):
    t = data['t']
    periksa_kolom(data, [
        't', 'I_stim',
        'V_eul', 'V_rk4',
        'm_eul', 'm_rk4', 'h_eul', 'h_rk4', 'n_eul', 'n_rk4',
        'gNa_eul', 'gNa_rk4', 'gK_eul', 'gK_rk4'
    ])

    if len(t) < 2:
        raise ValueError('Data CSV terlalu sedikit untuk dibuat grafik.')

    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.size': 10})

    # --------------------------------------------------------
    # GRAFIK C1: PERBANDINGAN POTENSIAL MEMBRAN V(t)
    # --------------------------------------------------------
    idx_peak = max(range(len(data['V_rk4'])),
                   key=lambda i: data['V_rk4'][i])
    t_peak = t[idx_peak]
    v_peak = data['V_rk4'][idx_peak]

    fig, ax = plt.subplots(figsize=(8.0, 4.6))
    ax.axvspan(5.0, 6.0, color='gold', alpha=0.25,
               label=r'Pulsa $I_{\mathrm{stim}} = 10\,\mu\mathrm{A/cm}^2$')
    ax.plot(t, data['V_eul'], label=r'Euler ($\Delta t = 0.01$ ms)',
            linewidth=1.8, linestyle='--')
    ax.plot(t, data['V_rk4'], label=r'RK4 ($\Delta t = 0.01$ ms)',
            linewidth=1.8)
    ax.set_title('Simulasi Potensial Aksi $V(t)$: Perbandingan Metode Euler dan RK4')
    ax.set_xlabel('Waktu $t$ (ms)')
    ax.set_ylabel('Potensial Membran $V$ (mV)')
    ax.set_xlim(0, 30)
    ax.grid(True, alpha=0.3)
    ax.legend(loc='upper right')

    # Perbesaran di sekitar puncak untuk memperlihatkan selisih kedua metode.
    axins = ax.inset_axes([0.52, 0.22, 0.43, 0.40])
    axins.plot(t, data['V_eul'], linewidth=1.8, linestyle='--')
    axins.plot(t, data['V_rk4'], linewidth=1.8)
    axins.set_xlim(t_peak - 1.0, t_peak + 1.5)
    axins.set_ylim(v_peak - 15.0, v_peak + 3.0)
    axins.set_title('Zoom Sekitar Puncak', fontsize=8.5)
    axins.grid(True, alpha=0.3)
    ax.indicate_inset_zoom(axins, edgecolor='gray')

    plt.tight_layout()
    plt.savefig(FIGURE_DIR / 'grafik_c1_tegangan.png', dpi=300)
    plt.close(fig)

    # --------------------------------------------------------
    # GRAFIK C2: DINAMIKA VARIABEL GERBANG m(t), h(t), n(t)
    # --------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8.0, 4.8))
    ax.axvspan(5.0, 6.0, color='gold', alpha=0.2,
               label='Pulsa stimulus (5-6 ms)')
    ax.plot(t, data['m_rk4'], color='tab:blue', linewidth=2,
            label='$m(t)$ RK4')
    ax.plot(t, data['m_eul'], color='tab:blue', linewidth=1.5,
            linestyle=':', label='$m(t)$ Euler')
    ax.plot(t, data['h_rk4'], color='tab:orange', linewidth=2,
            label='$h(t)$ RK4')
    ax.plot(t, data['h_eul'], color='tab:orange', linewidth=1.5,
            linestyle=':', label='$h(t)$ Euler')
    ax.plot(t, data['n_rk4'], color='tab:green', linewidth=2,
            label='$n(t)$ RK4')
    ax.plot(t, data['n_eul'], color='tab:green', linewidth=1.5,
            linestyle=':', label='$n(t)$ Euler')
    ax.set_title('Dinamika Variabel Gerbang $m(t), h(t), n(t)$: Euler vs RK4')
    ax.set_xlabel('Waktu $t$ (ms)')
    ax.set_ylabel('Peluang Gerbang (tak berdimensi)')
    ax.set_xlim(0, 30)
    ax.set_ylim(-0.05, 1.05)
    ax.grid(True, alpha=0.3)
    ax.legend(ncol=2, fontsize=8.5)
    plt.tight_layout()
    plt.savefig(FIGURE_DIR / 'grafik_c2_gerbang.png', dpi=300)
    plt.close(fig)

    # --------------------------------------------------------
    # GRAFIK C3: KONDUKTANSI KANAL ION gNa(t) DAN gK(t)
    # --------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8.0, 4.6))
    ax.axvspan(5.0, 6.0, color='gold', alpha=0.2,
               label='Pulsa stimulus (5-6 ms)')
    ax.plot(t, data['gNa_rk4'], color='tab:red', linewidth=2,
            label=r'$g_{\mathrm{Na}}(t)$ RK4')
    ax.plot(t, data['gNa_eul'], color='tab:red', linewidth=1.5,
            linestyle=':', label=r'$g_{\mathrm{Na}}(t)$ Euler')
    ax.plot(t, data['gK_rk4'], color='tab:purple', linewidth=2,
            label=r'$g_{\mathrm{K}}(t)$ RK4')
    ax.plot(t, data['gK_eul'], color='tab:purple', linewidth=1.5,
            linestyle=':', label=r'$g_{\mathrm{K}}(t)$ Euler')
    ax.set_title(r'Konduktansi Kanal Ion $g_{\mathrm{Na}}(t)$ dan $g_{\mathrm{K}}(t)$: Euler vs RK4')
    ax.set_xlabel('Waktu $t$ (ms)')
    ax.set_ylabel(r'Konduktansi ($\mathrm{mS/cm}^2$)')
    ax.set_xlim(0, 30)
    ax.grid(True, alpha=0.3)
    ax.legend()
    plt.tight_layout()
    plt.savefig(FIGURE_DIR / 'grafik_c3_konduktansi.png', dpi=300)
    plt.close(fig)

    print('Grafik Bagian C berhasil dibuat:')
    print(FIGURE_DIR / 'grafik_c1_tegangan.png')
    print(FIGURE_DIR / 'grafik_c2_gerbang.png')
    print(FIGURE_DIR / 'grafik_c3_konduktansi.png')


def main():
    if not CSV_FILE.exists():
        raise FileNotFoundError(
            f'File {CSV_FILE} tidak ditemukan. Jalankan bagian_c terlebih dahulu.'
        )

    data = baca_csv(CSV_FILE)
    buat_grafik(data)


if __name__ == '__main__':
    main()
