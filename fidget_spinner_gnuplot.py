"""PROYEK FISIKA TERAPAN
Analisis Perlambatan Gerak Rotasi pada Sistem Fidget Spinner Termodifikasi

Program ini:
1. Menghitung solusi analitik model torsi hambat M_h = M0 + beta*omega.
2. Memverifikasi solusi dengan integrasi numerik Runge-Kutta orde 4 (RK4).
3. Membandingkan model utama dengan model torsi konstan.
4. Melakukan variasi parameter M0 dan beta (masing-masing tiga nilai).
5. Menguji konvergensi terhadap beberapa interval waktu.
6. Mengekspor data CSV, ringkasan TXT, dan skrip Gnuplot (.gp).

CATATAN:
- Seluruh angka merupakan simulasi berdasarkan parameter sekunder dari
  Gallitto et al. (2025), bukan pengukuran eksperimen baru kelompok.
- Grafik dibuat menggunakan GNUPLOT, bukan Matplotlib.
- Python hanya memerlukan standard library. Gnuplot harus dipasang terpisah.

Cara menjalankan:
    python fidget_spinner_gnuplot.py
Kemudian buat grafik dengan Gnuplot (lihat README.txt).
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Callable

# ================================================================
# 1. PARAMETER PENELITIAN (NILAI ACUAN DARI LITERATUR)
# ================================================================

# Gallitto et al. (2025): nilai rata-rata beserta ketidakpastian.
I = 7.3e-4             # Momen inersia sistem berputar (kg m^2)
M0 = 3.7e-5            # Torsi Coulomb rata-rata (N m)
BETA = 7.5e-6          # Koefisien torsi proporsional omega (N m s)
OMEGA0 = 6.40          # Kecepatan sudut awal (rad/s)
DT = 0.25              # Interval waktu untuk keluaran baseline (s)

# Variasi satu parameter pada satu waktu; parameter lain tetap.
VARIASI_M0 = [3.4e-5, 3.7e-5, 4.0e-5]       # N m
VARIASI_BETA = [7.1e-6, 7.5e-6, 7.9e-6]    # N m s

# Interval untuk pengujian konvergensi RK4.
DT_KONVERGENSI = [0.5, 0.25, 0.125, 0.0625]  # s

ROOT = Path(__file__).resolve().parent
FOLDER_HASIL = ROOT / "hasil_python"
FOLDER_GRAFIK = FOLDER_HASIL / "grafik"

# ================================================================
# 2. FUNGSI MODEL ANALITIK
# ================================================================

def waktu_berhenti(omega0: float, m0: float, beta: float, inertia: float) -> float:
    """Waktu berhenti analitik untuk I*domega/dt = -(M0 + beta*omega)."""
    if omega0 <= 0 or m0 <= 0 or beta <= 0 or inertia <= 0:
        raise ValueError("omega0, M0, beta, dan I harus lebih besar dari nol.")
    return (inertia / beta) * math.log(1.0 + beta * omega0 / m0)


def omega_analitik(t: float, omega0: float, m0: float, beta: float, inertia: float) -> float:
    """Kecepatan sudut analitik; bernilai nol setelah waktu berhenti."""
    ts = waktu_berhenti(omega0, m0, beta, inertia)
    if t >= ts:
        return 0.0
    nilai = (omega0 + m0 / beta) * math.exp(-(beta / inertia) * t) - m0 / beta
    return max(0.0, nilai)


def sudut_analitik(t: float, omega0: float, m0: float, beta: float, inertia: float) -> float:
    """Integral omega(t) dari 0 sampai t, dibatasi pada saat berhenti."""
    ts = waktu_berhenti(omega0, m0, beta, inertia)
    t_efektif = min(max(t, 0.0), ts)
    faktor = omega0 + m0 / beta
    return (faktor * inertia / beta) * (1.0 - math.exp(-beta * t_efektif / inertia)) - (m0 / beta) * t_efektif


def besaran_model(t: float, omega0: float, m0: float, beta: float, inertia: float) -> tuple[float, float, float, float]:
    """Mengembalikan omega, alpha, besar torsi dinamis, dan energi rotasi.

    Pada t < ts, torsi dan percepatan adalah nilai selama sistem bergerak.
    Pada t >= ts, sistem dianggap diam sehingga omega, alpha dinamis,
    torsi gesek dinamis, dan energi kinetik ditetapkan nol.
    """
    ts = waktu_berhenti(omega0, m0, beta, inertia)
    if t > ts:
        return 0.0, 0.0, 0.0, 0.0
    # Pada t = ts, alpha dan torsi yang dikembalikan adalah limit
    # sesaat sebelum berhenti (omega -> 0+): alpha -> -M0/I dan torque -> M0.
    # Setelah sistem diam (t > ts), torsi gesek dinamis dan alpha ditetapkan nol.
    omega = omega_analitik(t, omega0, m0, beta, inertia)
    torque = m0 + beta * omega
    alpha = -torque / inertia
    energy = 0.5 * inertia * omega**2
    return omega, alpha, torque, energy

# ================================================================
# 3. INTEGRASI NUMERIK RK4
# ================================================================

def turunan_omega(omega: float, m0: float, beta: float, inertia: float) -> float:
    return -(m0 + beta * omega) / inertia


def rk4_step(y: float, h: float, derivative: Callable[[float], float]) -> float:
    """Satu langkah Runge-Kutta orde 4 untuk dy/dt = derivative(y)."""
    k1 = derivative(y)
    k2 = derivative(y + 0.5 * h * k1)
    k3 = derivative(y + 0.5 * h * k2)
    k4 = derivative(y + h * k3)
    return y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def rk4_series(times: list[float], omega0: float, m0: float, beta: float, inertia: float) -> list[float]:
    """Menghitung omega RK4 pada urutan waktu tertentu."""
    values = [omega0]
    omega = omega0
    for idx in range(1, len(times)):
        h = times[idx] - times[idx - 1]
        derivative = lambda value: turunan_omega(value, m0, beta, inertia)
        omega = rk4_step(omega, h, derivative)
        # Cegah nilai negatif numerik pada batas akhir gerak.
        omega = max(0.0, omega)
        values.append(omega)
    return values


def estimasi_waktu_henti_rk4(h: float, omega0: float, m0: float, beta: float, inertia: float, batas: float) -> float:
    """Estimasi akar omega=0 dengan RK4 dan interpolasi linier langkah terakhir."""
    omega = omega0
    t = 0.0
    derivative = lambda value: turunan_omega(value, m0, beta, inertia)
    maksimum_langkah = int(math.ceil(batas / h)) + 10
    for _ in range(maksimum_langkah):
        omega_baru = rk4_step(omega, h, derivative)
        if omega_baru <= 0.0:
            penyebut = omega - omega_baru
            fraksi = omega / penyebut if penyebut != 0 else 1.0
            return t + max(0.0, min(1.0, fraksi)) * h
        omega = omega_baru
        t += h
    raise RuntimeError("RK4 tidak menemukan kondisi berhenti dalam batas langkah.")

# ================================================================
# 4. UTILITAS CSV DAN WAKTU SAMPEL
# ================================================================

def buat_waktu(ts: float, dt: float) -> list[float]:
    """Daftar waktu 0, dt, ... dan menyertakan waktu berhenti tepat."""
    if dt <= 0:
        raise ValueError("DT harus lebih besar dari nol.")
    jumlah_penuh = int(math.floor(ts / dt))
    times = [i * dt for i in range(jumlah_penuh + 1)]
    if not math.isclose(times[-1], ts, rel_tol=0.0, abs_tol=1e-10):
        times.append(ts)
    else:
        times[-1] = ts
    return times


def tulis_csv(path: Path, header: list[str], rows: list[list[object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(header)
        writer.writerows(rows)

# ================================================================
# 5. SIMULASI BASELINE DAN MODEL TORSI KONSTAN
# ================================================================

def simulasi_baseline() -> tuple[float, list[list[object]], dict[str, float]]:
    ts = waktu_berhenti(OMEGA0, M0, BETA, I)
    times = buat_waktu(ts, DT)
    omega_rk4 = rk4_series(times, OMEGA0, M0, BETA, I)

    alpha_konstan = -OMEGA0 / ts
    torsi_konstan = I * abs(alpha_konstan)
    rows: list[list[object]] = []
    errors: list[float] = []

    for index, t in enumerate(times):
        omega_b, alpha_b, torque_b, energy_b = besaran_model(t, OMEGA0, M0, BETA, I)
        omega_num = omega_rk4[index]
        omega_a = max(0.0, OMEGA0 + alpha_konstan * t)
        if t > ts:
            omega_a = 0.0
            alpha_a = 0.0
            torque_a = 0.0
        else:
            # Pada t = ts, gunakan nilai limit selama model masih bergerak.
            alpha_a = alpha_konstan
            torque_a = torsi_konstan
        energy_a = 0.5 * I * omega_a**2
        theta_b = sudut_analitik(t, OMEGA0, M0, BETA, I)
        theta_a = OMEGA0 * min(t, ts) + 0.5 * alpha_konstan * min(t, ts)**2
        error = abs(omega_num - omega_b)
        errors.append(error)
        rows.append([
            f"{t:.10f}", f"{omega_b:.12e}", f"{omega_num:.12e}", f"{omega_a:.12e}",
            f"{alpha_b:.12e}", f"{alpha_a:.12e}", f"{torque_b:.12e}", f"{torque_a:.12e}",
            f"{energy_b:.12e}", f"{energy_a:.12e}", f"{theta_b:.12e}", f"{theta_a:.12e}",
            f"{error:.12e}"
        ])

    max_error = max(errors)
    rms_error = math.sqrt(sum(value * value for value in errors) / len(errors))
    stop_rk4 = estimasi_waktu_henti_rk4(DT, OMEGA0, M0, BETA, I, ts + 2 * DT)
    info = {
        "alpha_awal": -(M0 + BETA * OMEGA0) / I,
        "torsi_awal": M0 + BETA * OMEGA0,
        "energi_awal": 0.5 * I * OMEGA0**2,
        "sudut_total_model": sudut_analitik(ts, OMEGA0, M0, BETA, I),
        "alpha_konstan": alpha_konstan,
        "torsi_konstan": torsi_konstan,
        "sudut_total_konstan": OMEGA0 * ts + 0.5 * alpha_konstan * ts**2,
        "max_error_rk4": max_error,
        "rms_error_rk4": rms_error,
        "waktu_henti_rk4": stop_rk4,
        "galat_waktu_henti": abs(stop_rk4 - ts),
    }
    header = [
        "time_s", "omega_model_B_analitik_rad_s", "omega_model_B_RK4_rad_s", "omega_model_A_rad_s",
        "alpha_model_B_rad_s2", "alpha_model_A_rad_s2", "torque_model_B_Nm", "torque_model_A_Nm",
        "energy_model_B_J", "energy_model_A_J", "theta_model_B_rad", "theta_model_A_rad",
        "error_abs_omega_rad_s"
    ]
    tulis_csv(FOLDER_HASIL / "data_simulasi_baseline.csv", header, rows)
    return ts, rows, info

# ================================================================
# 6. VARIASI PARAMETER M0 DAN BETA
# ================================================================

def simulasi_variasi_M0() -> tuple[list[float], list[float]]:
    times_stop = [waktu_berhenti(OMEGA0, value, BETA, I) for value in VARIASI_M0]
    horizon = max(times_stop)
    times = buat_waktu(horizon, DT)
    rows = []
    for t in times:
        values = [t]
        for m0 in VARIASI_M0:
            values.append(omega_analitik(t, OMEGA0, m0, BETA, I))
        rows.append([f"{v:.12e}" for v in values])
    tulis_csv(
        FOLDER_HASIL / "variasi_parameter_M0.csv",
        ["time_s", "omega_M0_3p4e-5_rad_s", "omega_M0_3p7e-5_rad_s", "omega_M0_4p0e-5_rad_s"], rows
    )
    ringkasan = [[f"{m0:.12e}", f"{ts:.12e}"] for m0, ts in zip(VARIASI_M0, times_stop)]
    tulis_csv(FOLDER_HASIL / "ringkasan_variasi_M0.csv", ["M0_Nm", "stopping_time_s"], ringkasan)
    return VARIASI_M0, times_stop


def simulasi_variasi_beta() -> tuple[list[float], list[float]]:
    times_stop = [waktu_berhenti(OMEGA0, M0, value, I) for value in VARIASI_BETA]
    horizon = max(times_stop)
    times = buat_waktu(horizon, DT)
    rows = []
    for t in times:
        values = [t]
        for beta in VARIASI_BETA:
            values.append(omega_analitik(t, OMEGA0, M0, beta, I))
        rows.append([f"{v:.12e}" for v in values])
    tulis_csv(
        FOLDER_HASIL / "variasi_parameter_beta.csv",
        ["time_s", "omega_beta_7p1e-6_rad_s", "omega_beta_7p5e-6_rad_s", "omega_beta_7p9e-6_rad_s"], rows
    )
    ringkasan = [[f"{beta:.12e}", f"{ts:.12e}"] for beta, ts in zip(VARIASI_BETA, times_stop)]
    tulis_csv(FOLDER_HASIL / "ringkasan_variasi_beta.csv", ["beta_Nms", "stopping_time_s"], ringkasan)
    return VARIASI_BETA, times_stop

# ================================================================
# 7. VERIFIKASI DAN UJI KONVERGENSI RK4
# ================================================================

def uji_konvergensi() -> list[list[float]]:
    ts = waktu_berhenti(OMEGA0, M0, BETA, I)
    t_akhir_uji = 0.95 * ts  # evaluasi galat sebelum daerah tepat berhenti
    hasil: list[list[float]] = []
    errors_by_dt: list[float] = []

    for h in DT_KONVERGENSI:
        times = buat_waktu(t_akhir_uji, h)
        numerical = rk4_series(times, OMEGA0, M0, BETA, I)
        errors = [abs(value - omega_analitik(t, OMEGA0, M0, BETA, I)) for t, value in zip(times, numerical)]
        max_error = max(errors)
        rms_error = math.sqrt(sum(value * value for value in errors) / len(errors))
        stop_estimate = estimasi_waktu_henti_rk4(h, OMEGA0, M0, BETA, I, ts + 2 * h)
        stop_error = abs(stop_estimate - ts)
        hasil.append([h, max_error, rms_error, stop_estimate, stop_error, 100.0 * stop_error / ts])
        errors_by_dt.append(max_error)

    # Orde teramati dari penurunan galat maksimum ketika dt dibagi dua.
    rows = []
    for idx, values in enumerate(hasil):
        h, max_error, rms_error, stop_estimate, stop_error, stop_error_pct = values
        if idx == 0 or max_error <= 0 or errors_by_dt[idx - 1] <= 0:
            order = ""
        else:
            order = math.log(errors_by_dt[idx - 1] / max_error, 2.0)
        rows.append([
            f"{h:.8e}", f"{max_error:.12e}", f"{rms_error:.12e}",
            f"{stop_estimate:.12e}", f"{stop_error:.12e}", f"{stop_error_pct:.8e}",
            f"{order:.6f}" if order != "" else ""
        ])
    tulis_csv(
        FOLDER_HASIL / "uji_konvergensi_RK4.csv",
        ["dt_s", "max_abs_error_omega_rad_s", "rms_error_omega_rad_s", "stopping_time_RK4_s",
         "abs_error_stopping_time_s", "relative_stop_error_percent", "observed_order"], rows
    )

    # Deret pembandingan analitik-RK4 untuk baseline.
    baseline_times = buat_waktu(ts, DT)
    baseline_num = rk4_series(baseline_times, OMEGA0, M0, BETA, I)
    verify_rows = []
    for t, num in zip(baseline_times, baseline_num):
        ana = omega_analitik(t, OMEGA0, M0, BETA, I)
        verify_rows.append([f"{t:.10f}", f"{ana:.12e}", f"{num:.12e}", f"{abs(ana-num):.12e}"])
    tulis_csv(
        FOLDER_HASIL / "verifikasi_RK4.csv",
        ["time_s", "omega_analitik_rad_s", "omega_RK4_rad_s", "absolute_error_rad_s"], verify_rows
    )
    return hasil

# ================================================================
# 8. PEMBUATAN SKRIP GNUPLOT
# ================================================================

def gp_quote(path: Path) -> str:
    """Path absolut bergaya slash dan aman untuk string Gnuplot."""
    return "'" + path.resolve().as_posix().replace("'", "\\'") + "'"


def buat_skrip_gnuplot() -> list[Path]:
    data = FOLDER_HASIL / "data_simulasi_baseline.csv"
    var_m0 = FOLDER_HASIL / "variasi_parameter_M0.csv"
    sum_m0 = FOLDER_HASIL / "ringkasan_variasi_M0.csv"
    var_beta = FOLDER_HASIL / "variasi_parameter_beta.csv"
    sum_beta = FOLDER_HASIL / "ringkasan_variasi_beta.csv"
    convergence = FOLDER_HASIL / "uji_konvergensi_RK4.csv"
    verification = FOLDER_HASIL / "verifikasi_RK4.csv"

    common = """set datafile separator comma
set encoding utf8
set grid xtics ytics
set border linewidth 1.2
set key outside bottom center
set tics out
set style line 1 lc rgb '#1565C0' lw 2.5
set style line 2 lc rgb '#E67E22' lw 2.5 dt 2
set style line 3 lc rgb '#2E8B57' lw 2.5 dt 3
set style line 4 lc rgb '#8E44AD' lw 2.5
set style line 5 lc rgb '#555555' lw 2.0 dt 4
"""

    jobs: list[tuple[str, str, str, str]] = []
    jobs.append((
        "grafik_01_kecepatan.gp", "grafik_01_kecepatan_sudut_waktu.png",
        "Kecepatan Sudut terhadap Waktu", "Waktu (s)", "Kecepatan sudut (rad/s)",
        f"plot {gp_quote(data)} using 1:2 with lines ls 1 title 'Model torsi bergantung omega (analitik)', \\\n     {gp_quote(data)} using 1:3 with lines ls 4 title 'Model torsi bergantung omega (RK4)', \\\n     {gp_quote(data)} using 1:4 with lines ls 2 title 'Model torsi konstan'"
    ))
    jobs.append((
        "grafik_02_torsi.gp", "grafik_02_torsi_hambat_waktu.png",
        "Torsi Hambat terhadap Waktu", "Waktu (s)", "Besar torsi hambat (N m)",
        f"plot {gp_quote(data)} using 1:7 with lines ls 1 title 'Model bergantung omega', \\\n     {gp_quote(data)} using 1:8 with lines ls 2 title 'Model torsi konstan'"
    ))
    jobs.append((
        "grafik_03_percepatan.gp", "grafik_03_percepatan_sudut_waktu.png",
        "Percepatan Sudut terhadap Waktu", "Waktu (s)", "Percepatan sudut (rad/s^2)",
        f"plot {gp_quote(data)} using 1:5 with lines ls 1 title 'Model bergantung omega', \\\n     {gp_quote(data)} using 1:6 with lines ls 2 title 'Model torsi konstan'"
    ))
    jobs.append((
        "grafik_04_energi.gp", "grafik_04_energi_kinetik_waktu.png",
        "Energi Kinetik Rotasi terhadap Waktu", "Waktu (s)", "Energi kinetik rotasi (J)",
        f"plot {gp_quote(data)} using 1:9 with lines ls 1 title 'Model bergantung omega', \\\n     {gp_quote(data)} using 1:10 with lines ls 2 title 'Model torsi konstan'"
    ))
    jobs.append((
        "grafik_05_torsi_vs_omega.gp", "grafik_05_torsi_vs_kecepatan.png",
        "Torsi Hambat terhadap Kecepatan Sudut", "Kecepatan sudut (rad/s)", "Besar torsi hambat (N m)",
        f"plot {gp_quote(data)} using 2:7 with lines ls 1 title 'Model bergantung omega', \\\n     {gp_quote(data)} using 4:8 with lines ls 2 title 'Model torsi konstan'"
    ))
    jobs.append((
        "grafik_06_sudut.gp", "grafik_06_sudut_rotasi_waktu.png",
        "Sudut Rotasi Kumulatif terhadap Waktu", "Waktu (s)", "Sudut rotasi (rad)",
        f"plot {gp_quote(data)} using 1:11 with lines ls 1 title 'Model bergantung omega', \\\n     {gp_quote(data)} using 1:12 with lines ls 2 title 'Model torsi konstan'"
    ))
    jobs.append((
        "grafik_07_alpha_vs_omega.gp", "grafik_07_percepatan_vs_kecepatan.png",
        "Percepatan Sudut terhadap Kecepatan Sudut", "Kecepatan sudut (rad/s)", "Percepatan sudut (rad/s^2)",
        f"plot {gp_quote(data)} using 2:5 with lines ls 1 title 'Model bergantung omega', \\\n     {gp_quote(data)} using 4:6 with lines ls 2 title 'Model torsi konstan'"
    ))
    jobs.append((
        "grafik_08_variasi_M0.gp", "grafik_08_variasi_M0_kecepatan.png",
        "Pengaruh Variasi Torsi Coulomb terhadap Kecepatan Sudut", "Waktu (s)", "Kecepatan sudut (rad/s)",
        f"plot {gp_quote(var_m0)} using 1:2 with lines ls 1 title 'M0 = 3.4e-5 N m', \\\n     {gp_quote(var_m0)} using 1:3 with lines ls 2 title 'M0 = 3.7e-5 N m', \\\n     {gp_quote(var_m0)} using 1:4 with lines ls 3 title 'M0 = 4.0e-5 N m'"
    ))
    jobs.append((
        "grafik_09_waktu_vs_M0.gp", "grafik_09_waktu_berhenti_vs_M0.png",
        "Pengaruh Torsi Coulomb terhadap Waktu Berhenti", "Torsi Coulomb M0 (N m)", "Waktu berhenti (s)",
        f"plot {gp_quote(sum_m0)} using 1:2 with linespoints ls 4 pt 7 title 'Waktu berhenti'"
    ))
    jobs.append((
        "grafik_10_variasi_beta.gp", "grafik_10_variasi_beta_kecepatan.png",
        "Pengaruh Variasi Koefisien beta terhadap Kecepatan Sudut", "Waktu (s)", "Kecepatan sudut (rad/s)",
        f"plot {gp_quote(var_beta)} using 1:2 with lines ls 1 title 'beta = 7.1e-6 N m s', \\\n     {gp_quote(var_beta)} using 1:3 with lines ls 2 title 'beta = 7.5e-6 N m s', \\\n     {gp_quote(var_beta)} using 1:4 with lines ls 3 title 'beta = 7.9e-6 N m s'"
    ))
    jobs.append((
        "grafik_11_waktu_vs_beta.gp", "grafik_11_waktu_berhenti_vs_beta.png",
        "Pengaruh Koefisien beta terhadap Waktu Berhenti", "Koefisien beta (N m s)", "Waktu berhenti (s)",
        f"plot {gp_quote(sum_beta)} using 1:2 with linespoints ls 4 pt 7 title 'Waktu berhenti'"
    ))
    jobs.append((
        "grafik_12_verifikasi_RK4.gp", "grafik_12_verifikasi_analitik_RK4.png",
        "Verifikasi Kecepatan Sudut: Analitik dan RK4", "Waktu (s)", "Kecepatan sudut (rad/s)",
        f"plot {gp_quote(verification)} using 1:2 with lines ls 1 title 'Analitik', \\\n     {gp_quote(verification)} using 1:3 with points ls 4 pt 7 ps 0.45 title 'RK4'"
    ))
    jobs.append((
        "grafik_13_konvergensi.gp", "grafik_13_konvergensi_RK4.png",
        "Uji Konvergensi RK4", "Interval waktu dt (s)", "Galat maksimum omega (rad/s)",
        f"set logscale xy\nplot {gp_quote(convergence)} using 1:2 with linespoints ls 4 pt 7 title 'Galat maksimum RK4'\nunset logscale xy"
    ))

    made: list[Path] = []
    for script_name, png_name, title, xlabel, ylabel, plot_cmd in jobs:
        gp_path = FOLDER_HASIL / script_name
        png_path = FOLDER_GRAFIK / png_name
        content = (
            "# Dibuat otomatis oleh fidget_spinner_gnuplot.py\n"
            "set terminal pngcairo size 1600,1000 enhanced font 'Times New Roman,14'\n"
            f"set output {gp_quote(png_path)}\n"
            + common
            + f"set title '{title}' font ',16'\n"
            + f"set xlabel '{xlabel}'\n"
            + f"set ylabel '{ylabel}'\n"
            + plot_cmd + "\n"
            + "unset output\n"
        )
        gp_path.write_text(content, encoding="utf-8")
        made.append(gp_path)
    return made

# ================================================================
# 9. RINGKASAN DAN PEMERIKSAAN KONSISTENSI
# ================================================================

def tulis_ringkasan(ts: float, info: dict[str, float], hasil_konvergensi: list[list[float]],
                    m0_stops: list[float], beta_stops: list[float], jumlah_gp: int) -> None:
    cek_awal = math.isclose(omega_analitik(0.0, OMEGA0, M0, BETA, I), OMEGA0, rel_tol=1e-12)
    cek_monoton = all(
        omega_analitik(t, OMEGA0, M0, BETA, I) >= omega_analitik(t + 0.1, OMEGA0, M0, BETA, I)
        for t in [0.0, 1.0, 10.0, 30.0, 60.0]
    )
    cek_energi = besaran_model(0.0, OMEGA0, M0, BETA, I)[3] > 0
    hasil = [
        "RINGKASAN SIMULASI FIDGET SPINNER TERMODIFIKASI",
        "====================================================",
        "Jenis hasil: SIMULASI NUMERIK BERBASIS PARAMETER LITERATUR",
        "Bukan hasil pengukuran eksperimen baru kelompok.",
        "",
        "PARAMETER BASELINE",
        f"Momen inersia I              = {I:.8e} kg m^2",
        f"Torsi Coulomb M0              = {M0:.8e} N m",
        f"Koefisien beta                = {BETA:.8e} N m s",
        f"Kecepatan sudut awal omega0   = {OMEGA0:.6f} rad/s",
        f"Interval keluaran baseline   = {DT:.6f} s",
        "",
        "HASIL BASELINE",
        f"Waktu berhenti analitik       = {ts:.8f} s",
        f"Torsi hambat awal             = {info['torsi_awal']:.8e} N m",
        f"Percepatan sudut awal         = {info['alpha_awal']:.8e} rad/s^2",
        f"Energi kinetik rotasi awal    = {info['energi_awal']:.8e} J",
        f"Sudut total model utama       = {info['sudut_total_model']:.8f} rad",
        f"Waktu berhenti RK4 (dt={DT})  = {info['waktu_henti_rk4']:.8f} s",
        f"Galat waktu berhenti RK4      = {info['galat_waktu_henti']:.8e} s",
        f"Galat maksimum omega RK4      = {info['max_error_rk4']:.8e} rad/s",
        f"Galat RMS omega RK4           = {info['rms_error_rk4']:.8e} rad/s",
        "",
        "MODEL TORSI KONSTAN PEMBANDING",
        f"Percepatan sudut konstan      = {info['alpha_konstan']:.8e} rad/s^2",
        f"Torsi konstan                 = {info['torsi_konstan']:.8e} N m",
        f"Sudut total model konstan     = {info['sudut_total_konstan']:.8f} rad",
        "Catatan: waktu berhenti model konstan sengaja disamakan dengan model utama.",
        "Model konstan merupakan pembanding matematis, bukan pengukuran independen.",
        "",
        "HASIL VARIASI PARAMETER",
        "M0 (N m) dan waktu berhenti (s):",
    ]
    hasil.extend([f"  {m0:.8e} : {stop:.8f} s" for m0, stop in zip(VARIASI_M0, m0_stops)])
    hasil.append("beta (N m s) dan waktu berhenti (s):")
    hasil.extend([f"  {beta:.8e} : {stop:.8f} s" for beta, stop in zip(VARIASI_BETA, beta_stops)])
    hasil.extend([
        "",
        "UJI KONVERGENSI RK4",
        "dt (s) | galat maksimum omega (rad/s) | galat waktu berhenti (s) | orde teramati",
    ])
    for idx, row in enumerate(hasil_konvergensi):
        dt, maxerr, _rms, _tsrk4, stoperr, _pct = row
        order = "-" if idx == 0 else f"{math.log(hasil_konvergensi[idx-1][1] / maxerr, 2.0):.3f}"
        hasil.append(f"{dt:.6f} | {maxerr:.8e} | {stoperr:.8e} | {order}")
    hasil.extend([
        "",
        "PEMERIKSAAN KONSISTENSI",
        f"omega(0) = omega0              : {'LULUS' if cek_awal else 'GAGAL'}",
        f"Kecepatan sudut tidak naik     : {'LULUS' if cek_monoton else 'GAGAL'}",
        f"Energi awal bernilai positif   : {'LULUS' if cek_energi else 'GAGAL'}",
        f"Jumlah skrip Gnuplot dibuat    : {jumlah_gp}",
        "",
        "CATATAN METODOLOGI",
        "1. M0 dan beta menggunakan nilai rata-rata dari Gallitto et al. (2025).",
        "2. omega0 = 6.40 rad/s merupakan kondisi awal simulasi yang dipilih.",
        "3. Kombinasi nilai rata-rata tersebut bukan fitting khusus untuk satu kurva eksperimen.",
        "4. Variasi M0 dan beta dilakukan satu per satu; parameter lainnya tetap.",
        "5. RK4 digunakan sebagai pemeriksaan numerik terhadap solusi analitik.",
        "6. Hasil simulasi tidak boleh disebut sebagai data pengukuran eksperimen kelompok.",
    ])
    (FOLDER_HASIL / "ringkasan_simulasi.txt").write_text("\n".join(hasil), encoding="utf-8")

# ================================================================
# 10. PROGRAM UTAMA
# ================================================================

def main() -> None:
    FOLDER_HASIL.mkdir(parents=True, exist_ok=True)
    FOLDER_GRAFIK.mkdir(parents=True, exist_ok=True)

    ts, _baseline_rows, info = simulasi_baseline()
    _m0_values, m0_stops = simulasi_variasi_M0()
    _beta_values, beta_stops = simulasi_variasi_beta()
    convergence = uji_konvergensi()
    scripts = buat_skrip_gnuplot()
    tulis_ringkasan(ts, info, convergence, m0_stops, beta_stops, len(scripts))

    print("\n====================================================")
    print(" SIMULASI FIDGET SPINNER TERMODIFIKASI")
    print("====================================================")
    print("Metode utama       : Solusi analitik")
    print("Verifikasi numerik : Runge-Kutta orde 4 (RK4)")
    print("Visualisasi        : Gnuplot")
    print("----------------------------------------------------")
    print(f"Momen inersia I       : {I:.6e} kg m^2")
    print(f"Torsi Coulomb M0      : {M0:.6e} N m")
    print(f"Koefisien beta        : {BETA:.6e} N m s")
    print(f"Kecepatan awal omega0 : {OMEGA0:.3f} rad/s")
    print(f"Waktu berhenti analitik: {ts:.6f} s")
    print(f"Waktu berhenti RK4     : {info['waktu_henti_rk4']:.6f} s")
    print(f"Galat maksimum omega  : {info['max_error_rk4']:.6e} rad/s")
    print("----------------------------------------------------")
    print("File CSV, ringkasan, dan skrip Gnuplot telah dibuat.")
    print(f"Folder hasil: {FOLDER_HASIL}")
    print(f"Skrip Gnuplot: {len(scripts)} file")
    print("\nUntuk membuat seluruh grafik, jalankan di PowerShell:")
    print("Get-ChildItem .\\hasil_python\\grafik_*.gp | ForEach-Object { gnuplot $_.FullName }")
    print("\nCATATAN: hasil ini merupakan simulasi berbasis parameter jurnal, bukan pengukuran baru kelompok.")


if __name__ == "__main__":
    main()
