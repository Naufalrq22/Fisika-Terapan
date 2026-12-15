# Analisis Perlambatan Gerak Rotasi pada Sistem Fidget Spinner Termodifikasi akibat Torsi Hambat Berdasarkan Prinsip Dinamika Rotasi

Repositori Tugas Besar **Fisika Terapan** dari Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember (ITS), Surabaya. Proyek ini mengkaji perlambatan rotasi sistem Fidget Spinner termodifikasi melalui studi literatur dan simulasi numerik menggunakan Python. Grafik dibuat menggunakan **Gnuplot**.

## Penulis

- **Abyan Faris Alana**
- **Muhammad Naufal Rizqulloh**
- **Ahmad Radhy, S.Si., M.Si.** — Dosen Pengampu

**Afiliasi:** Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember, Surabaya.

## Struktur Repositori

```text
fidget-spinner-termodifikasi/
├── README.md
├── fidget_spinner_gnuplot.py       # Program utama Python
├── paper.tex                       # Naskah LaTeX IEEEtran conference
├── gambar/                         # Ilustrasi, cuplikan kode, dan grafik untuk paper
└── hasil_python/                   # Dibuat otomatis saat program dijalankan
    ├── data_simulasi_baseline.csv
    ├── variasi_parameter_M0.csv
    ├── ringkasan_variasi_M0.csv
    ├── variasi_parameter_beta.csv
    ├── ringkasan_variasi_beta.csv
    ├── verifikasi_RK4.csv
    ├── uji_konvergensi_RK4.csv
    ├── ringkasan_simulasi.txt
    ├── grafik_*.gp
    └── grafik/                     # Grafik PNG keluaran Gnuplot
```

## Model dan Parameter

Model torsi hambat yang digunakan:

\[
M_h=M_0+\beta\omega,\qquad I\frac{d\omega}{dt}=-(M_0+\beta\omega).
\]

| Parameter | Nilai baseline | Satuan |
|---|---:|---|
| Momen inersia, \(I\) | \(7{,}3\times10^{-4}\) | kg m² |
| Torsi Coulomb, \(M_0\) | \(3{,}7\times10^{-5}\) | N m |
| Koefisien hambatan, \(\beta\) | \(7{,}5\times10^{-6}\) | N m s |
| Kecepatan sudut awal, \(\omega_0\) | 6,40 | rad/s |

Simulasi juga memvariasikan \(M_0\) dan \(\beta\) masing-masing pada tiga nilai, serta memeriksa solusi analitik terhadap metode Runge–Kutta orde empat (RK4) dengan beberapa interval waktu.

## Cara Menjalankan

**Persyaratan:** Python 3 dan Gnuplot terpasang di komputer. Program Python menggunakan standard library sehingga tidak memerlukan instalasi paket tambahan.

1. Simpan program utama dengan nama `fidget_spinner_gnuplot.py` di folder utama repositori.
2. Buka PowerShell pada folder tersebut, lalu jalankan:

   ```powershell
   python fidget_spinner_gnuplot.py
   ```

3. Setelah folder `hasil_python` terbentuk dan Gnuplot dikenali PowerShell, buat seluruh grafik dengan:

   ```powershell
   Get-ChildItem .\hasil_python\grafik_*.gp | ForEach-Object { gnuplot $_.FullName }
   ```

Jika perintah `gnuplot` tidak dikenali, tambahkan folder `bin` Gnuplot ke `PATH` Windows atau jalankan skrip menggunakan lokasi lengkap `gnuplot.exe`.

## Keluaran Utama

Program menghasilkan data baseline, variasi parameter, verifikasi RK4, uji konvergensi, ringkasan TXT, 13 skrip Gnuplot, dan grafik PNG. File CSV menyimpan data numerik simulasi; Excel dapat digunakan untuk membukanya, tetapi format berkas tetap `.csv`.

Hasil baseline utama adalah waktu berhenti analitik sekitar **80,955379 s** dan estimasi RK4 sekitar **80,955426 s**. Hasil variasi dan verifikasi lengkap tersedia pada file CSV di folder `hasil_python/`.

> **Catatan metodologi:** Seluruh angka dan grafik merupakan hasil simulasi berdasarkan parameter sekunder dari Gallitto et al. (2025), bukan hasil pengukuran eksperimen baru oleh kelompok. Perbandingan analitik–RK4 merupakan verifikasi numerik, bukan validasi terhadap eksperimen fisik independen.

## Referensi Utama

A. A. Gallitto, M. R. Carotenuto, G. Termini, O. R. Battaglia, and C. Fazio, “Exploring rotations by a modified fidget spinner and a smartphone,” *Physics Education*, vol. 60, no. 3, Art. no. 035004, 2025. DOI: [10.1088/1361-6552/adba33](https://doi.org/10.1088/1361-6552/adba33).
