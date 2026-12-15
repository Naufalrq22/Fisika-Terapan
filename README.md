Analisis Perlambatan Gerak Rotasi pada Sistem Fidget Spinner Termodifikasi akibat Torsi Hambat Berdasarkan Prinsip Dinamika Rotasi
Repositori Tugas Besar Fisika Terapan dari Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember (ITS), Surabaya. Proyek ini mengkaji perlambatan rotasi sistem Fidget Spinner termodifikasi melalui studi literatur dan simulasi numerik menggunakan Python. Grafik dibuat menggunakan Gnuplot.
Penulis
- Abyan Faris Alana
- Muhammad Naufal Rizqulloh
- Ahmad Radhy, S.Si., M.Si. — Dosen Pengampu
Afiliasi: Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember, Surabaya.
Struktur Repositori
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
    └── grafik/                     # Gambar keluaran Gnuplot
Model dan Parameter
Model torsi hambat yang digunakan:
\[
M_h = M_0 + \beta\omega, \qquad
I\frac{d\omega}{dt} = -(M_0 + \beta\omega).
\]
Parameter	Nilai baseline	Satuan
Momen inersia, $I$	$7{,}3 \times 10^{-4}$	kg m$^2$
Torsi Coulomb, $M_0$	$3{,}7 \times 10^{-5}$	N m
Koefisien hambatan, $\beta$	$7{,}5 \times 10^{-6}$	N m s
Kecepatan sudut awal, $\omega_0$	6,40	rad/s


Simulasi memvariasikan $M_0$ dan $\beta$ masing-masing pada tiga nilai. Program juga membandingkan solusi analitik dengan metode Runge–Kutta orde empat (RK4) menggunakan beberapa interval waktu.
Cara Menjalankan
Persyaratan: Python 3 dan Gnuplot telah terpasang. Program Python menggunakan standard library sehingga tidak memerlukan instalasi paket tambahan.
1. Simpan fidget_spinner_gnuplot.py di folder utama repositori.
2. Buka PowerShell pada folder tersebut, lalu jalankan:
   python fidget_spinner_gnuplot.py
3. Setelah folder hasil_python terbentuk dan Gnuplot dikenali PowerShell, jalankan seluruh skrip grafik:
   Get-ChildItem .\hasil_python\grafik_*.gp | ForEach-Object { gnuplot $_.FullName }
Jika perintah gnuplot tidak dikenali, tambahkan folder bin Gnuplot ke PATH Windows atau jalankan melalui lokasi lengkap gnuplot.exe.
Keluaran Utama
Program menghasilkan CSV baseline, variasi parameter, verifikasi RK4, uji konvergensi, ringkasan TXT, skrip Gnuplot, dan gambar grafik. Berkas CSV berisi data numerik simulasi dan dapat dibuka menggunakan Microsoft Excel tanpa mengubah ekstensi .csv.

Hasil baseline utama adalah waktu berhenti analitik sekitar 80,955379 s dan estimasi RK4 sekitar 80,955426 s. Rincian variasi dan verifikasi tersedia pada berkas CSV di folder hasil_python/.
Catatan metodologi: Seluruh angka dan grafik merupakan hasil simulasi berdasarkan parameter sekunder dari Gallitto et al. (2025), bukan hasil pengukuran eksperimen baru oleh kelompok. Perbandingan analitik–RK4 merupakan verifikasi numerik, bukan validasi terhadap eksperimen fisik independen.

Referensi Utama
A. A. Gallitto, M. R. Carotenuto, G. Termini, O. R. Battaglia, and C. Fazio, “Exploring rotations by a modified fidget spinner and a smartphone,” Physics Education, vol. 60, no. 3, Art. no. 035004, 2025. DOI: 10.1088/1361-6552/adba33.
