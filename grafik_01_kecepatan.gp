# Dibuat otomatis oleh fidget_spinner_gnuplot.py
set terminal pngcairo size 1600,1000 enhanced font 'Times New Roman,14'
set output 'C:/Users/intel/Downloads/paket_fidget_spinner_vscode_pemula/hasil_python/grafik/grafik_01_kecepatan_sudut_waktu.png'
set datafile separator comma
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
set title 'Kecepatan Sudut terhadap Waktu' font ',16'
set xlabel 'Waktu (s)'
set ylabel 'Kecepatan sudut (rad/s)'
plot 'C:/Users/intel/Downloads/paket_fidget_spinner_vscode_pemula/hasil_python/data_simulasi_baseline.csv' using 1:2 with lines ls 1 title 'Model torsi bergantung omega (analitik)', \
     'C:/Users/intel/Downloads/paket_fidget_spinner_vscode_pemula/hasil_python/data_simulasi_baseline.csv' using 1:3 with lines ls 4 title 'Model torsi bergantung omega (RK4)', \
     'C:/Users/intel/Downloads/paket_fidget_spinner_vscode_pemula/hasil_python/data_simulasi_baseline.csv' using 1:4 with lines ls 2 title 'Model torsi konstan'
unset output
