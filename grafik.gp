# Visualisasi hasil simulasi toren air dengan katup pelampung.
# Jalankan dari folder proyek setelah simulasi.py:  gnuplot grafik.gp

# Grafik utama: ditampilkan selebar 0,78 x textwidth pada naskah IEEEtran.
set terminal pngcairo size 1000,620 enhanced font 'DejaVu Sans,20'
set datafile separator ','
set datafile columnheaders
set grid back lc rgb '#cfd8e3' lw 2
set border 3
set tics nomirror

set style line 1 lc rgb '#116c79' lw 4 pt 7 ps 1.8
set style line 2 lc rgb '#c2541c' lw 4 pt 9 ps 1.8
set style line 3 lc rgb '#3c5a8a' lw 4 pt 5 ps 1.8
set style line 9 lc rgb '#9aa7b8' lw 3 dt 2

# --- Grafik 1: bukaan katup terhadap tinggi air -----------------------------
set output 'grafik/bukaan_katup.png'
unset key
set xlabel 'Tinggi air dalam toren (m)'
set ylabel 'Fraksi bukaan katup'
set xrange [0.760:0.848]
set yrange [-0.05:1.10]
set xtics 0.02
set ytics 0.25
set arrow from 0.817231,-0.05 to 0.817231,1.10 nohead ls 9
set label 'katup tertutup' at 0.8185,0.72 tc rgb '#5b6878' font 'DejaVu Sans,17'
plot 'data/bukaan_katup.csv' using 1:2 with lines ls 1
unset arrow
unset label

# --- Grafik 2: kurva pengisian untuk tiga beda tekanan ----------------------
set output 'grafik/pengisian_waktu.png'
set key right bottom
set xlabel 'Waktu (menit)'
set ylabel 'Tinggi air dalam toren (m)'
set xrange [0:30]
set yrange [0:0.92]
set xtics 5
set ytics 0.2
plot 'data/kurva_pengisian.csv' using 1:2 with lines ls 3 title '100 kPa', \
     '' using 1:3 with lines ls 1 title '150 kPa', \
     '' using 1:4 with lines ls 2 title '250 kPa'

# --- Grafik 3: waktu pengisian dan volume terhadap beda tekanan -------------
set output 'grafik/tekanan_waktu_volume.png'
set key right top
set xlabel 'Beda tekanan suplai (kPa)'
set ylabel 'Waktu mencapai 99 persen (menit)'
set y2label 'Volume tersimpan (L)'
set ytics nomirror
set y2tics
set xrange [80:270]
set yrange [15:28]
set y2range [634:652]
set xtics (100,150,250)
set ytics 2
set y2tics 4
plot 'data/tekanan_kPa.csv' using 1:6 with linespoints ls 1 title 'waktu' axes x1y1, \
     '' using 1:5 with linespoints ls 2 title 'volume' axes x1y2
unset y2label
unset y2tics

# --- Grafik 4: volume tersimpan terhadap diameter pelampung -----------------
# Dua grafik berikut ditampilkan berdampingan selebar 0,49 x textwidth,
# sehingga kanvasnya diperkecil agar ukuran huruf tampilnya sama.
set terminal pngcairo size 640,480 enhanced font 'DejaVu Sans,19'
set output 'grafik/volume_diameter.png'
unset key
set xlabel 'Diameter pelampung (mm)'
set ylabel 'Volume tersimpan (L)'
set xrange [90:160]
set yrange [630:654]
set xtics (100,120,150)
set ytics 5
plot 'data/diameter_pelampung_mm.csv' using 1:5 with linespoints ls 1

# --- Grafik 5: volume tersimpan terhadap panjang lengan pelampung ----------
set output 'grafik/volume_lengan.png'
set xlabel 'Panjang lengan pelampung (mm)'
set ylabel 'Volume tersimpan (L)'
set xrange [140:260]
set yrange [634:650]
set xtics (150,200,250)
set ytics 4
plot 'data/lengan_pelampung_mm.csv' using 1:5 with linespoints ls 1

unset output
