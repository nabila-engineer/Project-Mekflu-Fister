# Project Mekflu Fister — Toren Air dengan Katup Pelampung

Tugas Fisika Terapan (Fister), Teknik Instrumentasi, Fakultas Vokasi ITS.
Materi: **Mekanika Fluida**.

**Judul.** Pengaruh Beda Tekanan Suplai, Diameter Pelampung, dan Panjang Lengan
terhadap Tinggi Penutupan dan Waktu Pengisian Toren Air

**Penyusun.** Gracia Decha Putri (2042261127) dan Nabila Zahira (2042261100)
**Dosen pengampu.** Ahmad Radhy, S.Si., M.Si.

---

## Ringkasan

Simulasi pengisian toren air yang dikendalikan katup pelampung. Model
menyambungkan tiga hukum:

1. **Archimedes** — gaya apung pada pelampung, `F_A = rho g A_f s`
2. **Kesetimbangan torsi** — pada lengan tuas, `tau_A = F_A L_f`
3. **Bernoulli** — debit lewat dudukan katup, `Q = C_d u A_v sqrt(2 dP / rho)`

Gabungannya memberi satu persamaan diferensial tinggi air yang diselesaikan
dengan Runge-Kutta orde empat, sekaligus memiliki penyelesaian tertutup sebagai
pembanding.

---

## Kebutuhan perangkat lunak

| Perangkat | Versi | Keterangan |
|---|---|---|
| Python | 3.8 atau lebih baru | **tanpa pustaka tambahan**, hanya `csv`, `math`, `pathlib` |
| Gnuplot | 5.2 atau lebih baru | memerlukan terminal `pngcairo` |
| LaTeX | TeX Live 2021 atau lebih baru | `pdflatex`, kelas `IEEEtran`, paket `mathptmx`, `tikz`, `booktabs`, `tabularx`, `listings` |

---

## Cara menjalankan

Jalankan ketiganya berurutan dari folder proyek.

```bash
# 1. Simulasi: mencetak seluruh angka verifikasi dan menulis CSV ke data/
python simulasi.py

# 2. Grafik: membaca CSV dan menulis lima PNG ke grafik/
gnuplot grafik.gp

# 3. Naskah: jalankan dua kali agar rujukan silang dan nomor halaman rapi
pdflatex paper.tex
pdflatex paper.tex
```

Berkas PNG sudah disertakan, sehingga `paper.tex` dapat langsung dikompilasi
tanpa menjalankan langkah 1 dan 2 terlebih dahulu.

---

## Struktur berkas

```
Project-Mekflu-Fister/
├── README.md
├── simulasi.py                      program utama, memuat model dan uji
├── grafik.gp                        skrip visualisasi Gnuplot
├── paper.tex                        naskah LaTeX, kelas IEEEtran satu kolom
├── paper.pdf                        naskah hasil kompilasi, kelas IEEEtran (11 halaman)
├── data/
│   ├── tekanan_kPa.csv              skenario 1
│   ├── diameter_pelampung_mm.csv    skenario 2
│   ├── lengan_pelampung_mm.csv      skenario 3
│   ├── kurva_pengisian.csv          h(t) untuk tiga beda tekanan
│   └── bukaan_katup.csv             fraksi bukaan katup terhadap tinggi air
└── grafik/
    ├── bukaan_katup.png             Gambar 2
    ├── pengisian_waktu.png          Gambar 3
    ├── tekanan_waktu_volume.png     Gambar 4
    ├── volume_diameter.png          Gambar 5 kiri
    └── volume_lengan.png            Gambar 5 kanan
```

---

## Mengubah parameter

Seluruh parameter ada sebagai konstanta di bagian atas `simulasi.py`, bukan
tertanam di dalam fungsi. Contoh yang paling sering diubah:

```python
DIAMETER_TOREN_M = 1.00        # diameter dalam toren, m
TINGGI_SENTUH_M = 0.80         # tinggi air saat pelampung mulai tercelup, m
DIAMETER_PELAMPUNG_MM = 120.0
LENGAN_PELAMPUNG_MM = 200.0
DIAMETER_DUDUKAN_MM = 8.0
TEKANAN_KPA = 150.0
KOEFISIEN_DEBIT = 0.62
PEMAKAIAN_LPM = 0.0            # pemakaian air selama pengisian
```

Tingkat tiap skenario diatur pada tupel `SKENARIO` di bagian bawah berkas.

Setelah parameter diubah, uji nomor 1 pada `verifikasi()` akan gagal karena
nilai acuan 32,4196 L/menit tidak lagi berlaku. Itu memang disengaja: angka
acuan dikunci agar perubahan yang tidak disadari langsung ketahuan. Sesuaikan
nilai acuan pada `assert` tersebut bila parameter memang sengaja diubah.

---

## Keluaran yang diharapkan

`python simulasi.py` pada parameter bawaan mencetak:

```
Verifikasi lulus.
  Debit katup terbuka penuh : 32.4196 L/menit
  Pita penutupan            : 17.2313 mm
  Tinggi penutupan          : 0.817231 m
  Volume tersimpan          : 641.852 L
  Tetapan waktu penutupan   : 25.0467 s
  Waktu 99 persen           : 1278.19 s (21.3032 menit)
  Galat maksimum RK4        : 3.134e-08 m
  Tinggi tunak Q pakai 50%  : 0.808616 m
```

Bila angka-angka itu tidak muncul sama persis, berarti ada parameter yang
berubah atau ada kekeliruan penyuntingan.

---

## Uji konsistensi yang dijalankan program

Kelima uji berikut berjalan otomatis setiap kali `simulasi.py` dieksekusi, dan
program berhenti dengan `AssertionError` bila salah satu gagal.

1. **Debit acuan** terhadap hitung manual, 32,4196 L/menit.
2. **Skala akar tekanan** — empat kali beda tekanan memberi dua kali debit.
3. **Skala geometri** — pita penutupan berbanding terbalik dengan kuadrat
   diameter pelampung dan dengan panjang lengan.
4. **Runge-Kutta terhadap penyelesaian tertutup** — galat maksimum di bawah
   `1e-6` m; nilai sesungguhnya sekitar `3,1e-8` m.
5. **Keadaan tunak** — bila air dipakai dengan laju setengah debit maksimum,
   tinggi setimbang harus jatuh tepat di tengah pita penutupan. Uji ini tidak
   memakai rumus penutupan sama sekali, sehingga memeriksa model bukaan katup
   dan persamaan diferensialnya secara bebas.

Program juga mencetak anggaran ketidakpastian volume tersimpan menurut kaidah
GUM, yang angkanya dipakai pada Tabel 5 naskah.

---

## Catatan batas model

- Koefisien debit `C_d` dianggap tetap; pada bukaan katup yang sangat kecil
  aliran menjadi dominan kental dan `C_d` sesungguhnya turun.
- Hubungan torsi dan bukaan katup dianggap linear.
- Inersia pelampung diabaikan, sehingga gejala denyut katup tidak termodelkan.
- Bila pita penutupan melebihi tinggi pelampung, gaya apung tidak pernah cukup
  untuk menutup katup. Program membatasi nilainya pada tinggi pelampung sebagai
  penanda keadaan tersebut.
