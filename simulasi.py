"""Simulasi pengisian toren air dengan katup pelampung.

Jalankan dengan Python 3 dari folder proyek atau di sel Google Colab.
Program menghitung tinggi air terhadap waktu, tinggi penutupan katup, volume
tersimpan, dan waktu pengisian. Keluaran ditulis sebagai CSV ke folder data/.
Tidak memerlukan pustaka tambahan di luar pustaka baku Python.
"""

import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()

# ---------------------------------------------------------------------------
# Tetapan dan kondisi acuan (lihat Tabel 1 pada naskah)
# ---------------------------------------------------------------------------
G = 9.81                 # m/s^2   percepatan gravitasi
RHO = 998.0              # kg/m^3  massa jenis air pada 20 C

DIAMETER_TOREN_M = 1.00  # m       diameter dalam toren silinder
TINGGI_SENTUH_M = 0.80   # m       tinggi air saat dasar pelampung menyentuh air
DIAMETER_PELAMPUNG_MM = 120.0
TINGGI_PELAMPUNG_MM = 100.0
LENGAN_PELAMPUNG_MM = 200.0
LENGAN_KATUP_MM = 40.0
DIAMETER_DUDUKAN_MM = 8.0
KOEFISIEN_DEBIT = 0.62
GAYA_PEGAS_N = 2.0
TEKANAN_KPA = 150.0
PEMAKAIAN_LPM = 0.0      # L/menit pemakaian air selama pengisian

LN100 = math.log(100.0)  # faktor waktu untuk mencapai 99 persen pita penutupan


# ---------------------------------------------------------------------------
# Model fisika
# ---------------------------------------------------------------------------
def luas(diameter_m):
    """Luas lingkaran dari diameter dalam meter."""
    return math.pi * diameter_m ** 2 / 4.0


def debit_maksimum(tekanan_kpa, diameter_dudukan_mm=DIAMETER_DUDUKAN_MM,
                   koefisien_debit=KOEFISIEN_DEBIT):
    """Debit masuk saat katup terbuka penuh, dalam m^3/s. Persamaan (5)."""
    luas_dudukan = luas(diameter_dudukan_mm / 1000.0)
    kecepatan_ideal = math.sqrt(2.0 * tekanan_kpa * 1000.0 / RHO)
    return koefisien_debit * luas_dudukan * kecepatan_ideal


def torsi_penutupan(tekanan_kpa, diameter_dudukan_mm=DIAMETER_DUDUKAN_MM,
                    lengan_katup_mm=LENGAN_KATUP_MM, gaya_pegas_n=GAYA_PEGAS_N):
    """Torsi yang harus dilawan pelampung agar katup tertutup. Persamaan (6)."""
    gaya_dudukan = tekanan_kpa * 1000.0 * luas(diameter_dudukan_mm / 1000.0)
    return (gaya_dudukan + gaya_pegas_n) * (lengan_katup_mm / 1000.0)


def pita_penutupan(tekanan_kpa=TEKANAN_KPA,
                   diameter_pelampung_mm=DIAMETER_PELAMPUNG_MM,
                   lengan_pelampung_mm=LENGAN_PELAMPUNG_MM,
                   tinggi_pelampung_mm=TINGGI_PELAMPUNG_MM):
    """Kedalaman tercelup pelampung saat katup tepat tertutup, dalam meter.

    Diperoleh dari kesetimbangan torsi pada Persamaan (7). Hasil dibatasi oleh
    tinggi pelampung: bila melebihi tinggi itu, katup tidak pernah menutup.
    """
    luas_pelampung = luas(diameter_pelampung_mm / 1000.0)
    lengan_m = lengan_pelampung_mm / 1000.0
    kepekaan_torsi = RHO * G * luas_pelampung * lengan_m   # N m per meter celup
    pita = torsi_penutupan(tekanan_kpa) / kepekaan_torsi
    return min(pita, tinggi_pelampung_mm / 1000.0)


def bukaan_katup(tinggi_m, pita_m, tinggi_sentuh_m=TINGGI_SENTUH_M):
    """Fraksi bukaan katup u(h), bernilai 1 saat terbuka penuh. Persamaan (8)."""
    if pita_m <= 0.0:
        return 0.0
    celup = tinggi_m - tinggi_sentuh_m
    if celup <= 0.0:
        return 1.0
    if celup >= pita_m:
        return 0.0
    return 1.0 - celup / pita_m


def laju_tinggi(tinggi_m, q_maks, pita_m, luas_toren, pemakaian_m3s=0.0):
    """Ruas kanan persamaan diferensial dh/dt. Persamaan (9)."""
    q_masuk = q_maks * bukaan_katup(tinggi_m, pita_m)
    return (q_masuk - pemakaian_m3s) / luas_toren


# ---------------------------------------------------------------------------
# Penyelesaian analitik dan numerik
# ---------------------------------------------------------------------------
def waktu_fase_satu(q_maks, luas_toren, tinggi_sentuh_m=TINGGI_SENTUH_M):
    """Lama pengisian sebelum pelampung menyentuh air, dalam detik."""
    return luas_toren * tinggi_sentuh_m / q_maks


def tetapan_waktu(q_maks, pita_m, luas_toren):
    """Tetapan waktu eksponensial pada pita penutupan, dalam detik."""
    return luas_toren * pita_m / q_maks


def tinggi_analitik(waktu_s, q_maks, pita_m, luas_toren,
                    tinggi_sentuh_m=TINGGI_SENTUH_M):
    """Penyelesaian tertutup h(t) tanpa pemakaian air. Persamaan (11)."""
    t_satu = waktu_fase_satu(q_maks, luas_toren, tinggi_sentuh_m)
    if waktu_s <= t_satu:
        return q_maks * waktu_s / luas_toren
    tau = tetapan_waktu(q_maks, pita_m, luas_toren)
    return tinggi_sentuh_m + pita_m * (1.0 - math.exp(-(waktu_s - t_satu) / tau))


def integrasi_rk4(q_maks, pita_m, luas_toren, t_akhir, dt,
                  pemakaian_m3s=0.0, tinggi_awal=0.0):
    """Integrasi dh/dt dengan Runge-Kutta orde empat.

    Mengembalikan daftar pasangan (waktu, tinggi).
    """
    langkah = int(round(t_akhir / dt))
    tinggi = tinggi_awal
    hasil = [(0.0, tinggi)]
    for i in range(langkah):
        k1 = laju_tinggi(tinggi, q_maks, pita_m, luas_toren, pemakaian_m3s)
        k2 = laju_tinggi(tinggi + 0.5 * dt * k1, q_maks, pita_m, luas_toren, pemakaian_m3s)
        k3 = laju_tinggi(tinggi + 0.5 * dt * k2, q_maks, pita_m, luas_toren, pemakaian_m3s)
        k4 = laju_tinggi(tinggi + dt * k3, q_maks, pita_m, luas_toren, pemakaian_m3s)
        tinggi += dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        hasil.append(((i + 1) * dt, tinggi))
    return hasil


def ringkasan(tekanan_kpa=TEKANAN_KPA,
              diameter_pelampung_mm=DIAMETER_PELAMPUNG_MM,
              lengan_pelampung_mm=LENGAN_PELAMPUNG_MM):
    """Besaran turunan utama untuk satu kombinasi parameter."""
    luas_toren = luas(DIAMETER_TOREN_M)
    q_maks = debit_maksimum(tekanan_kpa)
    pita = pita_penutupan(tekanan_kpa, diameter_pelampung_mm, lengan_pelampung_mm)
    t_satu = waktu_fase_satu(q_maks, luas_toren)
    tau = tetapan_waktu(q_maks, pita, luas_toren)
    tinggi_tutup = TINGGI_SENTUH_M + pita
    return {
        "q_maks_m3s": q_maks,
        "q_maks_lpm": q_maks * 60000.0,
        "pita_mm": pita * 1000.0,
        "tinggi_tutup_m": tinggi_tutup,
        "volume_tutup_L": luas_toren * tinggi_tutup * 1000.0,
        "tetapan_waktu_s": tau,
        "t99_s": t_satu + LN100 * tau,
        "t99_menit": (t_satu + LN100 * tau) / 60.0,
    }


# ---------------------------------------------------------------------------
# Uji konsistensi internal
# ---------------------------------------------------------------------------
def verifikasi():
    """Lima pemeriksaan mandiri. Nilai acuan ada pada Tabel 2 naskah."""
    luas_toren = luas(DIAMETER_TOREN_M)
    acuan = ringkasan()

    # (1) Debit acuan terhadap hitung manual.
    assert math.isclose(acuan["q_maks_lpm"], 32.4196, abs_tol=1e-3), acuan["q_maks_lpm"]

    # (2) Debit sebanding dengan akar beda tekanan: empat kali tekanan, dua kali debit.
    assert math.isclose(debit_maksimum(4 * TEKANAN_KPA), 2 * debit_maksimum(TEKANAN_KPA))

    # (3) Pita penutupan berbanding terbalik dengan kuadrat diameter pelampung
    #     dan dengan panjang lengan.
    assert math.isclose(pita_penutupan(diameter_pelampung_mm=240.0),
                        pita_penutupan(diameter_pelampung_mm=120.0) / 4.0)
    assert math.isclose(pita_penutupan(lengan_pelampung_mm=400.0),
                        pita_penutupan(lengan_pelampung_mm=200.0) / 2.0)

    # (4) Runge-Kutta terhadap penyelesaian tertutup pada kondisi acuan.
    q_maks = debit_maksimum(TEKANAN_KPA)
    pita = pita_penutupan()
    jejak = integrasi_rk4(q_maks, pita, luas_toren, t_akhir=1600.0, dt=0.5)
    galat = max(abs(h - tinggi_analitik(t, q_maks, pita, luas_toren)) for t, h in jejak)
    assert galat < 1e-6, galat

    # (5) Keadaan tunak saat air dipakai separuh debit maksimum: katup menyisakan
    #     bukaan 0,5 sehingga tinggi setimbang berada di tengah pita penutupan.
    pakai = 0.5 * q_maks
    jejak_pakai = integrasi_rk4(q_maks, pita, luas_toren, t_akhir=6000.0, dt=0.5,
                                pemakaian_m3s=pakai)
    tinggi_akhir = jejak_pakai[-1][1]
    assert math.isclose(tinggi_akhir, TINGGI_SENTUH_M + 0.5 * pita, abs_tol=1e-6), tinggi_akhir

    return galat, tinggi_akhir


# ---------------------------------------------------------------------------
# Anggaran ketidakpastian
# ---------------------------------------------------------------------------
def anggaran_ketidakpastian():
    """Anggaran ketidakpastian volume tersimpan menurut kaidah GUM.

    Mengembalikan daftar baris (besaran, pangkat, u relatif masukan,
    u relatif tersalur, sumbangan varians) dan ringkasan hasil akhir.
    """
    luas_toren = luas(DIAMETER_TOREN_M)
    luas_pelampung = luas(DIAMETER_PELAMPUNG_MM / 1000.0)
    luas_dudukan = luas(DIAMETER_DUDUKAN_MM / 1000.0)

    # Ketidakpastian relatif masukan yang diasumsikan terukur di laboratorium.
    u_rel = {
        "tekanan": 0.020,        # manometer kelas sederhana
        "diameter_dudukan": 0.015,
        "lengan_katup": 0.010,
        "diameter_pelampung": 0.005,
        "lengan_pelampung": 0.005,
        "diameter_toren": 0.002,
    }
    u_gaya_pegas = 0.10 * GAYA_PEGAS_N   # neraca pegas kasar

    # Gaya penahan katup W = dP*A_dudukan + F_pegas, ditangani terpisah karena
    # kedua sukunya dijumlahkan, bukan dikalikan.
    gaya_tekanan = TEKANAN_KPA * 1000.0 * luas_dudukan
    gaya_total = gaya_tekanan + GAYA_PEGAS_N
    var_gaya = ((gaya_tekanan * u_rel["tekanan"]) ** 2
                + (gaya_tekanan * 2.0 * u_rel["diameter_dudukan"]) ** 2
                + u_gaya_pegas ** 2)
    u_gaya_rel = math.sqrt(var_gaya) / gaya_total

    # Pita penutupan s_c.
    sumbangan_pita = (
        ("gaya penahan katup", 1.0, u_gaya_rel),
        ("lengan katup", 1.0, u_rel["lengan_katup"]),
        ("diameter pelampung", 2.0, u_rel["diameter_pelampung"]),
        ("lengan pelampung", 1.0, u_rel["lengan_pelampung"]),
    )
    u_pita_rel = math.sqrt(sum((p * u) ** 2 for _, p, u in sumbangan_pita))
    pita = pita_penutupan()
    u_pita = u_pita_rel * pita

    # Tinggi penutupan: pita ditambah tinggi pemasangan pelampung.
    u_tinggi_pasang = 0.002                        # 2 mm, posisi lengan pada tangki
    tinggi_tutup = TINGGI_SENTUH_M + pita
    u_tinggi = math.sqrt(u_tinggi_pasang ** 2 + u_pita ** 2)

    # Volume tersimpan V = (pi/4) D^2 h.
    baris = (
        ("diameter toren", 2.0, u_rel["diameter_toren"]),
        ("tinggi penutupan", 1.0, u_tinggi / tinggi_tutup),
    )
    varians = [(nama, p, u, p * u, (p * u) ** 2) for nama, p, u in baris]
    total = sum(v[-1] for v in varians)
    u_volume_rel = math.sqrt(total)
    volume = luas_toren * tinggi_tutup * 1000.0
    return {
        "u_gaya_rel": u_gaya_rel,
        "u_pita_rel": u_pita_rel,
        "u_pita_mm": u_pita * 1000.0,
        "u_tinggi_mm": u_tinggi * 1000.0,
        "baris": [(nama, p, u, tersalur, bagian / total)
                  for nama, p, u, tersalur, bagian in varians],
        "u_volume_rel": u_volume_rel,
        "volume_L": volume,
        "u_volume_L": u_volume_rel * volume,
    }


def ketidakpastian_debit_ukur(volume_L=5.0, waktu_s=9.254,
                              resolusi_volume_L=0.05, resolusi_waktu_s=0.1):
    """Ketidakpastian debit hasil penampungan, u(Q)/Q menurut Persamaan (16)."""
    u_volume = resolusi_volume_L / math.sqrt(12.0)
    u_waktu = resolusi_waktu_s / math.sqrt(12.0)
    relatif = math.sqrt((u_volume / volume_L) ** 2 + (u_waktu / waktu_s) ** 2)
    debit = 60.0 * volume_L / waktu_s
    return debit, relatif, relatif * debit


# ---------------------------------------------------------------------------
# Ekspor data
# ---------------------------------------------------------------------------
SKENARIO = (
    ("tekanan_kPa", (100.0, 150.0, 250.0),
     lambda x: ringkasan(tekanan_kpa=x)),
    ("diameter_pelampung_mm", (100.0, 120.0, 150.0),
     lambda x: ringkasan(diameter_pelampung_mm=x)),
    ("lengan_pelampung_mm", (150.0, 200.0, 250.0),
     lambda x: ringkasan(lengan_pelampung_mm=x)),
)


def ekspor():
    data = ROOT / "data"
    data.mkdir(exist_ok=True)
    luas_toren = luas(DIAMETER_TOREN_M)

    # Ringkasan tiap skenario.
    for nama, nilai, hitung in SKENARIO:
        with (data / f"{nama}.csv").open("w", newline="") as berkas:
            tulis = csv.writer(berkas)
            tulis.writerow((nama, "Q_maks_L_per_menit", "pita_mm",
                            "tinggi_tutup_m", "volume_tutup_L", "t99_menit"))
            for x in nilai:
                r = hitung(x)
                tulis.writerow((x,
                                round(r["q_maks_lpm"], 4),
                                round(r["pita_mm"], 4),
                                round(r["tinggi_tutup_m"], 6),
                                round(r["volume_tutup_L"], 3),
                                round(r["t99_menit"], 4)))

    # Kurva tinggi air terhadap waktu untuk tiga beda tekanan.
    with (data / "kurva_pengisian.csv").open("w", newline="") as berkas:
        tulis = csv.writer(berkas)
        tulis.writerow(("waktu_menit", "h_100kPa_m", "h_150kPa_m", "h_250kPa_m"))
        jejak = {}
        for p in (100.0, 150.0, 250.0):
            q = debit_maksimum(p)
            pita = pita_penutupan(tekanan_kpa=p)
            jejak[p] = dict(integrasi_rk4(q, pita, luas_toren, t_akhir=1800.0, dt=1.0))
        for detik in range(0, 1801, 5):
            tulis.writerow((round(detik / 60.0, 5),
                            round(jejak[100.0][float(detik)], 6),
                            round(jejak[150.0][float(detik)], 6),
                            round(jejak[250.0][float(detik)], 6)))

    # Kurva bukaan katup terhadap tinggi air pada kondisi acuan.
    pita = pita_penutupan()
    with (data / "bukaan_katup.csv").open("w", newline="") as berkas:
        tulis = csv.writer(berkas)
        tulis.writerow(("tinggi_m", "bukaan_fraksi"))
        for i in range(0, 441):
            h = 0.760 + i * 0.0002
            tulis.writerow((round(h, 5), round(bukaan_katup(h, pita), 6)))


if __name__ == "__main__":
    galat, tinggi_tunak = verifikasi()
    acuan = ringkasan()
    print("Verifikasi lulus.")
    print(f"  Debit katup terbuka penuh : {acuan['q_maks_lpm']:.4f} L/menit")
    print(f"  Pita penutupan            : {acuan['pita_mm']:.4f} mm")
    print(f"  Tinggi penutupan          : {acuan['tinggi_tutup_m']:.6f} m")
    print(f"  Volume tersimpan          : {acuan['volume_tutup_L']:.3f} L")
    print(f"  Tetapan waktu penutupan   : {acuan['tetapan_waktu_s']:.4f} s")
    print(f"  Waktu 99 persen           : {acuan['t99_s']:.2f} s "
          f"({acuan['t99_menit']:.4f} menit)")
    print(f"  Galat maksimum RK4        : {galat:.3e} m")
    print(f"  Tinggi tunak Q pakai 50%  : {tinggi_tunak:.6f} m")
    for nama, nilai, hitung in SKENARIO:
        print(f"\n  Skenario {nama}")
        for x in nilai:
            r = hitung(x)
            print(f"    {x:>8.1f} -> Q {r['q_maks_lpm']:7.4f} L/menit | "
                  f"pita {r['pita_mm']:7.4f} mm | h {r['tinggi_tutup_m']:.6f} m | "
                  f"V {r['volume_tutup_L']:8.3f} L | t99 {r['t99_menit']:7.4f} menit")
    print("\n  Anggaran ketidakpastian volume tersimpan")
    ang = anggaran_ketidakpastian()
    print(f"    u relatif gaya penahan katup : {100 * ang['u_gaya_rel']:.3f} %")
    print(f"    u relatif pita penutupan     : {100 * ang['u_pita_rel']:.3f} % "
          f"({ang['u_pita_mm']:.4f} mm)")
    print(f"    u tinggi penutupan           : {ang['u_tinggi_mm']:.4f} mm")
    for nama, pangkat, u_masuk, tersalur, bagian in ang["baris"]:
        print(f"    {nama:<20} pangkat {pangkat:.0f} | u {100 * u_masuk:.4f} % | "
              f"tersalur {100 * tersalur:.4f} % | varians {100 * bagian:.1f} %")
    print(f"    Volume tersimpan             : {ang['volume_L']:.3f} +/- "
          f"{ang['u_volume_L']:.3f} L ({100 * ang['u_volume_rel']:.3f} %)")
    debit, rel, abs_u = ketidakpastian_debit_ukur()
    print(f"    Debit ukur ember 5 L         : {debit:.4f} +/- {abs_u:.4f} L/menit "
          f"({100 * rel:.3f} %)")
    ekspor()
    print(f"\nEnam berkas CSV ditulis ke folder: {ROOT / 'data'}")
