# Çalışma notları

## Araç sürümleri ve donanım
- Ansys: 2025 R2, öğrenci sürümü değil (düğüm/hücre sınırı yok)
- OpenFOAM: 14 (openfoam.org), Ubuntu (WSL), /opt/openfoam14; çözücüler foamRun modülü olarak (simpleFoam = sarmalayıcı betik)
- NX: 2606; model NXOpen Python journal ile yazılacak
- Python: VS Code, Windows'ta proje içi `.venv`  (varsayım)
- Donanım: 24 GB RAM; 8 çekirdek (OpenFOAM paralel: 8 alt bölge)
  - Ağ bütçesi (varsayım): OpenFOAM'da ~6–8 milyon hücreye kadar rahat; ince ağ seviyesi bunu aşmayacak.

## 1. hafta kontrol listesi
- [x] rpv-pts repo iskeleti
- [x] Ansys sürümü ve lisansı (2025 R2, tam)
- [x] OpenFOAM sürüm numarası ve çekirdek sayısı yazıldı
- [ ] IAEA ROCOM benchmark yayını indirildi, deney durumu seçildi
- [x] 1D iletim kodu + yarı sonsuz cisim testi
- [x] Isıl gerilme profili + net kuvvet = 0 testi

## 3. hafta
- [x] NX script (cad/build_geometry.py) → cad/pwr/fluid.stp, wall.stp
- [x] İlk OpenFOAM ağı (cases/pwr_mixing, bash Allmesh): 932 667 hücre, Mesh OK, max non-ortho 41,3, max skewness 2,43, hacim 19,975 m³ (geometri ~20,0 m³)
- [x] HZDR'ye e-posta gönderildi (21.12.2026, kontakt@hzdr.de) — cevap bekleniyor
- [ ] ROCOM geometrisi (HZDR verisi gelince)
- [x] OpenFOAM 14 karışım kurulumu (fluid modülü, sıvı H2O, k-ω SST, p_rgh): 5 s deneme koşusu kararlı bitti (22.12.2026)
  - 1. deneme t ≈ 0,64 s'de patladı: çıkış/göbek kovanı köşesinde geri akış + köşe hücreleri. Düzeltme: çıkışta U inletOutlet, kenar yakalama (surfaceFeatures), nOuterCorrectors 2, limitedLinear, ECC debisi 1 s rampa.
  - Ağ 968 348 hücre, max non-ortho 48,9, max skewness 2,82. Δt ≈ 1,8 ms (Co 1), 2771 adım, 6,6 saat (8 çekirdek, ~8,6 s/adım).
  - Hacim ortalaması T: 563,15 → 561,02 K (enerji dengesi kaba elle hesapla ~2,5 K, tutarlı). Kap iç yüzeyi ortalaması t ≈ 3,5 s'de düşmeye başladı, 5 s'de 562,70 K.
- [x] Basınç varsayımı 7 → 7,5 MPa (23.12.2026): 7 MPa'da Tsat = 285,8 °C, 290 °C su buhar olurdu; p_sat(290 °C) = 7,44 MPa. CFD su özellikleri zaten doymuş sıvı eğrisinden.
- [x] Tablo su modeli hazır (tools/make_water_properties.py, IAPWS doymuş sıvı); hız denemesi gece koşusundan sonra
- [x] %1 debi (45 kg/s) şerit koşusu: duvara yakın en düşük su 155 °C (ΔT 135 K), q_max 1057 kW/m², şeritte h ~9300 W/m²K, karışım oranı θ ≈ 0,56. Kritik senaryo bu. (%10 debide en düşük 253 °C.)
- [x] Hız testi (bench.sh): 8 çekirdek 5,19 s/it; 4 çekirdek 4,42; nNonOrth 0 → 3,37; --bind-to core → 3,99. Darboğaz bellek bant genişliği. Seçim: nNonOrth 0 + bind-to core (beklenen ~2,6 s/it).
- [x] Ağ bağımsızlığı (5. hafta, 27.12.2026): kaba/orta/ince 0,56/0,97/1,83 M hücre. Toplam ısı Q 1,246/1,289/1,305 MW, GCI %0,6 → bütünsel değerler ağdan bağımsız. İnce ağda şerit 0,7 m yana kaymış (LTS + bistabil şerit); yerel h ve T_min %10–20 değişiyor. Tutucu zarf: h = 9300 W/m²K, θ = 0,56. Ayrıntı: docs/mesh_study.md

## 7. hafta (kod tarafı)
- [x] src/rpv_pts/pts1d.py: Scenario + assess; WPS (dKI/dt ≤ 0'da ilerleme yok), kaplama akma sınırı, CFD şerit sıcaklığı (θ), h seçeneği. 24 test.
- [x] Duyarlılık (cases/1d_fracture/sensitivity.py), en düşük kritik RTNDT: temel 50 °C → h 9300: 43 → +şerit: 43 → +WPS: 68 → +kaplama 250 MPa: 94 °C (a = 17 mm). Tek tek çıkarınca: WPS'siz 49, kaplama sınırı olmadan 68, h 3000 ile 104 °C.
- [x] Yarı eliptik çatlak (Newman–Raju düzeltmesi, 27 test): 2c/a = 6 ile kritik RTNDT 94 → 101 °C (a = 17 mm); 2c/a = 2 → 120 °C, 2c/a = 10 → 98 °C. Beklediğimden az etkili: sığ çatlakta 3D etkisi ~%12 KI.

## 6. hafta (Ansys)
- [x] Duvar geometrisi deliksiz yapıldı (NOZZLE_HOLE = False). Eski STEP'te BASE'te delik yoktu, kaplamada yarım kalmıştı; thin sweep bu yüzden çalışmıyordu.
- [x] Ağ: lineer hex, 60 mm; BASE 30, kaplama 3 katman; 692 751 eleman.
- [x] CFD haritası External Data ile içe aktarıldı (16 zaman, Distance Based Average).
- [x] Mechanical sonuç çizerken her seferinde çöktü (grafik hatası, Graphics::IScene). Çözücü hep bitti. Sonuçlar DPF ile Python'dan okunuyor (tools/read_thermal_rth.py, tools/thermal_3d_vs_1d.py).
- [x] 1. çözüm: Tabular Loading "Program Controlled" tabloda bir sonraki satıra basamak yapmış; 3D ile 1D en çok 14,6 K farklı. Basamaklı sınır koşuluyla 1D 3D'yi 0,6 K içinde tuttu.
- [x] 2. çözüm (Ramped, 29.12.2026, 71 dk): şerit merkezinde (z = −2,65 m) 3D ile 1D en çok 2,3 K, iç yüzde 0,4 K farklı. 1D termal model doğrulandı.
- [ ] 3D gerilme yapılmadı (README, Limitations).
- [x] Eski Ansys geçici dosyaları silindi (~57 GB). Kalan sonuç: cad/ansys/_ProjectScratch/Scr84F9/file.rth (Ramped).

## 7. hafta (kapanış)
- [x] README v1.0: ana sonuç kritik RTNDT 100,8 °C (a = 17 mm); 132 °C tarama sınırıyla doğrudan karşılaştırılamaz.
- [ ] ROCOM doğrulaması: HZDR cevap vermedi, açık kaldı.
