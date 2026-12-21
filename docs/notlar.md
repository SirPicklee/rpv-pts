# Çalışma notları

## Araç sürümleri ve donanım
- Ansys: 2025 R2, öğrenci sürümü değil (düğüm/hücre sınırı yok)
- OpenFOAM: Ubuntu (WSL) içinde; sürüm numarası: ____  (`foamVersion` veya `echo $WM_PROJECT_VERSION`)
- NX sürümü: ____
- Python: VS Code, Windows'ta proje içi `.venv`  (varsayım)
- Donanım: 24 GB RAM; 8 çekirdek (OpenFOAM paralel: 8 alt bölge)
  - Ağ bütçesi (varsayım): OpenFOAM'da ~6–8 milyon hücreye kadar rahat; ince ağ seviyesi bunu aşmayacak.

## 1. hafta kontrol listesi
- [x] rpv-pts repo iskeleti
- [x] Ansys sürümü ve lisansı (2025 R2, tam)
- [ ] OpenFOAM sürüm numarası ve çekirdek sayısı yazıldı
- [ ] IAEA ROCOM benchmark yayını indirildi, deney durumu seçildi
- [ ] 1D iletim kodu + yarı sonsuz cisim testi
- [ ] Isıl gerilme profili + net kuvvet = 0 testi
