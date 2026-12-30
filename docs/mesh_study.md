# Mesh study: 1 % loop-flow plume (cases/pwr_mesh)

Pseudo-steady plume (local time stepping), LOOP = 45 kg/s, ECC 40 kg/s at 50 °C, vessel wall held at 290 °C.
Three meshes differing only in the background cell size; surface refinement levels unchanged; no prism layers.
Wall quantities are averaged over iterations 3000, 3500 and 4000.

| | coarse | medium | fine |
|---|---|---|---|
| Background cell | 133 mm | 100 mm | 75 mm |
| Cells | 563 462 | 968 348 | 1 829 996 |
| Max non-orthogonality / skewness | 47.9° / 3.39 | 48.9° / 2.82 | 54.4° / 3.03 |
| Run time (8 cores) | 2.3 h (5000 it) | 5.2 h (5000 it) | 7.1 h (4000 it) |
| Heat into the fluid from the vessel wall, Q (it. 3000–4000) | 1.246 MW | 1.289 MW | 1.305 MW |
| Volume-mean temperature | 551.99 K | 551.98 K | 553.49 K |
| Min near-wall fluid T (20 mm) | 159.7 °C | 155.5 °C | 172.5 °C |
| Cooled area (ΔT > 5 K) | 7.2 m² | 8.5 m² | 8.8 m² |
| h, median in cooled region | 8246 | 8325 | 7136 W/m²K |
| h, median where ΔT > 20 K | 10 014 | 9515 | 8064 W/m²K |
| Plume heat-flux centroid (arc from cold-leg axis) / spread | −0.04 / 0.46 m | −0.01 / 0.60 m | −0.72 / 0.71 m |

## Findings
- **Global quantities are mesh-independent.** Q converges monotonically; GCI (Celik et al. 2008) on the fine mesh 0.6 %, extrapolated Q = 1.311 MW.
- **The plume position is not.** On the fine mesh the plume sits 0.7 m to one side of the cold-leg axis and is wider. Plumes below a cold-leg nozzle can attach to either side; with local time stepping (not time-accurate) small numerical differences decide where it settles. Fixed-region comparisons are therefore not meaningful.
- **Local plume quantities vary by 10–20 %** (h 7100–10 000 W/m²K, min near-wall T 155–173 °C). This is of the same order as the snapshot-to-snapshot fluctuation and the plume movement.
- **Impact on the structural assessment is small for h:** raising h from 3000 to 9300 W/m²K raised the base-metal hoop stress by only 6 % (wall conduction limits the cooling rate). The near-wall fluid temperature matters more.

## Values adopted (conservative envelope over the three meshes)
- Plume heat transfer coefficient: **h = 9300 W/m²K** (upper part of the range).
- Plume mixing factor at the coldest point: **θ = (290 − T_near)/(290 − 50) = 0.56** (coarsest/medium, coldest of the three).

## Limitations / follow-up
- No prism layers: first-cell height 33 / 25 / 19 mm, high-Re wall functions. A study with a fixed near-wall layer would separate wall treatment from core resolution.
- Local time stepping gives pseudo-steady states; a time-accurate run on the medium mesh with time averaging over the plume period would give proper statistics (cost ~ several nights).
- ROCOM validation (week 4) is still pending the HZDR geometry.
