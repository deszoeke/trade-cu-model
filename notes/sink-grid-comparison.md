# Sink-rate grid: 600-category log grid vs. cloud tops every 2 m

**Old:** git tag `ref-600cat`. 600 sink rates, log-spaced; full height grid to 31 km. Table: [sink-grid-ref-600cat.txt](sink-grid-ref-600cat.txt)

**New:** the commit that adds this note. 1123 sink rates chosen so the control's cloud tops are 2 m apart, 922–3166 m (`sink_for_tops`); height grid cut at 5.1 km. Table: [sink-grid-working.txt](sink-grid-working.txt)

**Regenerate** (from `src/julia`; the script refuses to overwrite an existing table, so delete it first):
```
julia --project=. sink_grid_table.jl ref-600cat
julia --project=. sink_grid_table.jl working
```

## Results

| expt | P_cb old | P_cb new | cloud frac old | cloud frac new | tops lost (old / new) |
|---|---|---|---|---|---|
| control | 22.528 | 22.719 | 0.0569 | 0.0571 | — |
| subsidence-5% | 21.401 | 21.583 | 0.0540 | 0.0542 | — |
| q&qs+7% | 22.383 | 22.573 | 0.0525 | 0.0527 | — |
| x=0.64 | 23.255 | 23.386 | 0.0532 | 0.0533 | 6 / 93 |
| 1.01·x | 22.890 | 23.088 | 0.0531 | 0.0533 | 4 / 66 |

P_cb is cloud-base precipitation (W m⁻²). Tops lost are counted relative to q&qs+7%.

- **Control:** precipitation +0.8% (22.53 → 22.72 W m⁻²) and cloud fraction +0.4%. It is still at the ~22 W m⁻² tuning target. The highest cloud top rises 35 m (3131 → 3166 m), because the fine grid resolves tops right up to the cap.
- **Experiments relative to the control:** the precipitation change is unchanged to 0.1%. Subsidence-5% is −5.0% on both grids; q&qs+7% is −0.64% old and −0.64% new.
- **x linearity, precipitation change from q&qs+7%:**
  - old grid: x=0.64 +0.872, 1.01·x +0.507, ratio **0.58**;
  - new grid: +0.813 and +0.515, ratio **0.63**, which is the expected 0.0063/0.01.
- **Tops lost at the cap:** 93 and 66 two-metre categories (ratio 0.71), where the old grid lost 6 and 4 lumps of 20–37 m. Their flux is now shed in small steps.
- **Cloud fraction:** printed to only 4 decimals, so the x response (~+0.0006) can't be checked for linearity from these tables. It needs more digits.
