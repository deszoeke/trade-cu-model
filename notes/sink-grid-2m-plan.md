# Plan: sink-rate grid with cloud tops evenly spaced every 2 m

## Why
- The categories are 600 sink rates spaced evenly in log(sink) ([TradeCuExperiments.jl:89](../src/julia/TradeCuExperiments.jl#L89)).
- Cloud-top height rises faster and faster as the sink rate falls toward the inversion cap (~3.13 km). So the control's tops are ~4 m apart lower down but 20–37 m apart above ~2.9 km.
- Each category's flux G_i is the drying between neighbouring tops, so each tall category carries a large slice of the flux and area. When x moves tops by 100+ m, or removes 4–6 categories at the cap, the flux shifts in big lumps. Panels c–e above ~2.4 km and ΔC/C are then non-monotonic in x.
- Fix: keep the sink rate as each category's identity (experiments still reuse the control's `tot_sink`), but choose the sink rates so the control's tops are evenly spaced every dh = 2 m, from the lowest top up to the cap.

## 1. New function `sink_for_tops` (TradeCuExperiments.jl, beside `setup_experiments`)
```julia
sink_for_tops(; ctx, x, qm, qs, zcb, qcb, dh=2.0, smin=7e-4, smax=5.3e-3, ndense=20_000)
```
1. **Dense trial grid:** `s = reverse(smin * exp.(range(0, log(smax/smin), length=ndense)))`. Spacing Δs/s ≈ 1e-4 gives ~1 m between tops even at the cap, compared with 3.4e-3 now.
2. **Cloud model only:** run `cloud_qt(s; x, z, dz, qm, qs, icb, qcb)` ([TradeCuModel.jl:805](../src/julia/TradeCuModel.jl#L805)), then `interp_cloudtop_height(z, qtc .- qs)` ([TradeCuModel.jl:1081](../src/julia/TradeCuModel.jl#L1081)). No fluxes are needed.
3. **Keep valid categories only:** drop sink rates whose top is missing, and those flagged by `deep_cloud`, which get no fluxes. Check that the remaining ztop rises monotonically as s falls (`@assert issorted`).
4. **Target heights:** `hgt = h_lo:dh:h_hi`, where h_lo and h_hi are the lowest and highest valid tops. h_hi is the cap: the highest top reached before clouds go deep or lose their zero crossing.
5. **Invert:** `tot_sink = interpolate_ascending(ztop, s).(hgt)` ([TradeCuModel.jl:677](../src/julia/TradeCuModel.jl#L677)). This is the same inversion `interp_sinkrate` does on the 10 m grid, here at finer spacing. The result decreases with index, as now.
6. Return `tot_sink`, about (3131 − h_lo)/2 ≈ 1200 values.

## 2. Use it in `setup_experiments` ([TradeCuExperiments.jl:73](../src/julia/TradeCuExperiments.jl#L73))
- Add keyword `dh=2.0`. After qm, qs and qcb are computed, set
  `tot_sink = sink_for_tops(; ctx, x, qm, qs, zcb, qcb, dh)`.
  Keep the current 600-point line as a comment, so it is easy to compare.
- Everything downstream already follows `length(tot_sink)`: `allocate_output`, the experiments, `define_pcp_experiments`, and the sink ±% branches, which scale the control's `tot_sink`.
- `interp_a_i` is conservative, so the GOES cloud fraction is assigned correctly at any spacing.

## 3. Hard-coded 600 to fix
- [test_TradeCuExperiments.jl:444](../src/julia/test_TradeCuExperiments.jl#L444): `range(1; stop=600, length=15)` → `stop=length(control.input.tot_sink)`.
- `init_context` builds its own 600-point `tot_sink`/`dsink` ([TradeCuExperiments.jl:42](../src/julia/TradeCuExperiments.jl#L42)). It is marked "do not use", so leave it.
- The control-sink branch in `test_control_sink` (one sink rate per 10 m grid top) does its own inversion. Leave it unchanged.

## Cost
- Each experiment holds 7 matrices of nz × ns: 3100 × ~1200 × 9 B ≈ 230 MB, up from ~120 MB. Across about 24 experiments that is ~5.5 GB instead of ~2.8 GB.
- Run time roughly doubles. If memory is tight, dh = 4 m keeps ~600 categories but spaces them evenly in height, so the tops near the cap are 4 m apart instead of 20–37 m.

## Verification (user runs it in the REPL)
1. **Spacing:** `diff(control.output.ztop)` is ≈ 2 m everywhere, including above 2.9 km, with no gaps or missing tops.
2. **Control unchanged:** compared with the current control, the total cloud fraction, cloud-base precipitation (~22 W m⁻²) and ensemble flux profiles agree to within the old staircase noise. If they don't, the tuning (x, sfc_adv) needs a check.
3. **x experiments, using the diagnostic blocks at [test_TradeCuExperiments.jl:407-441](../src/julia/test_TradeCuExperiments.jl#L407-L441):**
   - lost categories should be only those within a few tens of metres of the cap;
   - the change in top should still be largest near the cap, but spread over many categories;
   - x=0.64 and 1.01·x should now respond the same way above 2.4 km, in about a 0.63 ratio;
   - ΔC/C for 1.01·x should be about 0.63 of x=0.64's.
