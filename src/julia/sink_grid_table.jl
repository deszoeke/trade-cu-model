# sink_grid_table.jl -- tabulate control and x experiments for one version of the model code.
#
# Usage, from src/julia (relative data paths resolve from there):
#   julia --project=. sink_grid_table.jl ref-600cat   # model code at git tag ref-600cat (600-category log grid)
#   julia --project=. sink_grid_table.jl working      # model code in the working tree
# Writes ../../notes/sink-grid-<label>.txt and refuses to overwrite an existing file
# (delete it first to regenerate). The comparison of the tables is notes/sink-grid-comparison.md.

ENV["MPLBACKEND"] = "Agg"
using Printf, Statistics

label = ARGS[1]
out = normpath(joinpath(@__DIR__, "..", "..", "notes", "sink-grid-$(label).txt"))
isfile(out) && error("$out exists; delete it to regenerate")

# copy the two model files from the tag or the working tree into a temp dir; plain include, no Revise
src = mktempdir()
for f in ("TradeCuModel.jl", "TradeCuExperiments.jl")
    code = label == "working" ? read(joinpath(@__DIR__, f), String) :
                                read(`git -C $(@__DIR__) show $(label):src/julia/$(f)`, String)
    write(joinpath(src, f), replace(code, "includet(\"TradeCuModel.jl\")" => "include(\"TradeCuModel.jl\")"))
end
include(joinpath(src, "TradeCuExperiments.jl"))
using .TradeCuExperiments

good(x) = !ismissing(x) && isfinite(x)
f0(x) = good(x) ? x : 0.0
totcld(e) = sum(filter(isfinite, skipmissing(e.output.acld)))

ctx, ExpDict, _, _, _ = test_control_sink()
DIM = ExpDict["q&qs+7%"]
for (key, name, x) in (("meso", "DIM, x=0.64", 0.64), ("x+1%", "DIM, x+1%", 1.01*DIM.input.x))
    e = define_experiment(DIM; name=name, x=x)
    integrate_experiment!(e; ctx=ctx)
    ExpDict[key] = e
end

icb = findfirst(ctx.z .>= ctx.zcb); Lv = 2.5e6
commit = readchomp(`git -C $(@__DIR__) rev-parse --short HEAD`)
open(out, "w") do io
    println(io, "model code: $(label)", label == "working" ? " (working tree on $(commit))" : "",
        "; nz = $(length(ctx.z)), z top = $(ctx.z[end]) m; x_control = $(ExpDict["control"].input.x)")
    println(io, "P_cb = -Lv*rho*sum_i G_pcp[icb,i], Lv=2.5e6, rho=$(round(ctx.rho, digits=4)), icb at z=$(ctx.z[icb]) m; cloud frac = sum_i acld")
    println(io, @sprintf("%-14s %5s %6s %9s %12s %10s", "expt", "ncat", "ntops", "max ztop", "P_cb (W/m2)", "cloud frac"))
    for n in ["control", "subsidence-5%", "q&qs+7%", "meso", "x+1%"]
        e = ExpDict[n]
        h = filter(good, e.output.ztop)
        Pcb = -Lv * ctx.rho * sum(f0, e.output.G_pcp[icb,:])
        println(io, @sprintf("%-14s %5d %6d %9.1f %12.3f %10.4f",
            n, length(e.input.tot_sink), length(h), maximum(h), Pcb, totcld(e)))
    end
end
print(read(out, String))
