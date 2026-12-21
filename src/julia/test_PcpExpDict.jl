# test_PcpExpDict.jl -- precipitation efficiency experiments: the x sweep (PcpExpDict,
# x = 0.60:0.005:0.65, branched from control) and x=0.64 branched from q&qs+7% ("meso").
# Requires test_TradeCuExperiments.jl to have been run first (ctx, ExpDict, control, DIM,
# and the TradeCuAnalysis.jl functions, e.g. getxout, dcld_itp_ztop, compare_x_experiments).

PcpExpDict, xx  = define_pcp_experiments( ; ctx=ctx, control=control, xx=0.60:0.005:0.65)
meso = define_experiment(DIM; name="DIM, x=0.64", 
    description="x=0.64, q and qs +7%, subsidence-5%, RH=control",
    x=0.64 )
integrate_experiment!(meso; ctx=ctx)
push!(ExpDict, "meso" => meso)
@assert meso.input.x == 0.64

a_pcpexp = let xx=xx, PcpExpDict=PcpExpDict, control=control
    tot_sink = control.input.tot_sink
    ns = length(tot_sink)
    nx = length(xx)
    # unload cloud fractions to a matrix
    a_pcpexp = fill(NaN, ns, nx)
    for (i,x) in enumerate(xx)
        str = @sprintf("x=%4.2f", x)
        a_pcpexp[:,i] = coalesce.(getxout(:acld,i), NaN)
    end
    a_pcpexp
end
# precipitation dries (like large-scale advection), opposing
# cloud updraft moisture flux, so higher precipitation efficiency
# (more precipitation) requires more clouds to get the same total eddy moisture flux.

icb = searchsortedlast(ctx.z, ctx.zcb)
tot_pcp = [sum(f0, a_pcpexp[:,i] .* getxout(:F_pcp, i)[icb,:]) for i in eachindex(xx)]
tot_cld = [sum(f0, a_pcpexp[:,i] .* getxout(:F_cld, i)[icb,:]) for i in eachindex(xx)]
round.(tot_pcp ./ tot_pcp[2]  .- 1, sigdigits=2)
pcp_W_m2 = ctx.rhoL * tot_pcp
# plot total precipitaiton vs. precipitation efficiency

tot_pcp ./ tot_cld # ~-0.15

slope(pcp_W_m2, xx) # -75 W/m^2 / x
slope(pcp_W_m2, xx) / (mean(pcp_W_m2)/mean(xx)) # 2.036
slope( sum(f0, a_pcpexp, dims=1)[:], xx) / mean(sum(f0, a_pcpexp, dims=1)/mean(xx)) # 0.857
slope( sum(f0, a_pcpexp, dims=1)[:], pcp_W_m2) / mean(sum(f0, a_pcpexp, dims=1)/mean(pcp_W_m2)) # 0.419

clf()
subplot(2,2,1)
plot( -pcp_W_m2, 100*sum(f0, a_pcpexp, dims=1)[:], ".")
ylabel("cloud fraction (%)"); xlabel("precipitation (W m\$^2\$)")
text(18, 5.6, "(ΔC/C)/(ΔP/P) = $(round( 
    slope( sum(f0, a_pcpexp, dims=1)[:], pcp_W_m2) / mean(sum(f0, a_pcpexp, dims=1)/mean(pcp_W_m2)), 
    digits=2 ))")

# cumsum all-sky moisture fluxes
# clf()
subplot(2,2,2)
for (i,x) in enumerate(xx)
    if (i-1)%10 == 0
        str = @sprintf("x=%4.2f", x)
        plot( tot_sink*1e3, 
            -ctx.rho*3600 * cumsum(f0.(a_pcpexp[:,i] .* getxout(:F_pcp, i)[icb,:])), # kg/kg m/s --> mm/h
            label=str )
    end
end
legend(frameon=false)
xlabel("moisture sink rate (km\$^{-1}\$)")
ylabel("precipitation\n(mm/h)")
ylim([0, 0.04])

subplot(2,2,4)
for (i,x) in enumerate(xx)
    if (i-1)%10 == 0
        str = @sprintf("x=%4.2f", x)
        plot( tot_sink*1e3, 
            1e3 * cumsum(f0.(a_pcpexp[:,i] .* getxout(:F_cld, i)[icb,:])),
            label=str )
    end
end
# legend(frameon=false)
xlabel("moisture sink rate (km\$^{-1}\$)")
ylabel("updraft moisture flux\n(g/kg m/s)")
ylim([0, 0.07])
suptitle("precipitation efficiency experiments")

subplot(2,2,3)
plot(xx, -pcp_W_m2)
xlabel("precipitation efficiency")
ylabel("precipitation (W m\$^{-2}\$)")
slope(pcp_W_m2, xx)
tight_layout()
# for f in split("png pdf svg eps")
#     savefig("pcp_sensitivity.$f")
# end

# cumsum all-sky moisture flux ratios - doesn't work
clf()
subplot(2,2,3)
for (i,x) in enumerate(xx)
    if 0.51 <= x <= 0.56
        str = @sprintf("x=%4.2f", x)
        semilogy( tot_sink*1e3, 
            cumsum(f0.(a_pcpexp[:,i] .* getxout(:F_pcp, i)[icb,:])) ./
            cumsum(f0.(a_pcpexp[:,2] .* getxout(:F_pcp, 2)[icb,:])), # kg/kg m/s --> mm/h
            label=str )
    end
end
legend(frameon=false)
xlabel("moisture sink rate (km\$^{-1}\$)")
ylabel("precipitation (mm/h)")
ylim([5e-1, 5])

subplot(2,2,4)
for (i,x) in enumerate(xx)
    if 0.51 <= x <= 0.56
        str = @sprintf("x=%4.2f", x)
        semilogy( tot_sink*1e3, 
            ( cumsum(f0.(a_pcpexp[:,i] .* getxout(:F_cld, i)[icb,:])) ./
              cumsum(f0.(a_pcpexp[:,2] .* getxout(:F_cld, 2)[icb,:]))   ),
            label=str )
    end
end
# legend(frameon=false)
xlabel("moisture sink rate (km\$^{-1}\$)")
ylabel("updraft moisture flux (g/kg m/s)")
ylim([8e-1, 1.2])
tight_layout()

clf()
let i = searchsortedlast(xx, 0.63)
    # plot( 1e3 * (f0.(a_pcpexp[:,i] .* getxout(:F_cld, i)[icb,:])),
    #     -ctx.rho*3600 * (f0.(a_pcpexp[:,i] .* getxout(:F_pcp, i)[icb,:])),
    #     ".-", markersize=1) # all-sky
    plot( 1e3 * (f0.(getxout(:F_cld, i)[icb,:])),
        -ctx.rho*3600 * (f0.(getxout(:F_pcp, i)[icb,:])),
        ".-", markersize=1, linestyle="none") # in-cloud
end
xlim([0.5, 2.5])
ylim([0, 2])
# not in the same UNITS!
# plot([0,2.5], [0,2.5], "k", linewidth=0.5)
# plot([0,2.5], [0,1.25], "k", linewidth=0.5)
ylabel("precipitation (mm/h)")
xlabel("updraft (g/kg m/s)")
title("in-cloud moisture fluxes")
gca().set_aspect("equal")

# clf()
# plot(tot_sink, cumsum(f0.(a_pcpexp), dims=1))

# cloud fraction and flux table for the x experiments, % change
open("cloud_frac_table_pcp.txt", "w") do io
    redirect_stdout(io) do
        println("cloud fraction and fluxes, % change from control (meso) or x=0.630 (x=0.640)")
        println(@sprintf("%-15s | %10s | %10s | %10s", "experiment", "ΔF_cld", "ΔF_pcp", "ΔC/C"))
        println("-"^60)
        println(@sprintf("%-15s | %10.2f | %10.2f | %10.2f", "meso",
            (100 .* dcld_itp_ztop( ExpDict["meso"], ExpDict["control"] ) )... ))
        println(@sprintf("%-15s | %10.2f | %10.2f | %10.2f", "x=0.640",
            (100 .* dcld_itp_ztop( PcpExpDict["x=0.640"], PcpExpDict["x=0.630"] ) )... ))
    end
end

# ensemble flux profiles and diagnostics including x=0.64 (meso)
plot_ensemble_flux_profiles([ExpDict["control"], ExpDict["subsidence-5%"], ExpDict["q&qs+7%"], ExpDict["meso"], ExpDict["x+1%"]])
compare_x_experiments(ExpDict; ctx=ctx, names=["control", "q&qs+7%", "meso", "x+1%"])

# Why does the precipitation change cross zero near 2.45 km? Decompose the change in
# all-sky precipitation flux from the parent (q&qs+7%), summing over clouds matched by sink rate:
#   micro : each kept cloud's precipitating fraction r_i = G_pcp/(G_cld+G_pcp) changes,
#           with its total flux G_i = G_cld+G_pcp held at the parent's (levels inside both clouds)
#   lost  : minus the parent precipitation of clouds that lose their cloud top in the experiment
#   growth: the rest -- change of kept clouds' flux G_i, and kept clouds growing into
#           levels above their parent tops
# micro + lost + growth = total exactly.
function pcp_decomposition(e, p)
    Gtot(x) = coalesce.(x.output.G_cld .+ x.output.G_pcp, NaN)
    Ge, Gp = Gtot(e), Gtot(p)
    re = coalesce.(e.output.G_pcp, NaN) ./ Ge
    rp = coalesce.(p.output.G_pcp, NaN) ./ Gp
    both = isfinite.(re) .& isfinite.(rp)
    micro = vec(sum(ifelse.(both, Gp .* (re .- rp), 0.0), dims=2))
    ilost = findall(i -> good(p.output.ztop[i]) && !good(e.output.ztop[i]), eachindex(p.output.ztop))
    lost = -vec(sum(f0, p.output.G_pcp[:, ilost], dims=2))
    Pe = vec(sum(f0, e.output.G_pcp, dims=2))
    Pp = vec(sum(f0, p.output.G_pcp, dims=2))
    total = Pe .- Pp
    return (; total, micro, lost, growth=total .- micro .- lost, Pp, nlost=length(ilost))
end

let p = ExpDict["q&qs+7%"], n = "x+1%"
    fig = gcf(); fig.set_size_inches([5, 6]); fig.clf()
    ax = fig.add_subplot(1, 1, 1)
    pct(t, Pp) = [z < ctx.zcb || Pi == 0 ? NaN : 100*ti/Pi for (ti, Pi, z) in zip(t, Pp, ctx.z)] # % of parent precip; >0 = more precip
    d = pcp_decomposition(ExpDict[n], p)
    ax.plot(pct(d.total,  d.Pp), ctx.z/1e3, color="k",  linewidth=1.5, label="total")
    ax.plot(pct(d.micro,  d.Pp), ctx.z/1e3, color="C0", linewidth=1.0, label="micro (kept clouds' r_i, parent G_i)")
    ax.plot(pct(d.lost,   d.Pp), ctx.z/1e3, color="C3", linewidth=1.0, label="lost clouds ($(d.nlost))")
    ax.plot(pct(d.growth, d.Pp), ctx.z/1e3, color="C2", linewidth=1.0, label="growth (kept clouds' G_i, new levels)")
    ax.axvline(0, color="k", linewidth=0.5)
    ax.set_ylim([0.7, 3.2])
    ax.set_xlabel("change in precipitation flux, $n − q&qs+7% (%)")
    ax.set_ylabel("height (km)")
    ax.legend(frameon=false, fontsize=9)
    fig.tight_layout()
end
