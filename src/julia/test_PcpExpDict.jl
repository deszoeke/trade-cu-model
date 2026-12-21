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
