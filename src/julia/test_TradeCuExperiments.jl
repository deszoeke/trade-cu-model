# using REPL
# REPL.activate(TradeCuExperiments) # steps in to module scope
using Revise
# using Debugger

using PythonPlot, PythonCall
using Printf
using Statistics

includet("TradeCuExperiments.jl")
using .TradeCuExperiments
Experiment = TradeCuModel.Experiment
includet("TradeCuAnalysis.jl")

# a dictionary of experiments containing control and std experiments
# and a controlsink experiment with sink rate fixed to the control
ctx, ExpDict, controlsink, sinkm5, sinkp5 = test_control_sink();

#= save the control experiment to a netcdf file
    tradeCuModelDataFile = "/Users/deszoeks/Projects/ATOMIC/trade-cu-model/data/tradeCu_clouds_flux_xp53_cb700.nc"
    write_nc_model_run( tradeCuModelDataFile, ctx, ExpDict["control"] )
=#

# load standard parameters
( qm, qs, zcb, qcb, x, divg, sfc_adv,
    tot_sink, cth_bin, rfv_acc, rfv_nrm, 
    rho, rhoL, ns, nz ) = setup_experiments(ctx=ctx);

control = ExpDict["control"]
DIM = ExpDict["q&qs+7%"]
PcpExpDict, xx  = define_pcp_experiments( ; ctx=ctx, control=control, xx=0.60:0.005:0.65)
meso = define_experiment(DIM; name="DIM, x=0.64", 
    description="x=0.64, q and qs +7%, subsidence-5%, RH=control",
    x=0.64 )
integrate_experiment!(meso; ctx=ctx)
push!(ExpDict, "meso" => meso)
# precipitation efficiency +1% (relative), branching from q&qs+7%
xp1 = define_experiment(DIM; name="DIM, x+1%",
    description="x=1.01*0.63, q and qs +7%, subsidence-5%, RH=control",
    x=1.01*DIM.input.x )
integrate_experiment!(xp1; ctx=ctx)
push!(ExpDict, "x+1%" => xp1)
# control precipitation efficiency is inherited by the DIM branch
@assert control.input.x == DIM.input.x == 0.63 && meso.input.x == 0.64 && xp1.input.x ≈ 0.6363

# table values
# icb = searchsortedlast(ctx.z, ctx.zcb)
# sum(skipmissing(ExpDict["subsidence-5%"].output.M[icb,:])) /
# sum(skipmissing(ExpDict["control"].output.M[icb,:])) - 1
# sum(skipmissing(ExpDict["subsidence-5%"].output.acld .* ExpDict["subsidence-5%"].output.F_cld[icb,:])) / 
# sum(skipmissing(ExpDict["control"].output.acld .* ExpDict["control"].output.F_cld[icb,:])) - 1
# sum(skipmissing(ExpDict["q&qs+7%"].output.acld .* ExpDict["q&qs+7%"].output.F_cld[icb,:])) / 
# sum(skipmissing(ExpDict["control"].output.acld .* ExpDict["control"].output.F_cld[icb,:])) - 1
# sum(skipmissing(ExpDict["subsidence-5%"].output.acld .* ExpDict["subsidence-5%"].output.F_pcp[icb,:])) / 
# sum(skipmissing(ExpDict["control"].output.acld .* ExpDict["control"].output.F_pcp[icb,:])) - 1
# sum(skipmissing(ExpDict["q&qs+7%"].output.acld .* ExpDict["q&qs+7%"].output.F_pcp[icb,:])) / 
# sum(skipmissing(ExpDict["control"].output.acld .* ExpDict["control"].output.F_pcp[icb,:]))  - 1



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

# print readable table for E1 experiments
open("cloud_frac_table.txt", "w") do io
    redirect_stdout(io) do
        println("cloud fraction and fluxes, % change from control")
        println(@sprintf("%-15s | %10s | %10s | %10s", "experiment", "ΔF_cld", "ΔF_pcp", "ΔC/C")) # interpolating to ztop
        println("-"^60)
        for exp in ["subsidence-5%", "q&qs+7%", "lclRH+0.003", "lclRH+0.006", "meso", "x+1%"]
            println(@sprintf("%-15s | %10.2f | %10.2f | %10.2f", exp, 
                (100 .* dcld_itp_ztop( ExpDict[exp], ExpDict["control"] ) )... ))
        end
        # println(@sprintf("%-15s | %10.2f | %10.2f | %10.2f", "x=0.630", 
        #         (100 .* dcld_itp_ztop( PcpExpDict["x=0.630"], ExpDict["control"] ) )... ))
        for exp in ["x=0.640"]
            println(@sprintf("%-15s | %10.2f | %10.2f | %10.2f", exp, 
                (100 .* dcld_itp_ztop( PcpExpDict[exp], PcpExpDict["x=0.630"] ) )... ))
        end
    end
end
# Inverse dependence of mass flux on Δq, M = G/(Δq) 
# increases Δq and decreases M = a*w and thus cloud fraction.

# mesoscale organization experiments with different sink rates
# cloud tops lie on the same curve when plotted vs sink rate
# plot(ExpDict["control"].input.tot_sink*1e3, ExpDict["control"].output.ztop/1e3)
# plot(ExpDict["sink+5%"].input.tot_sink*1e3, ExpDict["sink+5%"].output.ztop/1e3)
# plot(ExpDict["sink-5%"].input.tot_sink*1e3, ExpDict["sink-5%"].output.ztop/1e3)
# clf() # plot vs. category subscripts - shifts same height clouds to different sink rates
# plot( ExpDict["control"].output.ztop/1e3)
# plot( ExpDict["sink+5%"].output.ztop/1e3)
# plot( ExpDict["sink-5%"].output.ztop/1e3)


# SinkExpDict cloud-ratio analysis moved to test_SinkExpDict.jl

# Can't independently change the moisture flux G and the cloud
# fraction at each cloud top height (moisture sink rate). 
# The cloud fraction is determined by the moisture flux G(h) as a function of cloud top height distribution.
# Could change the precipitation efficiency, though.


plot_exp_vs_control(ExpDict["control"], ExpDict["sink-5%"], ExpDict["sink+5%"], 
    :ztop; f=(x->x*1e-3))
plot([0.7, 3.5], [0.7, 3.5], "k-", linewidth=0.5, label="1:1")
ylim([0.7, 3.2]); xlim([0.7, 3.2]) # not affected by flux distribution
title("cloud top height (km)")
# for f in ["png", "pdf", "svg"]
#     gcf().savefig("sink_expmt_ztop.$f")
# end

plot_exp_vs_control(ExpDict["control"], ExpDict["sink-5%"], ExpDict["sink+5%"], 
    :M; f=(M->M[71,:]) ) # ack

plot_exp_vs_control(ExpDict["control"], ExpDict["sink-5%"], ExpDict["sink+5%"], 
    :acld; linestyle="none", marker=".", markersize=1 )

# print readable table for sink rate experiments - deprecated
if false
begin
    println("cloud fraction, % change from control")
    println(@sprintf("%-15s | %10s", "experiment", "dlna")) # interpolating to ztop
    println("-"^30)
    for exp in ["sink-5%", "sink+5%"]
        # println(@sprintf("%-15s | %10.2f", exp, 
        #     100*dlna( ExpDict[exp], ExpDict["control"]) ) )
        println(@sprintf("%-15s | %10.2f", exp, 
            100*dlna_sameinds( ExpDict[exp], ExpDict["control"]) ) )
        # println(@sprintf("%-15s | %10.2f", exp, 
        #     100*dlna_itp_ztop( ExpDict[exp], ExpDict["control"]) ) )
        # clouds up to the same heights have the same cloud fraction.
    end
end
end

# plot cumulative cloud fraction vs. cloud top height for mesoscale experiments


clf()
let c = ExpDict["control"]
    plot([0, sum(f0.(c.output.acld))], [0, sum(f0.(c.output.acld))], "k-", linewidth=0.5, label="control, a=$(round(100*sum(f0.(c.output.acld)), digits=1))%")
end
let e = ExpDict["sink+5%"], c = ExpDict["control"]
    plot( cumsum(f0.(c.output.acld)), cumsum(Float64.(f0.(e.output.acld))), label="$(e.name), a=$(round(100*sum(f0.(e.output.acld)), digits=1))%")
end
let e = ExpDict["sink-5%"], c = ExpDict["control"]
    plot( cumsum(f0.(c.output.acld)), cumsum(Float64.(f0.(e.output.acld))), label="$(e.name), a=$(round(100*sum(f0.(e.output.acld)), digits=1))%")
end
ylabel("experiment")
xlabel("control")
legend(frameon=false)


expmts = ["control", "subsidence-5%", "q&qs+7%", "lclRH+0.003", "lclRH+0.006"]
fig = gcf(); fig.clf()
ax = plot_cld_tot_profs(expmts)

expmts = ["control", "sink-5%", "sink+5%"]
fig = gcf(); fig.clf()
ax = plot_cld_tot_profs(expmts)
# it's a bookkeeping difference that the cloud fraction increases slightly for
# lower sink rates. Clouds lift for weaker sink rates and represent more of the
# fluxes and cloud fraction.


# plot Δq = qc-qm for surface (1-RH)-5% experiment
# expmts = ["control", "subsidence-5%", "q&qs+7%", "sfc(1-RH)-5%"]
exp = "lclRH+0.003"
e = ExpDict[exp]
c = ExpDict["control"]
fig = gcf(); # fig.set_size_inches([5, 5]); 
fig.clf()
ax = fig.subplots(1, 1)
qx = (100*log.(max.(0, dq_cld(e)./dq_cld(c)))); # % change in Δq relative to control
qx[ctx.z .< ctx.zcb, :] .= NaN; # mask below cloud base
for (i, zt) in enumerate(e.output.ztop) # mask above cloud top; no cloud top -> mask column
    good(zt) ? (qx[ctx.z.>=zt.+10.0, i] .= NaN) : (qx[:, i] .= NaN)
end
# qx[qx.<1.0] .= NaN; qx[qx.>4.25] .= NaN;
plot_exp_var(e, qx, ctx; ax=ax, cmap=get_cmap("BuPu", 13) ) #, vmin=1.0, vmax=4.25)
ax.plot([0.7, 3.5], [0.7, 3.5], "k-", linewidth=0.5)
ax.plot([0.7, 3.5], [0.7, 0.7], "k-", linewidth=0.5)
ax.plot(c.output.ztop/1e3, e.output.ztop/1e3, "w-", linewidth=0.5, label="experiment cloud height")
ax.set_title("\$d\$ln\$(q_c-q)\$ [%] for $(exp) - control")
ax.set_ylabel("z coordinate (km)")
ax.set_xlabel("cloud top height (km)")
fig.tight_layout()
# [ fig.savefig("experiment_dq.$f") for f in ["png", "pdf", "svg"] ];


# redo for control sink experiments
expmts = ["control", "sink-5%", "sink+5%"]
fig = gcf(); fig.set_size_inches([9.6, 5]); fig.clf()
axs = fig.subplots(2, 3)
for (i, exp) in enumerate(expmts)
    ax = axs[0, i-1]
    plot_exp_var_ztop(ExpDict[exp], ExpDict["control"], 
        :w, ctx; vmin=0.0, vmax=1.0, ax=ax)
    ax.set_title(exp, size=14)
    (i-1)%3 == 0 && ax.set_ylabel("vertical velocity (m/s)\n\nexperiment height (km)", size=14)
end
for (i, exp) in enumerate(expmts)
    ax = axs[1, i-1]
    ql = 1e3*coalesce.(calc_ql(ExpDict[exp]), NaN)
    ql[ql.<=0] .= NaN
    plot_exp_var_ztop(ExpDict[exp], ExpDict["control"], 
        ql, ctx; vmin=0.0,vmax=2.0, ax=ax)
    ax.set_title(exp, size=14)
    (i-1)%3 == 0 && ax.set_ylabel("cloud liquid (g/kg)\n\nexperiment height (km)", size=14)
    ax.set_xlabel("control height (km)", size=14)
end
fig.tight_layout()
# [ fig.savefig("experiment_cloud_w_ql.$f") for f in ["png", "pdf", "svg"] ]

# plot mass and moisture flux
fig = gcf(); fig.set_size_inches([9.6, 5]); fig.clf()
axs = fig.subplots(2, 3)
for (i, exp) in enumerate(expmts)
    ax = axs[0, i-1]
    plot_exp_var_ztop(x->1e3*x,ExpDict[exp], ExpDict["control"], 
        :M, ctx; vmin=0.0, vmax=1.0, ax=ax)
    ax.set_title(exp, size=14)
    (i-1)%3 == 0 && ax.set_ylabel("mass flux (10\$^{-3}\$ m/s)\n\nexperiment height (km)", size=14)
end
for (i, exp) in enumerate(expmts)
    ax = axs[1, i-1]
    plot_exp_var_ztop(x->1e3*x, ExpDict[exp], ExpDict["control"], 
        :F_cld, ctx; vmin=0.0,vmax=2.0, ncolor=10, ax=ax)
    ax.set_title(exp, size=14)
    (i-1)%3 == 0 && ax.set_ylabel("in-cloud moisture flux\n(g/kg m/s)\nexperiment height (km)", size=14)
    ax.set_xlabel("control height (km)", size=14)
end
fig.tight_layout()
# [ fig.savefig("experiment_cloud_M_F.$f") for f in ["png", "pdf", "svg"] ]


# sum a flux over all categories
fig = gcf(); fig.set_size_inches([9.6, 5]); 
fig.clf()
ax = fig.add_subplot(1, 2, 1)
ax.plot( 1e5*sum(f0, ExpDict["control"].output.G_cld, dims=2), ctx.z/1e3, color="black", label="control")
ax.plot( 1e5*sum(f0, ExpDict["sink-5%"].output.G_cld, dims=2), ctx.z/1e3, color="tab:blue", label="sink-5%")
ax.plot( 1e5*sum(f0, ExpDict["sink+5%"].output.G_cld, dims=2), ctx.z/1e3, color="tab:orange", label="sink+5%")
ax.plot(-1e5*sum(f0, ExpDict["control"].output.G_pcp, dims=2), ctx.z/1e3, linewidth=0.3, color="black")
ax.plot(-1e5*sum(f0, ExpDict["sink-5%"].output.G_pcp, dims=2), ctx.z/1e3, linewidth=0.3, color="tab:blue")
ax.plot(-1e5*sum(f0, ExpDict["sink+5%"].output.G_pcp, dims=2), ctx.z/1e3, linewidth=0.3, color="tab:orange")
ax.set_ylim([0.5, 3.5])
ax.set_ylabel("height (km)")
ax.set_xlabel("\$G_{cld},\$ \$G_{pcp}\$ (10\$^{-5}\$kg/kg m/s)\nall-sky cloud, precip moisture flux ")
ax.legend(frameon=false)
ax = fig.add_subplot(1, 2, 2)
ax.plot(sum(f0, ExpDict["control"].output.M, dims=2), ctx.z/1e3, color="black", label="control")
ax.plot(sum(f0, ExpDict["sink-5%"].output.M, dims=2), ctx.z/1e3, color="tab:blue", label="sink-5%")
ax.plot(sum(f0, ExpDict["sink+5%"].output.M, dims=2), ctx.z/1e3, color="tab:orange", label="sink+5%")
ax.set_ylim([0.5, 3.5])
# ax.set_ylabel("height (km)")
ax.set_xlabel("\$M\$ (m/s)\ncloud mass flux ")
fig.tight_layout()
# [ fig.savefig("experiment_totali_cloud_G_M.$f") for f in ["png", "pdf", "svg"] ]


ensemble_expmts = [ExpDict["control"], ExpDict["subsidence-5%"], ExpDict["q&qs+7%"], ExpDict["meso"], ExpDict["x+1%"]] # meso is "DIM, x=0.64"
plot_ensemble_flux_profiles(ensemble_expmts)

# check: fractional top-cell ensemble sum vs raw sum over categories (difference ≲ one category's flux)
let e = ExpDict["x+1%"], ii = findall(1000 .<= ctx.z .<= 2500)
    raw = vec(sum(f0, e.output.G_cld, dims=2))
    wtd = ensemble_sum(e, :G_cld; ctx=ctx)
    maxcat = maximum(f0, e.output.G_cld[ii,:])
    println("max |weighted - raw| / max category G_cld, 1-2.5 km: ",
        maximum(abs.(wtd[ii] .- raw[ii])) / maxcat)
end
# [ gcf().savefig("experiment_ensemble_M_G_P.$f") for f in ["png", "pdf", "svg"] ]

idx = round.(Int32, range(1; stop=600, length=15))
fig = gcf(); fig.set_size_inches([9.6, 5]);
fig.clf()
ax = fig.add_subplot(1, 1, 1)
ax.plot(ExpDict["control"].output.w[:,idx], ctx.z/1e3, linewidth=1, label="control")
# ax.plot(ExpDict["sink-5%"].output.w[:,1:20:end], ctx.z/1e3, color="tab:blue", label="sink-5%")
# ax.plot(ExpDict["sink+5%"].output.w[:,1:20:end], ctx.z/1e3, color="tab:orange", label="sink+5%")
ax.set_ylim([0.6, 3.01])
ax.set_xlabel("in-cloud vertical velocity (m/s)")
ax.set_ylabel("height (km)")
# [ fig.savefig("experiment_totali_cloud_w.$f") for f in ["png", "pdf", "svg"] ]   

fig = gcf(); fig.set_size_inches([9.6, 5]);
fig.clf()
ax = fig.add_subplot(1, 1, 1)
ax.plot(1e3*(ExpDict["control"].output.qc[:,idx].-ExpDict["control"].input.qm[:]), 
    ctx.z/1e3, linewidth=1.0, color="tab:blue", label="control")
ax.plot(1e3*max.(0, (ExpDict["control"].output.qc[:,idx].-ExpDict["control"].input.qs[:])), 
    ctx.z/1e3, linewidth=0.6, color="tab:orange",label="control")
ax.set_ylim([0.6, 3.02])
ax.set_xlabel("cloud specific humidity difference \$q_c-q\$ (g/kg)")
ax.set_ylabel("height (km)")
# text(0, 1.5, "strong sink rate", fontsize=14)
text(5, 1.5, "weak sink rate", fontsize=14)
# [ fig.savefig("experiment_totali_cloud_qc.$f") for f in ["png", "pdf", "svg"] ] 


ctl = ExpDict["control"]
TradeCuModel.plot_qv_qc_w(ctl.input.tot_sink, ctx.z, 
    ctl.output.acld, ctl.output.ztop, ctl.output.qc,
    ctl.output.F_cld, ctl.output.w, ctl.input.qm, ctl.input.qs)
# [ fig.savefig("control_qv_qc_w.$f") for f in ["png", "pdf", "svg", "eps"] ]
# include("test_DIMsink.jl")  # deprecated DIMsink branch
# include("test_SinkExpDict.jl")  # control sink-rate batch, SinkExpDict
