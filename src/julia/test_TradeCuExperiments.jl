# using REPL
# REPL.activate(TradeCuExperiments) # steps in to module scope
using Revise
# using Debugger

using PythonPlot, PythonCall
using Printf
using Statistics

# facilitate and customize plots
if @isdefined(PythonPlot) && @isdefined(PythonCall)
    "Convert arrays with missing to numpy masked arrays without overriding global conversion."
    function as_masked_array(a::AbstractArray{Union{T,Missing},N}) where {T<:Real,N}
        np = PythonCall.pyimport("numpy")
        np.ma.array(coalesce.(a, NaN), mask=ismissing.(a))
    end

    "close plots with close(\"all\")"
    close(x) = PythonCall.pyimport("matplotlib.pyplot").close(x)
elseif @isdefined(PyPlot) && @isdefined(PyCall)
    # using PyCall: PyObject
    # allow for plotting with missing values
    function PyCall.PyObject(a::Array{Union{T,Missing},N}) where {T,N}
        numpy_ma = PyCall.pyimport("numpy").ma
        pycall(numpy_ma.array, Any, coalesce.(a,zero(T)), mask=ismissing.(a))
    end
end

includet("TradeCuExperiments.jl")
using .TradeCuExperiments
Experiment = TradeCuModel.Experiment

pd = permutedims

# set up plot defaults
PythonPlot.matplotlib.rcParams["font.family"] = "sans-serif"
PythonPlot.matplotlib.rcParams["font.sans-serif"] = ["Helvetica", "Arial", "OpenSans"]
# make fonts bigger by mutating rcParams
fsz = 12
font_settings = Dict(
    "font.size" => fsz,         # Base size
    "axes.titlesize" =>fsz+2,   # Subplot titles
    "axes.labelsize" => fsz+2,  # X/Y labels
    "xtick.labelsize" => fsz,   # X-axis numbers
    "ytick.labelsize" => fsz,   # Y-axis numbers
    "legend.fontsize" => fsz    # Legend text
)
matplotlib.rcParams.update(font_settings)

# a dictionary of experiments containing control and std experiments
# and a controlsink experiment with sink rate fixed to the control
ctx, ExpDict, controlsink, sinkm5, sinkp5 = test_control_sink();

#= save the control experiment to a netcdf file
    tradeCuModelDataFile = "/Users/deszoeks/Projects/ATOMIC/trade-cu-model/data/tradeCu_clouds_flux_xp53_cb700.nc"
    write_nc_model_run( tradeCuModelDataFile, ctx, ExpDict["control"] )
=#

# load standard parameters
( qm, qs, zcb, qcb, E_cb, x, divg, sfc_adv,
    tot_sink, cth_bin, rfv_acc, rfv_nrm, 
    rhoL, ns, nz ) = setup_experiments(ctx=ctx);

control = ExpDict["control"]
DIM = ExpDict["q&qs+7%"]
SinkExpDict = define_sink_experiments(; ctx=ctx, control=control)
PcpExpDict, xx  = define_pcp_experiments( ; ctx=ctx, control=control, xx=0.60:0.005:0.65)
meso = define_experiment(DIM; name="DIM, x=0.64", 
    description="x=0.64, q and qs +7%, E_cb+2%, subsidence-5%, RH=control",
    x=0.64 )
integrate_experiment!(meso; ctx=ctx)
push!(ExpDict, "meso" => meso)

good(x) = !ismissing(x) && isfinite(x)
f0(x) = good(x) ? x : 0

"common moisture flux sum plot"
moisture_flux_sum(E::Experiment) = moisture_flux_sum([E::Experiment])
function moisture_flux_sum(VE::Vector{Experiment})
    nx = length(VE)
    
    icb = searchsortedlast(ctx.z, ctx.zcb)

    subplot(2,2,2)
    for i in eachindex(VE)
        e = VE[i]
        str   = e.name
        acld  = e.output.acld
        F_pcp = e.output.F_pcp[icb,:]
        plot( e.input.tot_sink*1e3, 
            -ctx.rho*3600 * cumsum(f0.(acld .* F_pcp)), # kg/kg m/s --> mm/h
            label=str )
    end
    legend(frameon=false)
    xlabel("moisture sink rate (km\$^{-1}\$)")
    ylabel("precipitation\n(mm/h)")
    ylim([0, 0.03])

    subplot(2,2,4)
    for i in eachindex(VE)
        e = VE[i]
        str   = e.name
        acld  = e.output.acld
        F_cld = e.output.F_cld[icb,:]
        plot( tot_sink*1e3, 1e3 * cumsum(f0.(acld .* F_cld)),
            label=str )
    end
    xlabel("moisture sink rate (km\$^{-1}\$)")
    ylabel("updraft flux\n(g/kg m/s)")
    gcf()
end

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


function getx(i; xx=xx)
    PcpExpDict[@sprintf("x=%5.3f", xx[i])]
end
getxin(v::Symbol ,i) = getfield( getx(i).input , v )
getxout(v::Symbol,i) = getfield( getx(i).output, v )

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

slope(y,x) = cov(y, x) / var(x)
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

# Get matched total sink rate and cloud top ensemble from control experiment
# aligned with the z grid for use in experiments.
# controlsink.output.acld; cloud fractions interpolated to ztop = z grid
function good_sinks(controlsink; zb=700.0, zt=4000.0)
    ii     = findall(x-> zb<=x<=zt, ctx.z)       # z-grid indices for 700–4000 m
    ii_cth = findall(x-> zb<=x<=zt, ctx.cth_bin)  # GOES CTH indices for 700–4000 m
    acld  = controlsink.output.acld               # model cloud fractions (331 elements)
    sinkz = controlsink.input.tot_sink            # 331 elements
    acc   = ctx.rfv_acc[ii_cth]                   # GOES survival function (decreasing)
    (ctx.z[ii], sinkz, acc, acld)
end
ztop, sinkz, acc, acld = good_sinks(controlsink);

#= deprecate control-sink and DIMsink experiments.

# DIM experiments with different sink rates, to simulate mesoscale organization changes
DIMsink = define_experiment(controlsink; 
    name="DIMsink", description="DIM sink rate, cloud tops align with z grid",
    qm=1.07*qm, qs=1.07*qs, qcb=1.07*qcb,
    E_cb=1.02*E_cb,
    divg=0.95*divg, sfc_adv=0.95*sfc_adv,
    tot_sink=sinkz,               # sinkz decreases with index
    cth_bin= ztop, rfv_nrm= acld, # probably ignored
    control=false, a_i_control=controlsink.output.acld, M_i_control=controlsink.output.M );
DIMsinkm5 = define_experiment(DIMsink; name="DIMsink-5%", description="DIM sink rate -5%",
    tot_sink=sinkz*0.95 );
DIMsinkp5 = define_experiment(DIMsink; name="DIMsink+5%", description="DIM sink rate +5%",
    tot_sink=sinkz*1.05 );

# integrate
for exp in [DIMsink, DIMsinkm5, DIMsinkp5]
    println(exp.name)
    integrate_experiment!(exp, ctx=ctx)
    push!(ExpDict, exp.name => exp)
end

# recompute the cloud fraction for the DIM experiments, assuming
# w_i is invariant from the control experiment, stretching w profile from old ztop to new ztop.
# a_i = new_area( ExpDict["DIMsink"], ExpDict["control-sink"], ctx )
# cloud BASE mass flux is proportional tocloud fraction.
=#

# quick count of valid fields
good(x) = !ismissing(x) && isfinite(x)
f0(x) = good(x) ? x : 0

function inventory(e)
    for f in fieldnames(typeof(e))
        v = getfield(e, f)
        if eltype(v) <: Union{Missing, T} where T <: Number
            println("$(string(f)) has $(sum(good,v))")
        else
            println("$(string(f)) is nonnumeric.")
        end
    end
end
# inventory(ExpDict["control-sink"].input)
# inventory(ExpDict["control-sink"].output)

# analyze total cloud fraction from experiments
totcld(e) =  sum(filter(isfinite,skipmissing(e.output.acld)))
# totcld(ExpDict["control-sink"]), totcld(ExpDict["DIMsink"]), totcld(ExpDict["DIMsink-5%"]), totcld(ExpDict["DIMsink+5%"])
dlna(e,c) = log(totcld(e)/totcld(c))
function dlna_sameinds(e,c) 
    ii = good.(e.output.acld) .& good.(c.output.acld)
    log(sum(e.output.acld[ii])/sum(c.output.acld[ii]))
end
# limiting to same sink rate has no effect on E1 experiments
function dlna_limit_index(e,c) 
    ik = findall(x-> !ismissing(x) && isfinite(x), c.output.ztop)
    totcld(e) =  sum(filter(isfinite,skipmissing(e.output.acld[ik])))
    log(totcld(e)/totcld(c))
end
function dlna_limit_ztop(e,c) # do not go above the highest experiment or control cloud top height
    ik = findall(x-> !ismissing(x) && isfinite(x), c.output.ztop)
    ij = findall(x-> !ismissing(x) && isfinite(x), e.output.ztop)
    im = min(ik,ij)
    # println("max ztop for control = $(mz/1e3) km, max ztop for experiment = $(maximum(e.output.ztop[ij])/1e3) km")
    log(sum(e.output.acld[im])/sum(c.output.acld[im]))
end

"""
dcld_itp_ztop(e,c)   interpolate at max control.output.ztop
compares the same valid cloud levels as the highes valid cloud top
in the control AND the experiment.
"""
function dcld_itp_ztop(e,c)
    ik = findall(x-> !ismissing(x) && isfinite(x), c.output.ztop)
    ij = findall(x-> !ismissing(x) && isfinite(x), e.output.ztop)
    mz = min(maximum(c.output.ztop[ik]), maximum(e.output.ztop[ij]))

    ca = TradeCuModel.interpolate_ascending(
        coalesce.(c.output.ztop[ik],NaN), 
        cumsum(coalesce.(c.output.acld[ik],NaN)) )(mz)
    cFc = TradeCuModel.interpolate_ascending(
        coalesce.(c.output.ztop[ik],NaN), 
        cumsum(coalesce.(c.output.acld[ik].*c.output.F_cld[icb,ik],NaN)) )(mz)
    cFp = TradeCuModel.interpolate_ascending(
        coalesce.(c.output.ztop[ik],NaN), 
        cumsum(coalesce.(c.output.acld[ik].*c.output.F_pcp[icb,ik],NaN)) )(mz)

    ea = TradeCuModel.interpolate_ascending(
        coalesce.(e.output.ztop[ij],NaN), 
        cumsum(coalesce.(e.output.acld[ij],NaN)) )(mz)
    eFc = TradeCuModel.interpolate_ascending(
        coalesce.(e.output.ztop[ij],NaN), 
        cumsum(coalesce.(e.output.acld[ij].*e.output.F_cld[icb,ij],NaN)) )(mz)
    eFp = TradeCuModel.interpolate_ascending(
        coalesce.(e.output.ztop[ij],NaN), 
        cumsum(coalesce.(e.output.acld[ij].*e.output.F_pcp[icb,ij],NaN)) )(mz)
    return eFc/cFc-1, eFp/cFp-1, ea/ca-1
end

# print readable table for E1 experiments
open("cloud_frac_table.txt", "w") do io
    redirect_stdout(io) do
        println("cloud fraction and fluxes, % change from control")
        println(@sprintf("%-15s | %10s | %10s | %10s", "experiment", "ΔF_cld", "ΔF_pcp", "ΔC/C")) # interpolating to ztop
        println("-"^60)
        for exp in ["subsidence-5%", "Ecb+2%", "q&qs+7%", "lclRH+0.003", "lclRH+0.006", "meso"]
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

function cloud_ratio(c,e)
    ii = @. good(c.output.acld) & good(e.output.acld)
    sum(e.output.acld[ii]) / sum(c.output.acld[ii])
end

ctl = SinkExpDict["sink+0%"]
cr = zeros(length(SinkExpDict))
p = -0.1:0.01:0.1
for (i, p) in enumerate(p)
    exp_name = @sprintf("sink%+d%%", p*100)
    e = SinkExpDict[exp_name]
    cr[i] = cloud_ratio(ctl, e)
end
# compute for cloud ratio for all pairs of experiments
crm = fill(NaN,length(p),length(p))
pr  = fill(NaN,length(p),length(p))
for i in eachindex(p)
    for j in eachindex(p)
        e_i = SinkExpDict[@sprintf("sink%+d%%", p[i]*100)]
        e_j = SinkExpDict[@sprintf("sink%+d%%", p[j]*100)]
        crm[i,j] = cloud_ratio(e_i, e_j)
        pr[i,j] = (1+p[j])/(1+p[i])
    end
end
clf()
subplot(2,1,1)
# plot(p, cr.-1, "ko-", linewidth=0.5, label="cloud fraction ratio")
plot(pr[:].-1, crm[:].-1,'.')
# xlabel("Δ sink rate (%)")
ylabel("Δ cloud fraction ratio")
subplot(2,1,2)
plot(pr[:].-1, (crm[:])./(pr[:]),'.')
xlabel("Δ sink rate (%)")
ylabel("Δ cloud fraction ratio / Δ sink rate")

# Can't independently change the moisture flux G and the cloud
# fraction at each cloud top height (moisture sink rate). 
# The cloud fraction is determined by the moisture flux G(h) as a function of cloud top height distribution.
# Could change the precipitation efficiency, though.

function plot_exp_vs_control(c::Experiment, e1::Experiment, e2::Experiment, var::Symbol; f=identity, kwargs...)
    cvar = f(getfield(c.output, var))
    e1var = f(getfield(e1.output, var))
    e2var = f(getfield(e2.output, var))

    clf() # plot experiment vs control cloud top heights
    plot( cvar, e1var, label=e1.name; kwargs...)
    plot( cvar, e2var, label=e2.name; kwargs...)
    xlabel("control"); ylabel("experiment")
    legend(frameon=false)
    return gcf()
end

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

# print readable table for E2 sink rate experiments
if false
    begin
        println("cloud fraction, % change from control")
        println(@sprintf("%-15s | %10s", "experiment", "dlna")) # interpolating to ztop
        println("-"^30)
        for exp in ["DIMsink", "DIMsink-5%", "DIMsink+5%"]
            println(@sprintf("%-15s | %10.2f", exp, 
                100*dlna_sameinds( ExpDict[exp], ExpDict["control-sink"]) ) )
        end
    end
end
# interpolating to the original ztop gives very different results
# Clouds with weaker sink rates rise above the original ztop.
# Stronger sink rates give missing clouds at original ztop.

clf()
plot([0, sum(f0.(c.output.acld))], [0, sum(f0.(c.output.acld))], "k-", linewidth=0.5, label="control, a=$(round(100*sum(f0.(c.output.acld)), digits=1))%")
let e = ExpDict["sink+5%"], c = ExpDict["control"]
    plot( cumsum(f0.(c.output.acld)), cumsum(Float64.(f0.(e.output.acld))), label="$(e.name), a=$(round(100*sum(f0.(e.output.acld)), digits=1))%")
end
let e = ExpDict["sink-5%"], c = ExpDict["control"]
    plot( cumsum(f0.(c.output.acld)), cumsum(Float64.(f0.(e.output.acld))), label="$(e.name), a=$(round(100*sum(f0.(e.output.acld)), digits=1))%")
end
ylabel("experiment")
xlabel("control")
legend(frameon=false)

"plot effect of experiments on cloud fraction profiles"
function plot_cld_tot_profs(expmts)
    ax = fig.add_subplot(1,1, 1)
    for (i, exp) in enumerate(expmts)
        ztop = ExpDict[exp].output.ztop
        ik = findall(x-> !ismissing(x) && isfinite(x), ztop)
        ac = cumsum(ExpDict[exp].output.acld[ik])
        ax.plot(ac*1e2, ztop[ik]/1e3, 
            linewidth=0.5, marker=".", markersize=2,
            label="$(exp), a=$(round(maximum(ac*100), digits=1))%")
    end
    ax.set_xlabel("cumulative cloud fraction (%)")
    ax.set_ylabel("cloud top height (km)")
    ax.set_xlim([0, 10]); ax.set_ylim([0.5, 3.5])
    ax.legend(frameon=false)
    return ax
end

expmts = ["control", "subsidence-5%", "q&qs+7%", "lclRH+0.003", "lclRH+0.006"]
fig = gcf(); fig.clf()
ax = plot_cld_tot_profs(expmts)

expmts = ["control", "sink-5%", "sink+5%"]
fig = gcf(); fig.clf()
ax = plot_cld_tot_profs(expmts)
# it's a bookkeeping difference that the cloud fraction increases slightly for
# lower sink rates. Clouds lift for weaker sink rates and represent more of the
# fluxes and cloud fraction.

# plotting experiment structure unpackers and calculators
unpack(v,e) = foldl(getfield, v; init=e)
multop(f, v, T...) = f.(broadcast(x->unpack(v,x), T)...)
# computes dlnM output between experiments e-c
f(x,y) = log(x/y)
dlnM = multop(f, [:output, :M], ExpDict["DIMsink"], ExpDict["control-sink"]);

# plotting functions for experiment output

"pcolormesh q::Matrix for experiment e"
function plot_exp_var(e::Experiment, q::Matrix, ctx=ctx; ncolor=10, ax=nothing, kwargs...)
    ax = isnothing(ax) ? gca() : ax
    ztop = e.output.ztop
    iz = findall(500.0 .<= ctx.z .<= 3500.0) # 10 m bins, z=500 m
    ik = findall(x-> !ismissing(x) && isfinite(x), ztop)
    pcm = ax.pcolormesh(ztop[ik]/1e3, ctx.z[iz]/1e3, q[iz,ik]; cmap=get_cmap("BuPu", ncolor), kwargs...)
    ax.get_figure().colorbar(pcm, ax=ax)
    ax.plot(ztop[ik]/1e3, e.output.acld[ik], "w-", linewidth=0.5, label="cloud_i fraction")
    ax.plot([0.5, 3.5], [0.5, 3.5], "k-", linewidth=0.5)
    ax.set_ylim([0.5, 3.5]); ax.set_xlim([0.5, 3.5]); ax.set_yticks([1.0, 2.0, 3.0],["1", "2", "3"])
    ax.set_aspect("equal")
end
"pcolormesh an experiment output variable var"
plot_exp_var(e::Experiment, var::Symbol, ctx=ctx; ax=nothing, kwargs...) = plot_exp_var(e::Experiment, getfield(e.output, var), ctx; ax=ax, kwargs...)
plot_exp_var(f, e::Experiment, var::Symbol, ctx=ctx; ax=nothing, kwargs...) = plot_exp_var(e::Experiment, f.(getfield(e.output, var)), ctx; ax=ax, kwargs...)

# plot Δq = qc-qm for surface (1-RH)-5% experiment
dq_cld(e) = e.output.qc .- e.input.qm
# expmts = ["control", "subsidence-5%", "q&qs+7%", "sfc(1-RH)-5%"]
exp = "lclRH+0.003"
e = ExpDict[exp]
c = ExpDict["control"]
fig = gcf(); # fig.set_size_inches([5, 5]); 
fig.clf()
ax = fig.subplots(1, 1)
qx = (100*log.(max.(0, dq_cld(e)./dq_cld(c)))); # % change in Δq relative to control
qx[ctx.z .< ctx.zcb, :] .= NaN; # mask below cloud base
for (i, zt) in enumerate(e.output.ztop); qx[ctx.z.>=zt.+10.0, i] .= NaN; end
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

# plot cloud w
expmts = ["control-sink", "DIMsink", "DIMsink-5%"]
fig = gcf(); fig.set_size_inches([10, 5]); fig.clf()
axs = fig.subplots(2, 3)
for (i, exp) in enumerate(expmts)
    ax = axs[0, i-1]
    plot_exp_var(ExpDict[exp], :w, ctx; vmax=1.0, ax=ax)
    ax.set_title(exp)
    (i-1)%3 == 0 && ax.set_ylabel("in-cloud vertical velocity (m/s)\n\nz coordinate (km)", size=12)
end
for (i, exp) in enumerate(expmts)
    ax = axs[1, i-1]
    plot_exp_var(ExpDict[exp], 1e3*calc_ql(ExpDict[exp]), ctx; vmin=0.0, vmax=2.0, ax=ax)
    # ax.set_title(exp)
    (i-1)%3 == 0 && ax.set_ylabel("cloud liquid water (g/kg)\n\nz coordinate (km)", size=12)
    ax.set_xlabel("cloud top height (km)")
end
fig.tight_layout()
# [ fig.savefig("experiment_cloud_vel_liquid.$f") for f in ["png", "pdf", "svg"] ]

"pcolormesh q::Matrix for experiment e as function of ztop"
function plot_exp_var_ztop(e::Experiment, c::Experiment, q::Matrix, ctx=ctx; ncolor=10, ax=nothing, kwargs...)
    q = coalesce.(q, NaN)
    ax = isnothing(ax) ? gca() : ax
    eztop = coalesce.(e.output.ztop, NaN)
    cztop = coalesce.(c.output.ztop, NaN)
    ii = findall(x-> 500.0<=x<=3500.0, ctx.z)
    eii = findall(x-> !ismissing(x) && isfinite(x) && 500.0<=x<=3500.0, eztop)
    cii = findall(x-> !ismissing(x) && isfinite(x) && 500.0<=x<=3500.0, cztop)
    pcm = ax.pcolormesh(cztop[eii]/1e3, ctx.z[ii]/1e3,  q[ii,eii]; cmap=get_cmap("RdYlBu_r", ncolor), kwargs...)
    ax.get_figure().colorbar(pcm, ax=ax)
    ax.plot(cztop[cii]/1e3, e.output.acld[cii], "w-", linewidth=0.5, label="cloud_i fraction")
    # ax.plot(cztop[cii]/1e3, eztop[eii]/1e3, "w-", linewidth=0.5, label="cloud_i fraction")
    ax.plot([0.5, 3.5], [0.5, 3.5], "k-", linewidth=0.5)
    ax.set_ylim([0.5, 3.5]); ax.set_xlim([0.5, 3.5]); ax.set_yticks([1.0, 2.0, 3.0],["1", "2", "3"])
    ax.set_aspect("equal")
end
"pcolormesh an experiment output variable var"
plot_exp_var_ztop(e::Experiment, c::Experiment, var::Symbol, ctx=ctx; ax=nothing, kwargs...) = plot_exp_var_ztop(e::Experiment, c::Experiment, getfield(e.output, var), ctx; ax=ax, kwargs...)
plot_exp_var_ztop(f, e::Experiment, c::Experiment, var::Symbol, ctx=ctx; ax=nothing, kwargs...) = plot_exp_var_ztop(e::Experiment, c::Experiment, f.(getfield(e.output, var)), ctx; ax=ax, kwargs...)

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

"sum flux over all categories" # just use G_cld
tot_i_flux(e, v=:F_cld) = sum(f0, getfield(e.output, v) .* pd(e.output.acld), dims=2)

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

"""
power law on log-log plot
y = y0 * (x/x0)^p
"""
plotl(x, y0, p) = loglog(x, y0 * (x./x[1]).^p) 
plotlz(z, x0, p) = loglog(x0 * (z./z[1]).^p, z) 

#=
# plot sink rate parameter ensembles for mesoscale experiments
clf()
subplot(2,2,1)
plot(1e3*controlsink.input.tot_sink, ctx.z/1e3, marker=".", linestyle="none", label="control")
plot(1e3*sinkm5.input.tot_sink, ctx.z/1e3, marker=".", linestyle="none", label="total sink -5%")
plot(1e3*sinkp5.input.tot_sink, ctx.z/1e3, marker=".", linestyle="none", label="total sink +5%")
plot(1e4*a_i[1:401], ctx.z[1:401]/1e3, "k", label=L"a_i")
legend( frameon=false )
ylabel("cloud top height (km)")
xlabel("total sink rate (km\$^{-1}\$)")
xlim([0, 6]); ylim([0, 3.5])
title("cloud top height vs. sink rate")

subplot(2,2,2)
plot(1e3*controlsink.input.tot_sink, 1e3*a_i, label="control")
plot(1e3*sinkm5.input.tot_sink, 1e3*a_i, label="total sink -5%")
plot(1e3*sinkp5.input.tot_sink, 1e3*a_i, label="total sink +5%")
title("cloud fraction vs. sink rate")
xlabel("total sink rate (km\$^{-1}\$)")
ylabel("cloud fraction (10\$^{-3}\$)")
xlim([0, 6])
tight_layout()
suptitle("sink rates for mesoscale experiments")
=#

ctl = ExpDict["control"]
TradeCuModel.plot_qv_qc_w(ctl.input.tot_sink, ctx.z, 
    ctl.output.acld, ctl.output.ztop, ctl.output.qc,
    ctl.output.F_cld, ctl.output.w, ctl.input.qm, ctl.input.qs)
# [ fig.savefig("control_qv_qc_w.$f") for f in ["png", "pdf", "svg", "eps"] ]