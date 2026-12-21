# TradeCuAnalysis.jl
# Plot housekeeping, diagnostic and plotting functions for TradeCuExperiments.
# Plain file (not a module): includet("TradeCuAnalysis.jl") from test_TradeCuExperiments.jl.
# Requires PythonPlot, PythonCall, Printf, Statistics, TradeCuModel and Experiment in scope.
# Keyword defaults (ctx, ExpDict, xx, PcpExpDict) refer to script globals at call time.

# ============================================================
# Plot housekeeping
# ============================================================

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

# ============================================================
# Diagnostics
# ============================================================

# quick count of valid fields
good(x) = !ismissing(x) && isfinite(x)
f0(x) = good(x) ? x : 0.0

slope(y,x) = cov(y, x) / var(x)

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
function dcld_itp_ztop(e,c; ctx=ctx)
    icb = searchsortedlast(ctx.z, ctx.zcb)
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

function cloud_ratio(c,e)
    ii = @. good(c.output.acld) & good(e.output.acld)
    sum(e.output.acld[ii]) / sum(c.output.acld[ii])
end

# Δq = qc - qm
dq_cld(e) = e.output.qc .- e.input.qm

# plotting experiment structure unpackers and calculators
unpack(v,e) = foldl(getfield, v; init=e)
multop(f, v, T...) = f.(broadcast(x->unpack(v,x), T)...)

"""
ensemble_sum(e, v::Symbol; ctx)  sum e.output.v[z,i] over cloud categories i,
weighting each category's top grid cell by the fraction of the cell below its
interpolated cloud top h_i: w = clamp((h_i - (z - dz/2))/dz, 0, 1).
Removes the staircase from truncating profiles at the grid cloud top, so ensemble
profiles (and ratios between experiments) vary smoothly as cloud tops shift.
"""
function ensemble_sum(e, v::Symbol; ctx=ctx)
    X = getfield(e.output, v)
    z, dz = ctx.z, ctx.dz
    s = zeros(length(z))
    for (i, h) in enumerate(e.output.ztop)
        good(h) || continue
        for k in eachindex(z)
            w = clamp((h - (z[k] - dz/2)) / dz, 0.0, 1.0)
            w == 0 && break # above the top cell
            s[k] += w * f0(X[k,i])
        end
    end
    s
end

"""
compare_x_experiments(ExpDict; ctx, names, parent="q&qs+7%", Lv=2.5e6)
Print, for each experiment in names: number of categories and of valid cloud tops,
highest cloud top, cloud-base precipitation (W m^-2) and total cloud fraction.
Then, for each experiment branched from parent, the categories that lose their
cloud top and the change in cloud top of the rest (min, median, max).
"""
function compare_x_experiments(ExpDict; ctx=ctx, names=["control", "q&qs+7%", "x+1%"],
        parent="q&qs+7%", Lv=2.5e6)
    icb = findfirst(ctx.z .>= ctx.zcb)
    println(@sprintf("%-10s %5s %6s %9s %12s %10s", "expt", "ncat", "ntops", "max ztop", "P_cb (W/m2)", "cloud frac"))
    for n in names
        e = ExpDict[n]
        h = filter(good, e.output.ztop)
        Pcb = -Lv * ctx.rho * sum(f0, e.output.G_pcp[icb,:])
        println(@sprintf("%-10s %5d %6d %9.1f %12.3f %10.4f",
            n, length(e.input.tot_sink), length(h), maximum(h), Pcb, totcld(e)))
    end
    hc = ExpDict[parent].output.ztop
    for n in setdiff(names, ["control", parent])
        he = ExpDict[n].output.ztop
        lost = findall(i -> good(hc[i]) && !good(he[i]), eachindex(hc))
        kept = findall(i -> good(hc[i]) && good(he[i]), eachindex(hc))
        dh = sort([he[i] - hc[i] for i in kept])
        println(@sprintf("%-10s lost %d categories (parent ztop %s m); Δztop min %.1f, median %.1f, max %.1f m",
            n, length(lost), isempty(lost) ? "-" : "$(round(Int, hc[lost[1]]))–$(round(Int, hc[lost[end]]))",
            dh[1], dh[end÷2], dh[end]))
    end
end

"sum flux over all categories" # just use G_cld
tot_i_flux(e, v=:F_cld) = sum(f0, getfield(e.output, v) .* pd(e.output.acld), dims=2)

function getx(i; xx=xx, PcpExpDict=PcpExpDict)
    PcpExpDict[@sprintf("x=%5.3f", xx[i])]
end
getxin(v::Symbol ,i; xx=xx, PcpExpDict=PcpExpDict) = getfield( getx(i; xx=xx, PcpExpDict=PcpExpDict).input , v )
getxout(v::Symbol,i; xx=xx, PcpExpDict=PcpExpDict) = getfield( getx(i; xx=xx, PcpExpDict=PcpExpDict).output, v )

# ============================================================
# Plotting
# ============================================================

"common moisture flux sum plot"
moisture_flux_sum(E::Experiment; ctx=ctx) = moisture_flux_sum([E::Experiment]; ctx=ctx)
function moisture_flux_sum(VE::Vector{Experiment}; ctx=ctx)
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
        plot( e.input.tot_sink*1e3, 1e3 * cumsum(f0.(acld .* F_cld)),
            label=str )
    end
    xlabel("moisture sink rate (km\$^{-1}\$)")
    ylabel("updraft flux\n(g/kg m/s)")
    gcf()
end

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

"plot effect of experiments on cloud fraction profiles"
function plot_cld_tot_profs(expmts; ExpDict=ExpDict, fig=gcf())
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

"pcolormesh q::Matrix for experiment e as function of ztop"
function plot_exp_var_ztop(e::Experiment, c::Experiment, q::Matrix, ctx=ctx; ncolor=10, ax=nothing, kwargs...)
    q = coalesce.(q, NaN)
    ax = isnothing(ax) ? gca() : ax
    eztop = coalesce.(e.output.ztop, NaN)
    cztop = coalesce.(c.output.ztop, NaN)
    ii = findall(x-> 500.0<=x<=3500.0, ctx.z)
    cii = findall(x-> !ismissing(x) && isfinite(x) && 500.0<=x<=3500.0, cztop)
    # x coordinate is cztop, so require valid control AND experiment cloud tops
    eii = intersect(cii, findall(x-> !ismissing(x) && isfinite(x) && 500.0<=x<=3500.0, eztop))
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

"""
plot_ensemble_flux_profiles(ExpDict, keys; ctx, zlim, pct_ztop, smooth, nsmooth, npass)
Vertical profiles of ensemble (summed over cloud categories) all-sky
convective mass flux M (top left), and total large-scale flux G_LS = G_cld + G_pcp,
cloud moisture flux G_cld (>0) and precipitation flux G_pcp (<0) on one wide panel (top right).
Bottom row: percent change of M, G_cld, G_pcp relative to the first experiment keys[1].
Lines start at cloud base; dashed below each experiment's lowest cloud top.

Experiments are named only by their ExpDict keys: keys selects and orders them, labels the
legend, and keys the options. pct_ztop (key => max height in m of its % change lines) and
smooth (keys whose % change lines get an nsmooth-point running mean, npass times) must use
ExpDict keys; an unknown key is an error.
"""
function plot_ensemble_flux_profiles(ExpDict::AbstractDict, keys::AbstractVector{<:AbstractString};
        ctx=ctx, zlim=[0.5, 3.5], Lv=2.5e6,
        pct_ztop=Dict("x+1%" => 2700.0), smooth=["x+1%"], nsmooth=5, npass=4)
    for k in [collect(keys); collect(Base.keys(pct_ztop)); collect(smooth)]
        k isa AbstractString || error("experiment keys must be strings, got $(repr(k)) (Set(\"ab\") is a set of characters; use [\"ab\"])")
        haskey(ExpDict, k) || error("unknown experiment key $(repr(k)); ExpDict keys: $(sort(collect(Base.keys(ExpDict))))")
    end
    VE = [ExpDict[k] for k in keys]
    fig = gcf(); fig.set_size_inches([10, 8]); fig.clf()
    # top: M (1 column), G_LS, G_cld, G_pcp (2 columns); bottom: ΔM, ΔG_cld, ΔG_pcp
    axM  = fig.add_subplot(2, 3, 1)
    axG  = fig.add_subplot(2, 3, (2, 3), sharey=axM)
    adM  = fig.add_subplot(2, 3, 4, sharey=axM)
    adG  = fig.add_subplot(2, 3, 5, sharey=axM)
    adP  = fig.add_subplot(2, 3, 6, sharey=axM)
    zkm = ctx.z/1e3
    # ensemble profiles: M (1e-3 m/s), Gcld and Gpcp (W m^-2; Gpcp negative downward)
    # summed with fractional weight in each category's top grid cell (ensemble_sum)
    profs(e) = ( 1e3*ensemble_sum(e, :M; ctx=ctx),
                 Lv*ctx.rho*ensemble_sum(e, :G_cld; ctx=ctx),
                 Lv*ctx.rho*ensemble_sum(e, :G_pcp; ctx=ctx) )
    pctchg(x, c) = [ci == 0 ? NaN : 100*(xi/ci - 1) for (xi, ci) in zip(x, c)]
    # nsmooth-point running mean over only the valid (ok, finite) points in each window
    function runmean(x, ok; h=nsmooth÷2)
        y = similar(x, float(eltype(x)))
        for i in eachindex(x)
            w = [x[j] for j in max(1, i-h):min(length(x), i+h) if ok[j] && isfinite(x[j])]
            y[i] = isempty(w) ? x[i] : sum(w)/length(w)
        end
        y
    end
    Mc, Gc, Pc = profs(VE[1])
    for (k, (key, e)) in enumerate(zip(keys, VE))
        M, Gcld, Gpcp = profs(e)
        GLS = Gcld .+ Gpcp # total eddy flux = large-scale flux
        ok = ctx.z .>= e.input.zcb # exclude below-cloud-base zeros from the smoothing window
        sm(x) = key in smooth ? foldl((y, _) -> runmean(y, ok), 1:npass; init=x) : x
        z1 = minimum(filter(good, e.output.ztop))
        lo = findall(e.input.zcb .<= ctx.z .<= z1)
        hi = findall(ctx.z .>= z1)
        color = "C$(k-1)"
        # plot a profile: dashed below the lowest cloud top (lo), solid above (hi)
        function prof(ax, x; lo=lo, hi=hi, label=nothing, kw...)
            ax.plot(x[lo], zkm[lo]; color=color, linestyle="--", kw...)
            ax.plot(x[hi], zkm[hi]; color=color, label=label, kw...)
        end
        prof(axM, M,    linewidth=1.5, label=key)
        prof(axG, GLS,  linewidth=0.8)
        prof(axG, Gcld, linewidth=1.5)
        prof(axG, Gpcp, linewidth=0.8)
        k == 1 && continue # no % change lines for the reference experiment
        zmaxpct = get(pct_ztop, key, Inf) # truncate % change lines above zmaxpct
        lop = filter(i -> ctx.z[i] <= zmaxpct, lo)
        hip = filter(i -> ctx.z[i] <= zmaxpct, hi)
        prof(adM, sm(pctchg(M, Mc)),    lo=lop, hi=hip, linewidth=1.5)
        prof(adG, sm(pctchg(Gcld, Gc)), lo=lop, hi=hip, linewidth=1.5)
        prof(adP, sm(pctchg(Gpcp, Pc)), lo=lop, hi=hip, linewidth=1.5)
    end
    axM.set_xlim(left=0)
    for ax in (axG, adM, adG, adP); ax.axvline(0, color="k", linewidth=0.5); end
    axM.set_xlabel("mass flux \$M\$ (10\$^{-3}\$ m/s)")
    axG.set_xlabel("\$\\rho L G \$ (W m\$^{-2}\$)")
    adM.set_xlabel("\$\\Delta M/M\$ (%)")
    adG.set_xlabel("\$\\Delta G_{cld}/G_{cld}\$ (%)")
    adP.set_xlabel("\$\\Delta G_{pcp}/G_{pcp}\$ (%)")
    axM.set_ylabel("height (km)")
    adM.set_ylabel("height (km)")
    axM.set_ylim(zlim)
    axM.legend(frameon=false, fontsize=12)
    adM.set_xlim(right=-4.0)
    axG.text(-25, 1.5, "precip")
    axG.text( 70, 1, "large scale")
    axG.text(130, 1, "cloud")
    for (lbl, ax) in zip("abcde", (axM, axG, adM, adG, adP))
        ax.text(0.02, 0.98, "$lbl", transform=ax.transAxes, va="top", ha="left", fontsize=14, fontweight="bold")
        ax.tick_params(labelsize=14)
    end
    fig.suptitle("ensemble fluxes")
    fig.tight_layout()
    fig
end

"""
power law on log-log plot
y = y0 * (x/x0)^p
"""
plotl(x, y0, p) = loglog(x, y0 * (x./x[1]).^p) 
plotlz(z, x0, p) = loglog(x0 * (z./z[1]).^p, z) 
