# environment and code loading header
# using Revise
# joinpath(homedir(), "projects/ATOMIC/trade-cu-model/src/julia") |> p-> ispath(p) && cd(p)
# # joinpath(homedir(), "Projects/ATOMIC/trade-cu-model/src/julia") |> p-> ispath(p) && cd(p)
# using Pkg; Pkg.activate(".") # may be superfluous if opening julia --project in local folder

includet("TradeCuModel.jl")

"Trade Cumulus Model Experiments Module"
module TradeCuExperiments

using ..TradeCuModel
using PythonPlot
using Printf
using Statistics
using NCDatasets
using VaporSat # dev ../../deps/VaporSat

export ExpDict # dictionary contains defined experiments
export init_context, define_experiments, define_experiment
export define_sink_experiments, define_pcp_experiments
export interp_sinkrate #, get_sinkrate
export interp_cloudtop_height
export integrate_experiment!
# temporarily export more to experiment in outside environment
export setup_experiments
export test_control_sink
export calc_ql
export new_area
export write_nc_model_run


"""
Load sounding and GOES data once and return initialized context.
The height grid is cut at zmax: cloud tops are searched only up to 5 km, and the
100 m margin keeps the top-edge effect of the moisture filter above 5 km.
Profile outputs are sized by length(ctx.z), so this sets their memory.
"""
function init_context(; zmax=5100.0)
    KelvinCelsius = 273.15 # K
    zi = 4.0e3             # m
    ztop = 4.0e3           # m
    zcb = 700.0            # m

    # tot_sink = range(7e-4, 5.7e-3, length=600)
    # exponentially spaced sink rates
    tot_sink = 7e-4 * exp.(range(0, stop=log(5e-3/7e-4), length=600))
    dsink = tot_sink[2] / tot_sink[1] # do not use!
    # dsink = tot_sink[2] - tot_sink[1] # do not use!

    z, tam, _, qm, pm = get_mean_soundings()
    kk = z .<= zmax
    z, tam, qm, pm = z[kk], tam[kk], qm[kk], pm[kk]
    qs = qsat.(pm, tam .- KelvinCelsius)
    tvm = virtual_temp.(tam, qm)
    dz = z[2] - z[1]

    rfv_nrm, rfv_acc, cth_bin = get_goes_cloud_data()
    rho = mean(filter(isfinite, calc_rho.(tvm, pm)[z .<= ztop]))
    rhoL = mean(filter(isfinite, calc_rhoL.(tvm, pm)[z .<= ztop]))

    return ModelContext(
        collect(z),
        collect(qm),
        collect(qs),
        vec(collect(cth_bin)),
        vec(collect(rfv_acc)),
        vec(collect(rfv_nrm)),
        dz,
        dsink,
        zcb,
        zi,
        ztop,
        rho,
        rhoL,
    )
end

"""
tot_sink = sink_for_tops(; ctx, x, qm, qs, zcb, qcb, dh=2.0, smin=7e-4, smax=5.3e-3, ndense=20_000)
Sink rates whose cloud tops are evenly spaced every dh (m), from the lowest top
(at smax) up to the highest top reached before clouds go deep or lose their
qt=qs crossing. Runs only the cloud model on a dense log-spaced trial grid, then
inverts ztop(sink). Returns tot_sink decreasing (ztop ascending), like the old grid.
"""
function sink_for_tops(; ctx::ModelContext, x, qm, qs, zcb, qcb,
        dh=2.0, smin=7e-4, smax=5.3e-3, ndense=20_000)
    z = ctx.z
    dz = z[2] - z[1]
    icb = findfirst(z .>= zcb)
    s = reverse(smin * exp.(range(0, stop=log(smax/smin), length=ndense))) # descending
    h = fill(NaN, ndense)
    for (k, ae) in enumerate(s)
        qt = q_total(dz*ae, x, qs, qm; i0=icb, qt0=qcb)
        qd = qt .- qs
        TradeCuModel.deep_cloud(max.(0, qd), z) && continue # deep clouds get no fluxes
        h[k] = coalesce(interp_cloudtop_height(z, reshape(qd, :, 1))[1], NaN)
    end
    # contiguous valid run from the largest sink rate up to the cap
    k1 = findfirst(isfinite, h)
    k2 = something(findnext(!isfinite, h, k1), ndense + 1) - 1
    hv, sv = h[k1:k2], s[k1:k2]
    @assert issorted(hv) "cloud top is not monotonic in sink rate on the dense grid"
    hgt = range(hv[1], hv[end]; step=dh)
    tot_sink = interpolate_ascending(hv, sv).(hgt)
    println("sink_for_tops: $(length(tot_sink)) categories, tops $(round(hv[1])) to $(round(hv[end])) m every $(dh) m")
    return tot_sink
end

"initialize parameters, grids, data for experiments"
function setup_experiments(; ctx::ModelContext, dh=2.0)
    #   parameters and initialization
    zi   = ctx.zi    # m  # inversion for tapering subsidence
    ztop = ctx.ztop  # m  # top of cloud model integration domain
    zcb  = ctx.zcb   # m
    divg = 1.4e-6    # 1/s
    # sfc_adv = 2.0e-8   # kg/kg /s; large-scale advective drying
    sfc_adv = 1.7e-8 # kg/kg /s; large-scale advective drying
    # x = 0.53
    x = 0.63 # parameter precipitation efficiency --> 22 W/m^2 precip.

    # ensemble of sink rates
    # reverse so that tot_sink decreases and ztop increases
    # tot_sink = reverse(range(6.3523e-4, 5.7e-3, length=600)) # min tuned for x=0.53 to get the highest possible cloud top
    # exponentially spaced sink rates
    # tot_sink = reverse( 7e-4 * exp.(range(0, stop=log(5e-3/7e-4), length=600)) )
    # tot_sink = reverse( 7e-4 * exp.(range(0, stop=log(5.3e-3/7e-4), length=600)) ) # tops 20-37 m apart near the cap
    # sink rates set below by sink_for_tops: control cloud tops evenly spaced every dh

    dsink = ctx.dsink
    # tot_sink = (1 .+tanh.(range(-8*pi, 0, length=600))) .* (5e-3 - 1e-4) .+ 1e-4
    # tot_sink = range(6.1716e-4, 5.8e-3, length=600) # min tuned for x=0.53 to get the highest possible cloud top

    z = ctx.z
    qm = filt_rfv(ctx.qm)
    qs = filt_rfv(ctx.qs)
    dz = ctx.dz
    # icb = findfirst(z .>= zcb) # cloud base index

    cth_bin = ctx.cth_bin # preliminary context gets clobbered in some experiments
    # filter cloud fraction data
    rfv_acc = filt_rfv(ctx.rfv_acc; zerotop=true) # set top cloud fraction to 0
    rfv_nrm = filt_rfv(ctx.rfv_nrm)

    #size(rfv_nrm), size(cth_bin) # (351,1)

    rho  = ctx.rho
    rhoL = ctx.rhoL # 2.41e6 J/m^3
    qcb = qs[findfirst(z .>= zcb)] # kg/kg; cloud base specific humidity
    tot_sink = sink_for_tops(; ctx=ctx, x=x, qm=qm, qs=qs, zcb=zcb, qcb=qcb, dh=dh)
    ns = length(tot_sink)
    nz = length(z)
    return ( qm, qs, zcb, qcb, x, divg, sfc_adv,
        tot_sink, cth_bin, rfv_acc, rfv_nrm, rho, rhoL, ns, nz )
end

allocate_output(nz,ns) = ModelOutput( 
    Matrix{Union{Missing, Float64}}(missing, nz,ns), Matrix{Union{Missing, Float64}}(missing, nz,ns),
    Vector{Union{Missing, Float64}}(missing,    ns), Vector{Union{Missing, Float64}}(missing,    ns), 
    Matrix{Union{Missing, Float64}}(missing, nz,ns), Matrix{Union{Missing, Float64}}(missing, nz,ns),
    Matrix{Union{Missing, Float64}}(missing, nz,ns), Matrix{Union{Missing, Float64}}(missing, nz,ns),
    Matrix{Union{Missing, Float64}}(missing, nz,ns) )

"define_experiment(...) initializes an experiment input from keywords and empty output"
function define_experiment(; name, description, 
    qm, qs, zcb, qcb, x, divg, sfc_adv, tot_sink, cth_bin, rfv_acc, rfv_nrm,
    control=true, a_i_control=nothing, M_i_control=nothing)
    Experiment( name, description,
        ModelInput(qm, qs, zcb, qcb, x, divg, sfc_adv, tot_sink, cth_bin, rfv_acc, rfv_nrm, control, a_i_control, M_i_control),
        allocate_output(length(qm),length(tot_sink)) )
end
"copies the specified experiment inputs and allows for modifying the parameters by keyword"
function define_experiment(c::Experiment; name=c.name, description=c.description, 
    qm=c.input.qm, qs=c.input.qs, zcb=c.input.zcb, qcb=c.input.qcb, 
    x=c.input.x, divg=c.input.divg, sfc_adv=c.input.sfc_adv, tot_sink=c.input.tot_sink, 
    cth_bin=c.input.cth_bin, rfv_acc=c.input.cth_acc, rfv_nrm=c.input.cth_nrm,
    control=c.input.control, a_i_control=c.input.a_i_control, M_i_control=c.input.M_i_control)
    Experiment( name, description,
        ModelInput(qm, qs, zcb, qcb, x, divg, sfc_adv, tot_sink, cth_bin, rfv_acc, rfv_nrm, control, a_i_control, M_i_control),
        allocate_output(length(qm),length(tot_sink)) )
end

# functions to modify RH for experiments
"add absolute delta RH, and linearly taper delta RH to zero at zoff"
rh(e) = ExpDict[e].input.qm ./ ExpDict[e].input.qs
function plot_lclRH_experiments(ctx, ExpDict)
    clf()
    plot(rh("lclRH+0.003").-rh("control"), ctx.z/1e3, label="lclRH+0.003")
    plot(rh("lclRH+0.006").-rh("control"), ctx.z/1e3, label="lclRH+0.006")
    xlim([-5e-5, 0.014]); ylim([0, 1.5])
    title("experiment - control")
    legend(frameon=false, loc="upper right")
    xlabel("RH change"); ylabel("height (km)")
    # [ savefig("lclRH_experiments.$(fmt)") for fmt in ["png", "svg", "pdf"] ]
end

# tradeCuModelDataFile = "/Users/deszoeks/Projects/ATOMIC/trade-cu-model/data/tradeCu_clouds_flux_xp53_cb700.nc"

"write_nc_model_run(...) writes the model run data to a NetCDF file"
function write_nc_model_run(tradeCuModelDataFile, 
    z, ztop, tot_sink, F_cld, F_pcp, G_cld, G_pcp,
    w, M, acld, qc, qm, qs)
    ntp = 500
    poot(A) = ((coalesce.(A, NaN))) # makes NetCDF compliant

    # do block auto closes file
    NCDataset( tradeCuModelDataFile, "a", format=:netcdf4 ) do df
        # coordinates
        df[:height][:] = z[1:ntp]
        df[:total_sink_rate][1:length(tot_sink)] = tot_sink[:]

        # dependent variables
        df[:cloud_top_height][:] = ztop[:]

        df[:flux_incloud_cloud][:,:] = poot(F_cld[1:ntp,:])
        df[:flux_incloud_eddy][:,:] = poot((F_cld .+ F_pcp)[1:ntp,:]) # F2z[h_i]
        sync(df)
        df[:flux_incloud_precip][:,:] = poot(F_pcp[1:ntp,:])
        
        println("size(G_cld) = ", size(G_cld))

        df[:flux_allsky_cloud][:,:] = poot(G_cld[1:ntp,:])
        df[:flux_allsky_eddy][:,:] = poot((G_cld .+ G_pcp)[1:ntp,:])
        sync(df)
        df[:flux_allsky_precip][:,:] = poot(G_pcp[1:ntp,:])
        df[:vert_vel][:,:]   = poot(w[1:ntp,:])
        sync(df)
        df[:mass_flux][:,:] = poot(M[1:ntp,:])
        df[:cloud_fraction][:] = acld[:]
        sync(df)

        df[:q_total_cloud][:,:] = poot(qc[1:ntp,:])
        df[:q_env][:] = (qm[1:ntp])
        df[:q_sat_env][:] = (qs[1:ntp])

        return nothing
    end
end
function write_nc_model_run( tradeCuModelDataFile, ctx::ModelContext, expmt::Experiment )

    write_nc_model_run( tradeCuModelDataFile, 
    ctx.z, expmt.output.ztop, expmt.input.tot_sink, 
    expmt.output.F_cld, expmt.output.F_pcp, 
    expmt.output.G_cld, expmt.output.G_pcp,
    expmt.output.w, expmt.output.M, expmt.output.acld, 
    expmt.output.qc, expmt.input.qm, expmt.input.qs )
end

"initialize experiments with input parameters and empty output structures"
function define_experiments(; ctx::ModelContext)

    ( qm, qs, zcb, qcb, x, divg, sfc_adv,
      tot_sink, cth_bin, rfv_acc, rfv_nrm, 
      rho, rhoL, ns, nz ) = setup_experiments(ctx=ctx)
      
    icb = findfirst(ctx.z .>= zcb) # cloud base index

    # filter rfv_acc and rfv_nrm
    n = 3 # number of times to apply moving average filter  
    m = 5 # moving average window size
    mp =  m÷2 * n
    idx = clamp.(1-mp:lastindex(rfv_nrm)+mp, 1,lastindex(rfv_nrm)) # pad ends
    flt(x) = recurse(x->moving_average(x, m, good), x, n) # nx moving average filter

    # initialize experiment input and output structures
    control = define_experiment(; name="control", description="Control",
        qm=qm, qs=qs, zcb=zcb, qcb=qcb, x=x, divg=divg, sfc_adv=sfc_adv, tot_sink=tot_sink, 
        cth_bin=cth_bin, rfv_acc=rfv_acc, rfv_nrm=rfv_nrm, 
        control=true, a_i_control=nothing, M_i_control=nothing )

    # integrate control to pass control a_i, M_i to experiments
    integrate_experiment!(control, ctx=ctx)
    # control a_i and M_i will scale a for experiments
    a_i_control = control.output.acld # cloud area fraction for each cloud top height bin
    M_i_control = control.output.M # mass flux for each cloud top height bin

    subsminus5pct = define_experiment(control; name="advection-5%", 
        description="LS subsidence and advective drying -5%",
        divg=divg*0.95, sfc_adv=0.95*sfc_adv,
        control=false, a_i_control=a_i_control, M_i_control=M_i_control )

    qsplus7pct = define_experiment(subsminus5pct; name="qs+7%", 
        description="qs+7%, LS advection-5% LOW RH!",
        qs=qs*1.07, qcb=qcb*1.07 )

    qplus7pct = define_experiment(qsplus7pct; name="q&qs+7%", 
        description="q and qs +7%, advection-5%, RH=control",
        qm=qm*1.07, sfc_adv=1.07*0.95*sfc_adv ) # advective drying scales with q like -w dq/dz
    
    # modify RH in subcloud and cloud base
    modifysfcRH(h, z; zoff=2*zcb, sfcfac=0.05) = h + sfcfac*(1-h) * clamp((zoff-z)/zoff, 0,1)

    lclRHplusp003 = define_experiment( qplus7pct; name="lclRH+0.003", 
        description="LCL RH+0.003, q&qs+7%, advection-5%",
        qm=modifysfcRH.(qm./qs, ctx.z, zoff=2*zcb) .* qs*1.07 )

    modifylclRH(h, z; zcb=zcb, zoff=2*zcb, sfcfac=0.05) = h + sfcfac*(1-h) * clamp((zoff-z)/(zoff-zcb), 0,1)

    lclRHplusp006 = define_experiment( qplus7pct; name="lclRH+0.006", 
        description="LCL RH+0.006, q&qs+7%, advection-5%",
        qm=modifylclRH.(qm./qs, ctx.z, zcb=zcb, zoff=2*zcb) .* qs*1.07 )
    
    # sink rate branch from control: augment and diminish the total moisture sink rate

    sinkp5 = define_experiment( control; name="sink+5%", 
        description="sink rate +5%",
        tot_sink=1.05*tot_sink, # cloud top height depends only on cloud model
        control=false, a_i_control=a_i_control, M_i_control=M_i_control ) # set initial a,M to control
        # control=true ) # redistributes a_i and M_i to match G(z)

    sinkm5 = define_experiment( control; name="sink-5%", 
        description="sink rate -5%",
        tot_sink=0.95*tot_sink,
        control=false, a_i_control=a_i_control, M_i_control=M_i_control ) # set initial a,M to control
        # control=true ) # redistributes a_i and M_i to match G(z)

    # # "DIM" is exactly as "sfc(1-RH)-5%" above
    # DIM = define_experiment( cRHminus5pct; name="DIM", 
    #     description="Descent Inhibited Moisture Flux; sfc(1-RH)-5%, q&qs+7%, advection-5%" )
    # consider all these experiments DIM experiments

    # experiment dictionary for looping, and defining short names
    ExpDict = Dict(
        "control" => control,
        "advection-5%" => subsminus5pct,
        "qs+7%" => qsplus7pct,
        "q&qs+7%" => qplus7pct,
        "lclRH+0.003" => lclRHplusp003,
        "lclRH+0.006" => lclRHplusp006,
        "sink+5%" => sinkp5,
        "sink-5%" => sinkm5
    )
end

# use define_experiment to define a new experiment exactly like the control, but with a new sink rate array sinkz

#= cloud_i_area not used
# ctx.rfv_acc is unfiltered!
"gets GOES area for nearest cloud top height"
function cloud_i_area( ctx::ModelContext; cth_bin=ctx.cth_bin, rfv_acc=ctx.rfv_acc )
    z=ctx.z
    nz = length(ctx.z)
    # align z grid with fractions
    offset = findfirst(x-> abs(x-cth_bin[1]) < 1.0, z) - 1 # offset for 10 m bins
    a_i = zeros(nz)
    # cloud with qc=0 at h_i diverges below between h_(i-1) and h_i
    a_i[offset+1 .+ eachindex(rfv_acc[1:end-1])] .= -diff(rfv_acc)
    return a_i
end
"gets GOES area for nearest cloud top height"
function cloud_i_area( exp::Experiment; ctx::ModelContext, 
    cth_bin=exp.input.cth_bin, # experiment cloud top height supersedes context
    cth_acc=exp.input.cth_acc )

    z=ctx.z
    nz = length(ctx.z)
    # align z grid with fractions
    offset = findfirst(x-> abs(x-cth_bin[1]) < 1.0, z) - 1 # offset for 10 m bins
    a_i = zeros(nz)
    # cloud with qc=0 at h_i diverges below between h_(i-1) and h_i
    a_i[offset+1 .+ eachindex(cth_acc[1:end-1])] .= -diff(cth_acc)
    return a_i
end
=#

# Use calc_Ftot(...) directly for flux diagnostics.

# The in-cloud moisture flux F_i (due to cloud updraft + precipitation) for cloud i with area fraction a_i is constant from cloud base to cloud top height h_i. The all-sky eddy flux is G = sum{F_i a_i}. The total cloud area is a = sum{a_i}. The updraft flux for cloud i is Fcld_i = M_i (\Delta q)_i. The mass flux is M_i = w_i a_i. The total moisture flux F_i = Fcld_i + Fp_i is the sum of the updraft (positive, upward) and precipitation (negative, downward) fluxes. We have the all sky flux from large-scale balance; partition it to the total eddy flux F_i according to a_i of each cloud top height h_i, then decompose to M_i and w_i. 
# refine the sink rate and cloud top height interpolation

"binear interpolation of y(x) between (x1,y1) and (x2,y2)"
bilinear(x1,x2, y1,y2, x) = ( x2 == x1 ? y1 : y1 + (y2-y1) * (x-x1) / (x2-x1) )

# functions for computing new cloud area a_i for a new experiment 
# assuming the w_i are constant.
"normz(ztop) normalized z coordinate between zcb and ztop"
normz(z, ztop, zcb) = (z - zcb) / (ztop - zcb)

function stretch_to_new_ztop( oldQ::Vector, oldztop::Number, newztop::Number, ctx::ModelContext )
    z = ctx.z
    zcb = ctx.zcb
    newQ = fill(NaN, size(z))
    good(x) = !ismissing(x) && isfinite(x)
    if !ismissing(oldztop) && isfinite(oldztop) && !ismissing(newztop) && isfinite(newztop)
        Q = coalesce.(oldQ, NaN)
        ii = good.(oldQ)
        jj = zcb .<= z .<= newztop # interpolate at z between cloud base and NEW cloud top height
        newQ[jj] = interpolate_ascending( normz.(z, oldztop, zcb)[ii], Q[ii] ).(normz.(z[jj], newztop, zcb))
    end
    return newQ
end

"""
new_area(M::Vector, ztop::Union{Missing,Float64}, w_old, ztop_old, ctx)
    new experiment cloud area, assuming stretching invariant w_old
"""
function new_area(M::Vector, ztop::Union{Missing,Float64}, w_old, ztop_old, ctx)
    # new cloud area fraction for new ztop, given mass flux and old velocity
    M ./ stretch_to_new_ztop( w_old, ztop_old, ztop, ctx )
end
"""
new_area(expt::Experiment, ctl::Experiment)
    compute the cloud area for a new experiment expt mass flux and cloud top height
    given the old experiment ctl w and ztop.
"""
function new_area(expt::Experiment, ctl::Experiment, ctx::ModelContext)
    z = ctx.z
    zcb = ctx.zcb
    ztop    = expt.output.ztop
    ztop_old = ctl.output.ztop
    a_i_new = fill(NaN, size(expt.output.M))
    for i in eachindex(ztop)
        if !ismissing(ztop[i]) && isfinite(ztop[i]) && !ismissing(ztop_old[i]) && isfinite(ztop_old[i])
            @assert ztop[i] > zcb
            tmp = new_area( expt.output.M[:,i], ztop[i], ctl.output.w[:,i], ztop_old[i], ctx )
            a_i_new[:,i] = coalesce.(tmp, NaN)
        end
    end
    return a_i_new
end

# other potentially helpful functions for computing cloud properties

calc_ql(exp) = @. max(0, exp.output.qc - exp.input.qs)

"average cloud properties s[zt] in cloud top height bins zbin[inbin-1] < zt <= zbin[inbin]"
function meanbin_scalar!(a::Vector, c::Vector, s::Vector, zt::Vector, zbin::Vector)
    eachindex(zt)[ findfirst( zt.>=700.0 ):end ]
    for i in eachindex(zt)
        # find the bin index for cloud top height zbin[inbin-1] < zt <= zbin[inbin]
        inbin = searchsortedfirst( zbin, zt[i] )
        if !isempty(inbin) && inbin <= length(a)
            a[inbin] += s[i]
            c[inbin] += 1
        end
    end
    return a ./ c # return the mean
end
function meanbin_scalar(s,zt, zbin)
    a = zeros(length(zbin))
    c = zeros(length(zbin))
    meanbin_scalar!(a,c, s,zt, zbin)
    return a
end

"average cloud properties s[:,zt] in cloud top height bins zbin[inbin-1] < zt <= zbin[inbin]"
function meanbin_vec!(a::Matrix, c::Matrix, s::Matrix, zt::Vector, zbin::Vector)
    eachindex(zt)[ findfirst( zt.>=700.0 ):end ]
    for i in eachindex(zt)
        # find the bin index for cloud top height zbin[inbin-1] < zt <= zbin[inbin]
        inbin = searchsortedfirst( zbin, zt[i] )
        if !isempty(inbin) && inbin <= length(a)
            a[:,inbin] .+= s[:,i]
            c[:,inbin] .+= 1
        end
    end
    return a ./ c # return the mean
end
function meanbin_vec(s,zt, zbin)
    a = zeros(size(s,1), length(zbin))
    c = zeros(size(s,1), length(zbin))
    meanbin_vec!(a,c, s,zt, zbin)
    return a
end

# EXPERIMENT TESTS
"""
test the sink rate setting experiment.
"""
function test_control_sink()
    # run all the experiments and fill the output structures
    ctx = init_context()
    ExpDict = define_experiments(ctx=ctx)
    for exp in values(ExpDict) # run all the defined experiments
        println(exp.name)
        integrate_experiment!(exp, ctx=ctx)
    end

    # experiment hierarchy
    keyorder = [
    "control", 
    "advection-5%",
    "qs+7%",
    "q&qs+7%",
    "sfc(1-RH)-5%",
    "lcl(1-RH)-5%" ]
  
    # get sink rate as a function of cloud top height from control
    # one sink rate per gridded cloud top height
    sinkz_full = interp_sinkrate( ExpDict["control"]; ctx=ctx ) # nz-length, extrapolates!
    ii_cld = findall(700 .≤ ctx.z .≤ 4000)  # 331 elements matching GOES CTH range
    sinkz = sinkz_full[ii_cld]              # sink rates for cloud tops at 700–4000 m

    # copy the control experiment and modify the sink rate array to create new experiments
    control = ExpDict["control"]
    controlsink = define_experiment(control; tot_sink=sinkz,
        name="control-sink", description="control sink rate experiment")
    # controlsink = define_control_sink_experiment(ctx=ctx, sinkz=sinkz,
    #     name="control-sink", description="control sink rate experiment",
    #     control=true, a_i_control=nothing, M_i_control=nothing)
    integrate_experiment!(controlsink, ctx=ctx)
    a_i_control = controlsink.output.acld # sized for 331 sink rate bins
    M_i_control = controlsink.output.M
    
    sinkm5 = define_experiment(controlsink; tot_sink=0.95*sinkz,
        name="control-sink-5%", description="control sink rate experiment -5%",
        control=false, a_i_control=a_i_control, M_i_control=M_i_control)
    sinkp5 = define_experiment(controlsink; tot_sink=1.05*sinkz,
        name="control-sink+5%", description="control sink rate experiment +5%",
        control=false, a_i_control=a_i_control, M_i_control=M_i_control)
    integrate_experiment!(sinkm5,      ctx=ctx)
    integrate_experiment!(sinkp5,      ctx=ctx)
    # append the controlsink experiments to the dictionary
    for exp in [controlsink, sinkm5, sinkp5]
        push!(ExpDict, exp.name => exp)
    end

    # experiment hierarchy
    keyorder = [
    "control", 
    "advection-5%",
    "qs+7%",
    "q&qs+7%",
    "sfc(1-RH)-5%",
    "lcl(1-RH)-5%",
    "control-sink",
    "control-sink-5%",
    "control-sink+5%" ]

    # The clouds don't depend on the fluxes at all.
    # Another way to experiment is to keep the control distribution of
    # sink rates, and recompute the clouds

    # So we can integrate the clouds separately,
    # find the sink rates that give clouds of each height,
    # assign fractions to these from the obseved 
    # cloud top height and 
    # partition the large-scale moisture flux to the cloud flux.
    # Then finally calculate the cloud fluxes, mass fluxes, and velocities.
    return ctx, ExpDict, controlsink, sinkm5, sinkp5, keyorder
end

"initialize experiments with input parameters and empty output structures"
function define_sink_experiments(; ctx, control)

    ( qm, qs, zcb, qcb, x, divg, sfc_adv,
      tot_sink, cth_bin, rfv_acc, rfv_nrm, 
      rho, rhoL, ns, nz ) = setup_experiments(ctx=ctx)
      
    icb = findfirst(ctx.z .>= zcb) # cloud base index

    # filter rfv_acc and rfv_nrm
    n = 3 # number of times to apply moving average filter  
    m = 5 # moving average window size
    mp =  m÷2 * n
    idx = clamp.(1-mp:lastindex(rfv_nrm)+mp, 1,lastindex(rfv_nrm)) # pad ends
    flt(x) = recurse(x->moving_average(x, m, good), x, n) # nx moving average filter

    # control a_i and M_i will scale a for experiments
    a_i_control = control.output.acld # cloud area fraction for each cloud top height bin
    M_i_control = control.output.M # mass flux for each cloud top height bin
    
    # sink rate experiments
    SinkExpDict = Dict{String, Experiment}()
    for p in -0.1:0.01:0.1
        str = @sprintf("%+d", p*100)
        expmt = define_experiment( control; name="sink$(str)%",
            description="sink rate $(str)%",
            tot_sink=(1+p)*tot_sink, # cloud top height depends only on cloud model
            control=false, a_i_control=a_i_control, M_i_control=M_i_control ) # set initial a,M to control
        integrate_experiment!(expmt, ctx=ctx)
        push!(SinkExpDict, expmt.name => expmt)
    end

    return SinkExpDict
end

"""
returns a Dict of integrated sink rate experiments
  x=0 has no precipitation
  x=1 has no entrainment
"""
function define_pcp_experiments(; ctx, control, xx)
    # control a_i and M_i scale experiments' a
    a_i_control = control.output.acld # cloud area fraction for each cloud top height bin
    M_i_control = control.output.M # mass flux for each cloud top height bin
    
    # define, integrate sink rate experiments and put in dict
    PcpExpDict = Dict{String, Experiment}()
    for x in xx
        str = @sprintf("x=%5.3f", x)
        expmt = define_experiment( control; name=str,
            description=@sprintf("precip efficiency x=%4.2f", x),
            x=x,
            control=false, a_i_control=a_i_control, M_i_control=M_i_control ) # set initial a,M to control
        integrate_experiment!(expmt, ctx=ctx)
        push!(PcpExpDict, expmt.name => expmt)
    end

    return PcpExpDict, xx
end

end # module TradeCuExperiments
