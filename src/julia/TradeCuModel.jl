module TradeCuModel

# load modules
using Revise # does using Revise first allow for revising code in ATOMIC_GOES???
using Pkg
# joinpath(homedir(), "projects/ATOMIC/trade-cu-model/src/julia") |> p-> ispath(p) && cd(p)
# joinpath(homedir(), "Projects/ATOMIC/trade-cu-model/src/julia") |> p-> ispath(p) && cd(p)
# Pkg.activate(".")

using Printf
using Dates
using NCDatasets
using JLD2

using Statistics
using Interpolations
using LinearAlgebra

# using PyPlot -> not thread safe in IJulia with Julia 1.12.4+
using PythonPlot

using VaporSat # dev ../../deps/VaporSat

# exported functions
export similarmissing, n2m, nisf2m
export mid, m2z, anom, runningmean, recursef, upsample1, upsample, ξ
export ModelInput, ModelOutput, ModelContext, Experiment # types for experiment data
export ddz, q_total, cloudflux!
export precipflux_down!, precipflux_down, precipflux_down_sfc
# export cloudflux_1x # deprecated calculation path
# export calcF2
export calc_G_allsky, calc_rho, calc_rhoL, Lv, LvK
export cloudflux_allsky
export integrate_experiment!
export updraft_w_dq
# export dadsinkrate  # deprecated
export find_contour!, interpolate_ascending, interpolate_descending
export interp_sinkrate, interp_cloudtop_height
export tmean, tstd
export get_sounding_dataset, get_mean_soundings, get_goes_cloud_data
export filt_rfv
export virtual_temp, calc_rho, calc_rhoL, Lv, LvK
# export largescale_drying

# utility functions; extend matplotlib

if @isdefined(PythonPlot)
    using PythonCall
    "Recast julia Arrays with missing as python masked arrays."
    function PythonCall.Py(a::Array{Union{T,Missing},N}) where {T<:Number,N}
        np = PythonCall.pyimport("numpy")
        np.ma.masked_invalid(np.array(replace(a, missing => NaN)))
    end

    "close plots with close(\"all\")"
    close(s::String) = PythonCall.pyimport("matplotlib.pyplot").close(s)
elseif @isdefined(PyPlot)
    using PyCall
    using PyCall: PyObject
    # allow for plotting with missing values
    function PyCall.PyObject(a::Array{Union{T,Missing},N}) where {T,N}
        numpy_ma = PyCall.pyimport("numpy").ma
        pycall(numpy_ma.array, Any, coalesce.(a,zero(T)), mask=ismissing.(a))
    end
end

"convert arrays with missings to masked python float64 arrays"
# msk(y) = ma.masked_invalid(np.array(replace(y, missing => NaN), dtype="float64"))


"plotf(f, x, args...)  function plot wrapper"
plotf(f, x, args...) = plot(f.(x), x, args...)

pd = permutedims

"midpoint averager"
mid(x) = 0.5*(x[1:end-1].+x[2:end]) # doesn't work for Int16

"missing to zero"
# m2z(x) = ismissing(x) ? 0 : x
m2z(x) = replace(x, missing=>0)

# statistics fcns
"anomaly"
anom(r, kwargs...) = r .- mean(r, kwargs...)

"runningmean(x, n=7, f=isfinite) n-point running mean points satisfying f(x)==true"
function runningmean(x, n=7, f=isfinite)
    notf2zero(x) = f(x) ? x : 0
    cs = cumsum(notf2zero.(x))
    ct = cumsum(f.(x))
    (cs[n+1:end] .- cs[1:end-n]) ./ (ct[n+1:end] .- ct[1:end-n])
end

recurse(f, x, n) = n>0 ? f(recurse(f, x, n-1)) : x
"abstractly composes f n times; recursef(f,3) = f∘f∘f = x->f(f(f(x))), without evaluating"
# recursef(f,n) = reduce(∘, ntuple(_ -> f, n)) # doesn't evaluate to a value nicely

"declare arrays with elements of Union{Missing,T} unions"
similarmissing(s::Tuple, T::Type=Float64) = Array{Union{Missing, T}}(missing, s)
similarmissing(A::Array) = similarmissing(size(A), eltype(A))

"moving_average(A, m) m-point moving average of A"
function moving_average(A::AbstractArray, m::Union{Int,Vector{Int},Tuple{Int}}, cond=x->true)
    out = similar(A)
    R = CartesianIndices(A)
    Ifirst, Ilast = first(R), last(R)
    I1 = CartesianIndex(Tuple(m.÷2) .* Tuple(oneunit(Ifirst))) # index 1/2 window
    for I in R
        n, s = 0, zero(eltype(out))
        for J in max(Ifirst, I-I1):min(Ilast, I+I1)
            if cond(A[J]) # add condition, e.g. isfinite
                s += A[J]
                n += 1
            end
        end
        out[I] = s/n
    end
    return out
end

# means and helper functions

n2m(x) = isnan(x) ? missing : x
skipnan(x) = skipmissing(n2m.(x))

"replace nonmissing nonfinite by missing"
nisf2m(x) = !ismissing(x) && isfinite(x) ? x : missing
# usem e.g., mean( skipmissing(nisf2m.(x)) )

"upsample by factor n, between 2 points"
upsample1(x0, x1; n=10, a=(0:n)/n) = x0*(1-a) + x1*a

"upsample X by factor n, between points of vector x."
function upsample(x; n=10, a=(0:n)/n)
    X = zeros((length(x)-1)*n + 1)
    for i in eachindex( x[1:end-1] )
        X[n*(i-1)+1 .+ (0:n)] .= x[i]*(1 .- a) + x[i+1]*a
    end
    X
end

"\\xi(x) wrapper for upsampling linearly in log space"
ξ(x) = exp.(upsample(log.(x)))

"vertical derivative"
ddz(q,z) = diff(q) ./ diff(z)

# functions for thermodynamics

# using .VaporSat -> dev ../../deps/VaporSat
# VaporSat exports dqsdT, qsat
# here we overload some unexported methods in VaporSat

# thermodynamic constants
Rd=287.04 # J/K/kg Bolton
Cp=1005.7 # J/K/kg Bolton
Rv=461.5 # Bolton
# specific heats of vapor and liquid
Cpv=1870 # Bolton
Cw=4190  # Bolton
gravity=9.8 #
KelvinCelsius=273.15 # K

# Lv(T) = 2.501e6 + (Cpv-Cw) * T # Celsius
"Lv(T) [J/kg] Latent heat of vaporization of water as a function of temperature [K]."
Lv(T) = 2.501e6 + (Cpv-Cw) * (T)
LvK(T) = Lv(T-KelvinCelsius)

"""
qv(p/ev) = Rd / (Rv * (p/ev + (Cp/Rv-1)))
specific humidity [kg/kg]
"""
qv(poev) = Rd / (Rv * (poev + (Cp/Rv-1.)))
qv(p,ev) = qv(p/ev)

"vapor pressure in units of p, qv unitless"
ev(p, qv) = p*qv / (Rd/Rv + qv)

"""
esat(T,p) [hPa] computes saturation vapor pressure based on Wexler's formula,
with enhancement factor for moist air rather than water vapor.
The enhancement factor requires a pressure.
T [degrees C], p [hPa] (note the reversed input order), es [hPa]
From A. L. Buck 1981: JAM, 20, 1527-1532.
SPdeS 7 July 2004
"""
esat(T, p) = 6.1121*(1.0007 + 3.46e-8*p)*exp((17.502*T)/(240.97 + T))
#              hPa

# use method from VaporSat qsat(p[Pa], T[C])
# note order of arguments and units
# "qsat(T[C], p[hPa])"
# qsat(T, p) = qv(p/esat(T, p))

"specific humidity q [unitless] from mixing ratio w [unitless]"
q_from_w(w) = w/(1+w)

"""
Tlcl(T[K], ev[Pa])
Temperature at the LCL [K]. From Bolton, 1980, MWR, 108, 1046-1053.
"""
Tlcl(T, ev) = 2840. / (3.5*log(T) - log( 0.01*ev ) - 4.805) + 55.

# adiabatic lapse rate
lapse_ad = gravity/Cp

"moist adiabatic lapse rate p[Pa], T[K]"
lapse_moist(T,p) = lapse_ad * (1 + LvK(T)*qsat(p,T-KelvinCelsius)/(Rd*T)) / (1 + Lv(T)^2*Rd/Rv*qsat(p,T-KelvinCelsius)/(Rd*Cp*T*T))

"parcel process adiabatic change in saturation vapor pressure, p[Pa], T[K]"
dqsatdz_moistad(p,T) = dqsdT(p,T-KelvinCelsius) * -lapse_moist(T,p) # negative
# Tolerate small inconsistencies between dqsdT (Bolton) 
# and lapse_moist (Rogers and Yau) methods.

"density temperature for liquid water loading (exact, or take default approximation)"
liqldfac(ql; rhoa_o_rhoL=0.001) = 1 - (1 - rhoa_o_rhoL) * ql
Tliqld(Tv, ql; p=1e5, rhoa=p/(Rd*Tv)) = Tv * liqldfac(ql; rhoa_o_rhoL=rhoa/1000.0)

"compute density p/(Rd*T*(1+0.608*q))"
calc_rho( T, p=101000.0, q=0.0) = p/(Rd*T*(1+0.608*q)) # kg/m^3
"compute density times latent heat of vaporization p/(Rd*T*(1+0.608*q)) * Lv(T)"
calc_rhoL(T, p=101000.0, q=0.0) = calc_rho(T, p, q) * LvK(T)
# Tmean = mean(skipnan(tmean(:ta)[ds[:alt].<=ztop])) # 286.6K = mean Cu layer temperature
# pmean = mean(skipnan(tmean(:p)[ds[:alt].<=ztop]))
# rhoL = calc_rhoL(Tmean, pmean)

# functions compute clouds, moisture and mass flux
# from q, qs sounding, cloud fraction, 
# Tmean, pmean

"virtual temperature, K"
virtual_temp(t,q) = t * (1 + 0.608*q)

# functions for getting sounding data
function get_sounding_dataset(; datapath="../../data/radiosonde/level2")
    ncfile = filter( x->startswith(x,"EUREC4A_RonBrown") && endswith(x,"Vaisala-RS_L2_v3.0.0.nc"), 
        readdir(datapath) )
    ds = NCDataset( joinpath(datapath, ncfile[1]) )
end

"average all sounding times. preserve levels"
# function tmean(var, ds=get_sounding_dataset())
#     [mean(skipmissing(ds[var][i,:])) for i in axes(ds[var][:,:],1)]
# end

tmean(var::Symbol, ds=get_sounding_dataset()) = tmean(ds[var][:,:])
tmean(var::String, ds=get_sounding_dataset()) = tmean(ds[var][:,:])
tstd(var::Symbol, ds=get_sounding_dataset()) = tstd(ds[var][:,:])
tstd(var::String, ds=get_sounding_dataset()) = tstd(ds[var][:,:])

function tmean(data::AbstractArray)
    # Preallocate the result matrix with the correct element type excluding Missing
    T = nonmissingtype(eltype(data)) 
    rows = size(data, 1)
    result = Vector{T}(undef, rows)
    
    # Loop over rows efficiently using @view
    @inbounds for i in 1:rows
        result[i] = mean(skipmissing(@view data[i, :]))
    end
    return result
end

function tstd(data::AbstractArray)
    # Preallocate the result matrix with the correct element type excluding Missing
    T = nonmissingtype(eltype(data)) 
    rows = size(data, 1)
    result = Vector{T}(undef, rows)
    
    # Loop over rows efficiently using @view
    @inbounds for i in 1:rows
        result[i] = std(skipmissing(@view data[i, :]))
    end
    return result
end

# ds[:alt][:] # 3100, 10-m vert resolution
# ds[:ta][:,:] # 3100×277 Matrix{Union{Missing, Float32}}

# get mean sounding data
function get_mean_soundings(ds=get_sounding_dataset())
    z = ds[:alt][:]
    tam = tmean(:ta, ds)
    thm = tmean(:theta, ds)
    qm  = tmean(:q, ds)
    pm  = tmean(:p, ds)
    return z, tam, thm, qm, pm
end

#= get An-Yi's aggregated GOES cloud fraction vs height data
function get_goes_cloud_data()
    NCDataset("../../data/satellite/GOES-16/goes16_binned_low4km_20200115_20200219.nc") do dsa
        rfv_nrm = tmean(dsa[:rfv_nrm][:,:]) # skipmissing: don't let fill values on individual days blank low-height bins
        rfv_acc = tmean(dsa[:rfv_acc][:,:])
        cth_bin = 1e3 * dsa[:cth_bin][:] # km -> m
        return rfv_nrm, rfv_acc, cth_bin
    end
end
=#
# replace with 
# get Simon's GOES albedo-weighted cloud fraction
function get_goes_cloud_data()
    NCDataset("../../data/satellite/GOES-16/shcu_cloud_albedo_refl_profile_mean.nc") do dsa
        rfv_nrm = dsa[:albedo_c_profile][:] # skipmissing: don't let fill values on individual days blank low-height bins
        rfv_acc = reverse(cumsum(reverse(rfv_nrm)))
        cth_bin = dsa[:cloud_top_height][:] # m
        return rfv_nrm, rfv_acc, cth_bin
    end
end


# data structures for experiments

# Define the Inputs Container
struct ModelInput
    qm::Vector
    qs::Vector
    zcb::Number
    qcb::Number
    x::Number
    divg::Number
    sfc_adv::Number
    tot_sink::Vector
    cth_bin::Vector
    cth_acc::Vector # accumulated cloud fraction below cth_bin
    cth_nrm::Vector # cloud fraction within cth_bin
    control::Bool
    a_i_control::Union{Vector, Nothing}
    M_i_control::Union{Matrix, Nothing}
end

# Define the Outputs Container
struct ModelOutput
    M::Matrix{Union{U, Missing}} where U<:Number
    w::Matrix{Union{U, Missing}} where U<:Number
    acld::Vector{Union{U, Missing}} where U<:Number
    ztop::Vector{Union{U, Missing}} where U<:Number # add simulated cloud top for each sink rate
    qc::Matrix{Union{U, Missing}} where U<:Number
    F_cld::Matrix{Union{U, Missing}} where U<:Number
    F_pcp::Matrix{Union{U, Missing}} where U<:Number
    G_cld::Matrix{Union{U, Missing}} where U<:Number
    G_pcp::Matrix{Union{U, Missing}} where U<:Number
end

# Define Experiments of input-output pairs
struct Experiment
    name::String
    description::String
    input::ModelInput
    output::ModelOutput
end

"Shared, cached data loaded once for all experiments."
struct ModelContext
    z::Vector{Float64}
    qm::Vector{Float64}
    qs::Vector{Float64}
    cth_bin::Vector{Float64}
    rfv_acc::Vector{Float64}
    rfv_nrm::Vector{Float64}
    dz::Float64
    dsink::Float64
    zcb::Float64
    zi::Float64
    ztop::Float64
    rho::Float64
    rhoL::Float64
end

# functions for the cloud model

# cloud model - updraft total water and cloud water functions
# Updraft q_total, ql do not depend on F or Fcld.
# Below, mass flux M depends on q_total and Fcld.

"qtilde=(1-x)*qm .+ x*qs intermediate environmental moisture function"
q_tilde(qm, qs, x) = (1-x)*qm .+ x*qs

"updraft q_total function"
function q_total(aedz, x, qs, qm; i0, qt0, stopattop=false)
    qtilde=(1-x)*qm .+ x*qs
    qt = copy(qtilde)
    qt[1:i0] .= qt0 # cloud base initial condition
    # in cloud
    for i in i0:length(qt)-1
        if qt[i] > qs[i] # in cloud
            a = aedz
            Q = 0.5*(qtilde[i]+qtilde[i+1])
            qt[i+1] = ((1-0.5*a)*qt[i] + a*Q) / (1+0.5*a)
        elseif !stopattop   # above cloud
            a = (1-x)*aedz  # no precipitation sink
            Q = 0.5*(qm[i]+qm[i+1])
            qt[i+1] = ((1-0.5*a)*qt[i] + a*Q) / (1+0.5*a)
        elseif stopattop  # above cloud, stop at cloud top
            qt[i+1] = -999
        end
    end
    return qt
end

# cloud flux Fcld functions
# ql needs to be calculate by the cloud functions already
"""
Iterates up cloud flux modifying Fcld with precipitation efficiency x and total flux F.
Must initialize cloud base Fcld[icb] first!
"""
function cloudflux!(Fcld, x, ae, F, ql, qt, qm, icb=icb, itop=min(lastindex(F),findfirst(.!ismissing.(F) .&& F.<0)+20))
    Δq = qt .- qm
    c = @. -x*ae * ql / Δq * dz/2 # Q*dz stepping quantity # /2 added 2025 Aug 16
    # step Fcld through the trade Cu layer
    for i in icb:itop
        Fcld[i+1] = (F[i+1]-F[i] + Fcld[i]*(1+c[i])) / (1-c[i+1])                
    end
end

"integrate precipitation down to cloud base by stepping"
function precipflux_down_sfc(x, ae, F, ql, qt, qm; istart=maximum(findall(ql.>0))+1, icb=icb)
    c = @. x*ae * ql/(2*(qt-qm)) * dz
    #P[istart] = 0.0
    P = 0.0 # at cloud top istart
    for i in (istart-1):-1:icb
        # update P by 1 step
        # P[i] = ( (1+c[i+1])*P[i+1] + c[i]*F[i] + c[i+1]*F[i+1] ) / ( 1-c[i] )
        P = ( (1+c[i+1])*P + c[i]*F[i] + c[i+1]*F[i+1] ) / ( 1-c[i] )
    end
    return P # at cloud base
end

"precipitation profile integrated downward from cloud top"
function precipflux_down!(P, x, ae, F, ql, qt, qm; istart=maximum(findall(ql.>0))+1, icb=icb)
    c = @. x*ae * ql/(2*(qt-qm)) * dz
    # P = zeros(size(F)) # at cloud top istart
    P[istart] = 0.0
    for i in (istart-1):-1:icb
        # update P by 1 step
        P[i] = ( (1+c[i+1])*P[i+1] + c[i]*F[i] + c[i+1]*F[i+1] ) / ( 1-c[i] )
    end
    P[1:icb-1] .= NaN
end

"precipitation profile integrated downward from cloud top"
function precipflux_down(x, ae, F, ql, qt, qm; istart=maximum(findall(ql.>0))+1, icb=icb, dz)
    c = @. x*ae * ql/(2*(qt-qm)) * dz
    P = zeros(size(F)) # at cloud top istart
    for i in (istart-1):-1:icb
        # update P by 1 step
        P[i] = ( (1+c[i+1])*P[i+1] + c[i]*F[i] + c[i+1]*F[i+1] ) / ( 1-c[i] )
    end
    P[1:icb-1] .= NaN # below cloud base
    return P # precip flux vector
end

#= deprecated
# large-scale flux
# calculate F2

# ΔG = -diff(G) # z grid
# prototype
# F2 = -diff(G)[offset.+eachindex(rfv_nrm)] ./ rfv_nrm[:] # dimension category_i
# rfv_acc[end] == 0.0

# line up model grid and cloud top height bins
# offset = findfirst(x->x≈cth_bin[1], z) - 1 # 50; cth_bin starts at z=500

calcF2_(G, acc; sk=1) = diff(G[1:sk:end]) ./ diff(acc[1:sk:end]) # dimension category_i, inputs asligned!

"""
calcF2(G, rfv_acc)
Vertically uniform cloud eddy flux 
The all-sky mean flux profile ``G(z)`` has a flux difference 
at each height ``h_i`` of ``(ΔG)_i=-[G(h_{i+1})-G(h_i)]``. 
This flux difference is assumed to be carried by the clouds with 
area fraction ``a_i`` and height 
``h_i``, so the mean flux in cloud category ``i`` is vertically uniform, 
``F_i=a_i^{-1} (ΔG)_i``.

This is the flux for each cloud category ``i``. It is uniform from cloud base to ``h_i`` and goes to zero above ``h_i``.
"""
function calcF2(G, rfv_acc, offset; sk)
    align2i(G) = G[offset.+eachindex(rfv_acc)] # dimension category_
    return calcF2_(align2i(G), rfv_acc; sk=sk) # inputs not aligned
end
=#

# large-scale subsidence vertical velocity (m/s)
subsidence(z_; divg=divg, zi=zi) = -min(z_, zi) * divg
"interpolate the derivative dq/dz at z_"
ddz(q=qm, z=ctx.z) = interpolate_ascending( z[1:end-1].+0.5*diff(z), diff(q) ./ diff(z) ) # returns a function of z_
dqdz(z) = ddz(qm, ctx.z)(z)
"""
large-scale drying profile S_ls(z) = -w*dq/dz - 1.7e-8*(zdivg-z)/zdivg
kg/kg s^-1
"""
function largescale_drying(z_; q=qm, z=ctx.z, divg=divg, sfc_adv=sfc_adv, zdivg=4e3)
    # zdivg = 4e3 # m; top height
    dqdz(z_) = ddz(q, z)(z_)
    wdqdz = subsidence(z_; divg=divg, zi=zdivg) * dqdz(z_)
    -wdqdz - sfc_adv * max(0, (zdivg - z_) ./ zdivg) # advection increases to sfc_adv at surface
end

"""
partition the large-scale all-sky moisture flux to cloud-top categories i:
G_i = -∫ S_ls dz between consecutive cloud tops, diverging at ztop_i.
Returns G_i, the index i1 of the lowest cloud, and taper1(z), the vertical
profile by which the lowest cloud's flux tapers from zcb to its top.
"""
function calc_G_allsky(ztop; z,
    divg,
    sfc_adv,   # kg/kg /s
    qm, rho, rhoL,
    zi=4000.0, zcb=700.0 )

    # The all-sky flux is set entirely by the large-scale drying above cloud base;
    # there is no cloud-base flux boundary condition.
    # water flux units
    # <w'q'>      m/s * kg/kg
    # ρL*<w'q'>   J / m^2 / s = W / m^2
    # G           kg/kg * m/s            <--

    nztop = length(ztop)
    nztop == 0 && return Float64[], nothing, ones(length(z))

    zt = coalesce.(ztop, NaN)
    finite = isfinite.(zt)
    valid = finite .& (zt .>= zcb)
    any(finite .& (zt .< zcb)) && @warn "Some zt < zcb."

    if !any(valid)
        return fill(NaN, nztop), nothing, ones(length(z))
    end

    # large-scale subsidence vertical velocity (m/s)
    subsidence(z_; divg=divg, zi=zi) = -min(z_, zi) * divg
    "interpolate the derivative dq/dz at z_"
    ddz(z_, q=qm,z=z) = interpolate_ascending( z[1:end-1].+0.5*diff(z), diff(q) ./ diff(z) )(z_)
    """
    large-scale drying profile S_ls(z) = -w*dq/dz - 1.7e-8*(zdivg-z)/zdivg
    kg/kg s^-1
    """
    function largescale_drying(q, z_; divg=divg, sfc_adv=sfc_adv)
        zdivg = 4e3 # m; top height hardwired
        wdqdz = subsidence(z_; divg=divg, zi=zdivg) .* ddz(z_, q)
        -wdqdz - sfc_adv * max(0, (zdivg - z_) ./ zdivg) # advection increases to sfc_adv at surface
    end
    "integral of large scale drying between z0 and z1 (kg/kg m/s)"
    S_ls_dz(z0,z1) = ( largescale_drying(qm, z0; divg=divg, sfc_adv=sfc_adv) + 
                       largescale_drying(qm, z1; divg=divg, sfc_adv=sfc_adv) ) * 0.5 * (z1-z0)

    G_i   = Array{Union{Float64, Missing}}(missing, nztop)

    ii = findall(valid)
    iis = ii[sortperm(zt[ii])] # indices of ztop
    # G_i is eddy flux converging between z_i - z_i-1
    dG = similarmissing((length(iis),), Float64)
    dG[2:end] = S_ls_dz.(zt[iis[1:end-1]], zt[iis[2:end]]) # subsequent clouds

    # First (lowest) cloud absorbs the drying from cloud base zcb to its top z1.
    # Taper its flux so its divergence balances S_ls locally in zcb..z1
    # instead of all diverging at z1 (avoids a flux discontinuity at z1).
    # taper1(z) = ∫_z^z1 S dz / ∫_zcb^z1 S dz, on the z grid; 1 below zcb, 0 above z1.
    i1 = iis[1]; z1 = zt[i1]
    zs = [zcb; z[zcb .< z .< z1]; z1]
    Ss = [largescale_drying(qm, zk; divg=divg, sfc_adv=sfc_adv) for zk in zs]
    dIs = [0.5*(Ss[k]+Ss[k+1])*(zs[k+1]-zs[k]) for k in 1:length(zs)-1]
    Iabove = [reverse(cumsum(reverse(dIs))); 0.0] # ∫_{zs[k]}^{z1} S dz
    dG[1] = Iabove[1] # first cloud, trapezoid on the z grid
    taper1 = Float64.(z .< zcb) # 1 below cloud base, 0 above z1
    inlayer = zcb .<= z .<= z1
    taper1[inlayer] .= iszero(Iabove[1]) ? 0.0 :
        interpolate_ascending(zs, Iabove ./ Iabove[1]).(z[inlayer])

    G_i[iis] = -dG

    # Partition all-sky flux to cloud-top categories using cth_acc
    # F2 = calcF2(G, cth_acc, offset; sk=1)
    # F2z = Array{Union{Missing, Float64}}(missing, size(qm))
    # F2z[offset.+eachindex(F2)] .= F2[:]

    # Convert to in-sky moisture flux assuming 
    # (F2 method) vertically uniform flux in each 
    # cloud category i.
    # F_i = G_i ./ a_i

    return G_i, i1, taper1
end


# iterate cloud model for F2z_i

# "terminate the cloud at ql<=0"
# findcloudtop(ql, z; zcb=2000) = findfirst(ql .<= 0 .&& z .> zcb )

"terminate the cloud on the grid either at ql=0 or at the elevated minimum ql in the trade inversion"
function findcloudtop(ql, z; zcb, ist=findfirst(z .>= 2000), ien=findfirst(z .>= 5000))
    ql = coalesce.(ql, NaN)
    if all(isnan, ql)
        return 0
    else
        itop = findfirst(ql .<= 0 .&& z .> zcb )
        if isnothing(itop) # choose the minimum in 2000<=z<=5000
            itop = argmin(ql[ist:ien]) + ist - 1
        end
    end
    itop
end

# detect deep convective clouds
"max ql of low clouds, below 3600 m"
low_argmax(ql,z) = argmax(skipmissing(replace(ql, NaN=>missing) .* (z.<3600)))

"Find the minimum in cloud above the trade inversion. Shallow Cu cloud top should be below this."
function high_argmin(ql,z) 
    lax = low_argmax(ql,z)
    lst = findlast( z .< 3600 )
    argmin(skipmissing(replace(ql[lax:lst], NaN=>missing))) + lax - 1
end

"return true for deep clouds having no ql <= 0 between max ql of low cloud and 4 km"
deep_cloud(ql,z) = minimum(ql[low_argmax(ql,z):findfirst(z.>=4000)]) > 0.0

# compute a measure of cloud fraction da/dsink = da/dh * dh/dsink

"return the first unique indices of a"
uniqueind(a) = unique(i -> a[i], eachindex(a))

function sortunique(ztop)
    ui_ = filter(i -> !ismissing(ztop[i]), uniqueind(ztop[:])) # skip missing cloud tops
    oi = sortperm(ztop[ui_])
    ui = ui_[oi]
end

"""
DEPRECATED: 2026-06-26
dadsinkrate(ztop, tot_sink, rfv_nrm, dh=10.0)
Compute cloud fraction density per unit sink rate 
da/dsinkrate = da/dh * dh/dsinkrate.
Interpolates satellite coordinate to model sinkrate coordiante.
"""
# function dadsinkrate(ztop, tot_sink, cth_bin, rfv_nrm, dh=10.0)
#     # condition vertical coordinate
#     ui = sortunique(ztop)
#     h = ztop[ui] # sorted ascending
#     hm_ = (h[1:end-1] .+ h[2:end]) / 2
#     ii = hm_ .<= 4000 # hardwired !!
#     hm = hm_[ii]

#     dh_dsink = diff(h) ./ diff(tot_sink[ui])

#     # satellite coordinate --> da/dh
#     da_dh = rfv_nrm[:] / dh
#     # interpolate satellite a(h) to unique h_sink coordinate
#     da_dh_to_sink = linear_interpolation((cth_bin,), da_dh).(hm) 
#     da_dsink = da_dh_to_sink .* -dh_dsink[ii] # truncates just to useful sink_rate bins
#     # println("sum(ii) = $(sum(ii))")
#     da_dsink, findall(ii) # return the indices too
# end
# usage later:
# da_dsink = dadsinkrate(ztop, tot_sink, cth_bin, rfv_nrm)

"bilinear interpolation of y(x) between (x1,y1) and (x2,y2)"
bilinear(x1,x2, y1,y2, x) = ( x2 == x1 ? y1 : y1 + (y2-y1) * (x-x1) / (x2-x1) )

"returns a function that interpolates y(x) from vectors X, Y with X descending"
function interpolate_descending( X::AbstractVector{<:Real}, Y::AbstractVector{<:Real} )
    function itp(x)
        # strictly NaN true out-of-bounds inputs
        (x > X[1] || x < X[end]) && return NaN
        # search for descending vector order
        j = clamp(searchsortedfirst(X, x, rev=true), 2, length(X)) # clamped to data intervals [2, N]
        bilinear(X[j-1],X[j], Y[j-1],Y[j], x)
    end
    return itp
end

"returns a function that interpolates y(x) from vectors X, Y with X ascending"
function interpolate_ascending( X::AbstractVector{<:Real}, Y::AbstractVector{<:Real} )
    function itp(x)
        # strictly NaN true out-of-bounds inputs
        (x < X[1] || x > X[end]) && return NaN
        # search for ascending vector order
        j = clamp(searchsortedfirst(X, x), 2, length(X)) # clamped to data intervals [2, N]
        bilinear(X[j-1],X[j], Y[j-1],Y[j], x)
    end
    return itp
end

"returns a function that interpolates y(x) from vectors X, Y with X descending"
function interp_extrap_descending( X::AbstractVector{<:Real}, Y::AbstractVector{<:Real} )
    function itp(x)
        # strictly NaN true out-of-bounds inputs
        # (x > X[1] || x < X[end]) && return NaN
        # search for descending vector order
        j = clamp(searchsortedfirst(X, x, rev=true), 2, length(X)) # clamped to data intervals [2, N]
        bilinear(X[j-1],X[j], Y[j-1],Y[j], x)
    end
    return itp
end

"returns a function that interpolates y(x) from vectors X, Y with X ascending"
function interp_extrap_ascending( X::AbstractVector{<:Real}, Y::AbstractVector{<:Real} )
    function itp(x)
        # strictly NaN true out-of-bounds inputs
        # (x < X[1] || x > X[end]) && return NaN
        # search for ascending vector order
        j = clamp(searchsortedfirst(X, x), 2, length(X)) # clamped to data intervals [2, N]
        bilinear(X[j-1],X[j], Y[j-1],Y[j], x)
    end
    return itp
end

# filter rfv_nrm and rfv_acc to reduce noise in cloud fraction
"""
filter rfv_nrm with moving average filter.
extrapolate at bottom, and set top cloud fraction to 0 (avoids undershooting 0 cloud fraction)
"""
function filt_rfv(rfv_nrm; n=3, m=5, zerotop=false)
    mp =  m÷2 * n
    idx = clamp.(1-mp:lastindex(rfv_nrm)+mp, 1,lastindex(rfv_nrm)) # pad ends
    good(x) = !ismissing(x) && isfinite(x)
    flt(x) = recurse(x->moving_average(x, m, good), x, n) # nx moving average filter
    # extrapolate at bottom
    r = interp_extrap_ascending( eachindex(rfv_nrm), rfv_nrm ).(1-mp:lastindex(rfv_nrm)+mp) # [mp+1:lastindex(rfv_nrm)+mp]
    # set last value to last data value = 0
    r[lastindex(rfv_nrm)+mp:end] .= rfv_nrm[end] 
    fltidx = mp+1:lastindex(rfv_nrm)+mp
    y = flt(r)[fltidx]
    zerotop && (y[end] = 0.0) # set top cloud fraction to 0
    return y
end

"""
sinkz = interp_sinkrate( expmt; ctx )
interpolate the sink rate for cloud top height at the model z grid.
"""
function interp_sinkrate( e::Experiment; ctx::ModelContext )
    z = ctx.z
    tot_sink = e.input.tot_sink
    qd = e.output.qc .- e.input.qs
    ztop = interp_cloudtop_height(z, qd) # ztop is ascending (tot_sink is descending)
    ii = .!ismissing.(ztop) # filter missing, let NaN thru
    # println("size(ii) = $(size(ii))")
    # evaluate the interpolator; sinkz decreases with z
    if any(ii)
        sinkz = interpolate_ascending(coalesce.(ztop[ii], NaN), coalesce.(tot_sink[ii], NaN)).(z)
        sinkz[sinkz .< 0.7*minimum(tot_sink)] .= NaN # retain a little extrapolation
    else
        sinkz = fill(NaN, length(z))
    end
    return sinkz
end
# implementation: search above iz = 74 (730 m)

# refine cloud top for x=0.53

# nx = 500
# pcp_effic = range(0, 1, length=nx) #0:0.005:0.9         # precipitation efficiency
# ns = 600 # number of sink rates to test
# tot_sink = (1 .+tanh.(range(-8*pi, 0, length=ns))) .* (5e-3 - 1e-4) .+ 1e-4
# tot_sink = range(6.1716e-4, 5.8e-3, length=ns) # min tuned for x=0.53 to get the highest possible cloud top
# tot_sink = range(6.3523e-4, 5.7e-3, length=ns) # min tuned for x=0.53 to get the highest possible cloud top

#=
"Compute clouds and fluxes for a single precipitation efficiency x and a range of sink rates tot_sink."
function cloudflux_1x(tot_sink=tot_sink; x=x, 
    z, nz=length(z), dz=z[2]-z[1],
    qm=qm, qs=qs, F2z=F2z, icb=icb, qcb=qcb)

    ns = length(tot_sink)
    qtc  = Array{ Union{Missing, Float64},2}(missing, nz, ns)
    Fcld = Array{ Union{Missing, Float64},2}(missing, nz, ns)
    Fp   = Array{ Union{Missing, Float64},2}(missing, nz, ns)
    # Pcb  = Matrix{Union{Missing, Float64}}(missing, ns)
    ztop = Vector{Union{Missing, Float64}}(missing, ns)
    # zmin = Matrix{Union{Missing, Float64}}(missing, ns)
    ff   = Vector{Union{Missing, Float64}}(missing, nz)

    # ix = findfirst( pcp_effic .>= x)
    qtilde = q_tilde(qm, qs, x) # depends on precipitation efficiency
    for ia in eachindex(tot_sink)
        ae = tot_sink[ia]
        # compute clouds
        qt = q_total(dz*ae, x, qs, qm; i0=icb, qt0=qcb)
        qd = qt.-qs
        ql = max.(0, qd)
        itop = findcloudtop(ql,z; zcb=z[icb])
        if !isnothing(itop) 
            ztop[ia] = z[itop] # ztop can be up to 20 km
            if !deep_cloud(ql,z)
                qtc[:,ia] .= qt
                fill!(ff, F2z[itop]) # use uniform flux for the experiment's cloud top height
                Fp[:,ia] .= -precipflux_down( x, ae, ff, ql, qt, qm, istart=itop, icb=icb, dz=dz )
                # Pcb[ia] = -Fp[icb,ia]
                # cloud updraft flux
                Fcld[:,ia] .= -Fp[:,ia] .+ F2z[itop]
                # cloud     = -precip       eddy
            end
        end
    end
    ztop, Fcld, Fp, qtc
end
=#

"cloud model. no fluxes, just ztop, qtc"
function cloud_qt(tot_sink=tot_sink; x=x, 
    z, nz=length(z), dz=z[2]-z[1],
    qm=qm, qs=qs, icb=icb, qcb=qcb)

    ns = length(tot_sink)
    qtc  = Array{ Union{Missing, Float64},2}(missing, nz, ns)
    ztop = Vector{Union{Missing, Float64}}(missing, ns)

    for (ia, ae) in enumerate(tot_sink)
        qt = q_total(dz*ae, x, qs, qm; i0=icb, qt0=qcb)
        qd = qt.-qs
        ql = max.(0, qd)
        itop = findcloudtop(ql,z; zcb=z[icb])
        if !isnothing(itop) 
            ztop[ia] = z[itop] # ztop can be up to 20 km
            if !deep_cloud(ql,z)
                qtc[:,ia] .= qt
            end
        end
    end
    ztop, qtc
end

"""
Compute _normalized_ cloud and precip fluxes for constant cloud flux F_i=1.
The fluxes are to be scaled by F_i = G_i/a_i from the flux partition.
"""
function compute_normalized_fluxes(tot_sink=tot_sink; x=x, 
    z, nz=length(z), dz=z[2]-z[1],
    qm=qm, qs=qs, qtc, icb=icb, qcb=qcb)

    ns = length(tot_sink)
    Fcld = Array{ Union{Missing, Float64},2}(missing, nz, ns)
    Fp   = Array{ Union{Missing, Float64},2}(missing, nz, ns)
    ztop = Vector{Union{Missing, Float64}}(missing, ns) # grid, not interpolated

    for ia in eachindex(tot_sink)
        ae = tot_sink[ia]
        qt = qtc[:,ia]
        qd = qt.-qs
        ql = max.(0, qd)
        itop = findcloudtop(ql,z; zcb=z[icb])
        if !isnothing(itop) && itop > 0
            ztop[ia] = z[itop] # ztop can be up to 20 km
            if !deep_cloud(ql,z)
                # compute normalized flux profiles with total flux F=1
                Fp[:,ia] .= -precipflux_down( x, ae, ones(nz), ql, qt, qm, istart=itop, icb=icb, dz=dz )
                Fp[(itop+1):end,ia] .= missing
                # normalized fluxes: 1 = Fcld + Fp
                # cloud updraft flux
                #          =toteddy - precip
                Fcld[icb:itop,ia] .= 1.0 .- Fp[icb:itop,ia]
            end
        end
    end
    Fcld, Fp # normalized so that Fcld + Fp = 1.0 in cloud
end

"""
interp_a_i(ztop, cth_bin, cth_acc; zcb)
Conservatively interpolate cloud area fraction for each cloud top height category i.
Interpolates the cumulative survival function cth_acc (decreasing with height,
cth_bin ascending) at each ztop value, then differences consecutive values to
get the fraction in each height interval:
  a_i[1] = cth_acc(zcb)       - cth_acc(ztop[1])      # interval [zcb, ztop[1]]
  a_i[k] = cth_acc(ztop[k-1]) - cth_acc(ztop[k])      # interval [ztop[k-1], ztop[k]]
This conserves total cloud fraction when ztop values shift between experiments.
Only called for control experiments (control=true in integrate_experiment!).
"""
function interp_a_i(ztop, cth_bin, cth_acc; zcb=700.0)
    a_i = fill(NaN, length(ztop))
    jj = @. isfinite(coalesce(cth_acc, NaN)) && isfinite(coalesce(cth_bin, NaN))
    any(jj) || return a_i
    # cth_bin is ascending; build interpolator for the survival function
    itp = interpolate_ascending(coalesce.(cth_bin[jj], NaN), coalesce.(cth_acc[jj], NaN))
    ii = findall(!ismissing, ztop)
    isempty(ii) && return a_i
    # sort ztop ascending for conservative height-interval differencing
    si = ii[sortperm(coalesce.(ztop[ii], NaN))]
    acc = itp.(coalesce.(ztop[si], NaN))
    acc_zcb = itp(zcb)
    a_i[si[1]] = max(0.0, acc_zcb - acc[1])                  # interval [zcb, ztop[1]]
    a_i[si[2:end]] .= max.(0.0, acc[1:end-1] .- acc[2:end])  # interval [ztop[k-1], ztop[k]]
    return a_i
end

"partition the all-sky flux to cloud-top categories i using the cloud top height ztop from the cloud model."
function cloudflux_allsky(tot_sink=tot_sink; x=x, 
    z, nz=length(z), dz=z[2]-z[1],
    qm=qm, qs=qs, divg, sfc_adv, rho, rhoL,
    zi=4000.0, zcb=z[icb], icb=icb, qcb=qcb)

    # compute clouds (kg/kg)
    _, qtc = cloud_qt(tot_sink; x=x, z=z, nz=length(z), dz=z[2]-z[1], qm=qm, qs=qs, icb=icb, qcb=qcb)

    # find cloud top heights ztop for each sink rate
    ztop = interp_cloudtop_height(z, qtc.-qs) # interpolate cloud top height from qd=qt-qs

    # otherwise use a_i passed directly (control=false experiments)

    # compute all sky flux at cloud top heights for control simulation
    # kg/kg m/s
    G_i, i1, taper1 = calc_G_allsky(ztop; z=z, divg=divg, sfc_adv=sfc_adv,
        qm=qm, rho=rho, rhoL=rhoL, zi=zi, zcb=zcb)

    # compute normalized cloud and precip fluxes for each sink rate, (z,i)
    Ncld, Np = compute_normalized_fluxes(tot_sink; x=x, z, nz=length(z), dz=z[2]-z[1], qm=qm, qs=qs, qtc=qtc, icb=icb, qcb=qcb)
    Gcld = Ncld .* G_i'
    Gp   = Np   .* G_i'
    if !isnothing(i1) # lowest cloud detrains continuously to balance S_ls below its top
        Gcld[:,i1] .*= taper1
        Gp[:,i1]   .*= taper1
    end
    # LATER compute in-cloud flux
    # Fcld = G_i / a_i
    # Fcld = Ncld .* F_i'
    # Fp = Np .* F_i'

    # compute mass flux M for each cloud category i
    # normalized fluxes -> Gcld -> M 
    dq = qtc .- qm
    M = convert(Matrix{Union{Missing,Float64}}, Gcld ./ dq)
    for i in axes(M,2) # blank out M above clouds
        if ismissing(ztop[i])
            M[:,i] .= missing
        else
            ii = z .> ztop[i]
            M[ii,i] .= missing
        end
    end
    # LATER use M ∝ a to get relative change in a (assuming constant w)
    
    return ztop, Gcld, Gp, qtc, M
end

"integrate an experiment based on inputs, modify output in place"
function integrate_experiment!(exp::Experiment; ctx::ModelContext)
    println("integrate_experiment! $(exp.name)")
    z = ctx.z
    dz = ctx.dz

    ztop, Gcld, Gp, qc, M = cloudflux_allsky(exp.input.tot_sink; 
        x=exp.input.x, z=z, nz=length(z), dz=z[2]-z[1],
        qm=exp.input.qm, qs=exp.input.qs,
        divg=exp.input.divg, sfc_adv=exp.input.sfc_adv,
        rho=ctx.rho, rhoL=ctx.rhoL,
        zi=ctx.zi, zcb=exp.input.zcb,
        icb=findfirst(z.>=exp.input.zcb), qcb=exp.input.qcb) 

    zcb = exp.input.zcb

    # if a control simulation, use a_i from satellite data; else supply a_i from a previous experiment
    if exp.input.control
        # Conservatively assign cloud fraction a_i from the GOES reference distribution:
        # interpolate the survival function cth_acc at each ztop, then difference
        # between consecutive cloud-top height intervals (conserves total cloud fraction).
        cth_bin = exp.input.cth_bin
        cth_acc = exp.input.cth_acc
        a_i = interp_a_i(ztop, cth_bin, cth_acc; zcb=zcb)
    else
        # cloud fraction is supplied via exp.input.a_i (e.g., controlsink.output.acld)
        isnothing(exp.input.a_i_control) && error("$(exp.name): non-control experiment requires a_i_control in ModelInput")
        # assume a ∝ M for every cloud category to scale experiment clouds from control clouds.
        # Evaluate M at a reference level iref just above the control's lowest cloud top
        # (~960 m), not at cloud base, where M = G/(qc-qm) is near-singular because the
        # updraft water excess qc-qm ~ (1-RH)qs vanishes. Clouds in zcb..zref are not well
        # constrained; their flux divergence just balances the large-scale drying.
        a_i_control = exp.input.a_i_control
        Mc = exp.input.M_i_control
        itop_c = [something(findlast(!ismissing, Mc[:,j]), 0) for j in axes(Mc,2)]
        iref = minimum(filter(>(0), itop_c)) + 1 # first level above control's lowest cloud top
        fac = M[iref,:] ./ Mc[iref,:]
        ok = findall(f -> !ismissing(f) && isfinite(f), fac)
        # categories topping below zref: use fac of the nearest valid category in cloud-top height
        for i in eachindex(fac)
            if !(i in ok) && !ismissing(ztop[i]) && !isempty(ok)
                fac[i] = fac[ok[argmin(abs.(coalesce.(ztop[ok], Inf) .- ztop[i]))]]
            end
        end
        println("  a_i scaled by M at z = $(z[iref]) m")
        a_i = fac .* a_i_control # Vector, new cloud area fraction scaled up for new experiment
    end
    # println("size(Gcld) = $(size(Gcld)), size(a_i) = $(size(a_i))")
    Fcld = Gcld ./ a_i'
    Fp   = Gp   ./ a_i'

    # fluxes are described as total vs. category i; and separately as in-cloud vs. all-sky.
    # compute in-cloud flux for each cloud category i
    # ii = .!ismissing.(a_i) .&& a_i .> 0.0
    # F_i = Vector{Union{Missing, Float64}}(missing, length(ztop))
    # Fcld[ii] = Gcld[ii] ./ a_i[ii] # Vectors if flux i is uniform # not used

    da_ind = eachindex(exp.input.tot_sink)
    # do not use acld for experiments; compute this order:  (F_cld, dq) -> w -> M -> a_i 

    dq = qc .- exp.input.qm
    # Fcld is in-cloud moisture flux [z, sink rate]; Fcld = w * dq; M = w * a; Gcld = M * dq
    # w = M ./ a_i
    # println("size(Fcld) = $(size(Fcld)), size(dq) = $(size(dq))")
    w = Fcld ./ dq           # in-cloud plume velocity [z, sink rate]
    for i in axes(w,2)
        zi = ztop[i]
        if !ismissing(zi)
            ii = z .> zi
            M[ii,i] .= missing
            w[ii,i] .= missing
        end
    end

    # println("size(w)=$(size(w))") # (3100, 600) or (3100, 3100)
    # println("da_ind = $(da_ind)") # OK
    exp.output.acld[da_ind] .= a_i[da_ind]
    exp.output.ztop[da_ind] .= ztop
    exp.output.M[:,da_ind] .= M
    exp.output.w[:,da_ind] .= w
    exp.output.qc[:,da_ind] .= qc
    exp.output.F_cld[:,da_ind] .= Fcld[:,da_ind]  # in-cloud moisture flux [z, sink rate]
    exp.output.F_pcp[:,da_ind] .= Fp[:,da_ind]
    exp.output.G_cld[:,da_ind] .= Gcld[:,da_ind] # all-sky cloud moisture flux [z, sink rate]
    exp.output.G_pcp[:,da_ind] .= Gp[:,da_ind]

    return nothing
end

calc_ql(exp) = @. max(0, exp.output.qc - exp.input.qs)

"compute w for a single x and range of sink rates"
function updraft_w_dq(Fcld, qtc, qm, z, ztop)
    dq = qtc .- qm
    w = convert(Matrix{Union{Missing,Float64}}, Fcld ./ dq)
    for i in axes(w,2) # blank out w above clouds
        ii = z .> ztop[i]
        w[ii,i] .= missing
    end
    return w, dq
end

# example usage:
# w53, dq53 = updraft_w_dq(Fcld53, qtc53, qm, z, zt53)

# compute da/dsink for x=0.53
# da_dsink = dadsinkrate(zt53, tot_sink, cth_bin, rfv_nrm)

# Find the total sink rate at which the cloud top reaches each z in the grid.
# """
#     find_contour!(X_out, x, y, q, c)
# where q=c for each y in the grid. X_out has dimensions of y.
# """
# function find_contour!(X_out, x, q, c)
#     Nx, Ny = size(q)
#     peaks = [argmax([ismissing(v) || isnan(v) ? -Inf : v for v in q[i, :]]) for i in 1:Nx]
#
#     for j in 1:Ny
#         idx = searchsortedlast(reverse(@view q[:, j]), c)
#         (idx == 0 || idx == Nx) && continue
#         i = Nx - idx # index in verso
#         if j > peaks[i] && !isnan(q[i,j]) && !isnan(q[i+1,j])
#             X_out[j] = x[i] + (x[i+1] - x[i]) * (c - q[i,j]) / (q[i+1,j] - q[i,j])
#         end
#     end
# end
# function find_contour(x,y, q, c=0) # returning wrapper
#     X_out = Vector{Float64}(missing, length(y))
#     find_contour!(X_out, x, q, c)
#     return X_out
# end
# interpolate the total sink rate that gives cloud top at each z.
# iz = findall(zcb .< z .<= ztop)
# sinkz = Vector{Float64}(missing, length(z))
# find_contour!(sinkz[iz], tot_sink, z[iz], pd((qtc.-qs)[iz,:]), 0)
# plot(sinkz, z, "k")

"""
linearly interpolate the cloud top height from
qd = qt[z,tot_sink] .- qs       for each sink rate
"""
function interp_cloudtop_height(z, qd)
    @assert size(qd, 1) == length(z) "Dimension mismatch between z and size(qd,1)."
    imin = searchsortedfirst(z, 700)
    imax = searchsortedlast(z, 5000) # index of 5000 m
    ztop = Vector{Union{Missing, Float64}}(missing, size(qd, 2))
    for j in axes(qd, 2)
        # Scan upward from 700m to 5000m to find where qd crosses from >0 to <=0
        for i in imin:(imax - 1)
            q1 = qd[i, j]
            q2 = qd[i + 1, j]
            
            # Skip if data is missing
            if ismissing(q1) || ismissing(q2)
                continue
            end
            # Detect zero-crossing, positive to negative, so negative slope
            if q1 > 0 && q2 <= 0
                z1, z2 = z[i], z[i + 1]
                # Linear interpolation for zero-crossing
                ztop[j] = z1 + (z2 - z1) * (0.0 - q1) / (q2 - q1)
                break # Found the cloud top for this column, move to next
            end
        end
    end
    return ztop
end

# PLOTTING FUNCTIONS

"Plot cloud profiles for a single precipitation efficiency x and a range of sink rates tot_sink."
function plot_qv_qc_w(tot_sink, z, da_dsink, ztop, qtc, Fcld, w, qm, qs; x=0.53, ntp=500)
    if @isdefined(PythonPlot) PyPlot=PythonPlot end

    # vertical coordinate
    ui = sortunique(ztop)
    h = ztop[ui] # sorted ascending
    hm_ = (h[1:end-1] .+ h[2:end]) / 2
    ii = hm_ .<= 4000
    hm = hm_[ii]

    dq = qtc .- qm
    
    figure(figsize=(9, 11))

    subplot(4,2,1)
    contourf(tot_sink*1e3, z[1:ntp]/1e3, qtc[1:ntp,:]*1e3, cmap=ColorMap("RdYlBu_r"))
    cb = colorbar()
    plot(tot_sink*1e3, ztop[:]/1e3, "k", label="cloud top height")
    # plot(tot_sink[ui][1:end-1][ii]*1e3, 0.02*da_dsink, "w", linewidth=0.5, label="da/d(sink)")
    ylim([0, 4])
    title("total cloud specific humidity (g kg\$^{-1}\$)")
    text(0.05, 3.4, "a")

    subplot(4,2,3)
    contourf(tot_sink*1e3, z[1:ntp]/1e3, dq[1:ntp,:]*1e3, levels=0:0.5:10, vmin=0, vmax=10, cmap=ColorMap("RdYlBu_r"))
    cb = colorbar()
    contour(tot_sink*1e3, z[1:ntp]/1e3, max.(0,qtc[1:ntp,:].-qs[1:ntp])*1e3, levels=0:0.2:3, vmin=0, vmax=3, colors="k", linewidths=0.5)
    plot(tot_sink*1e3, ztop[:]/1e3, "w")
    ylim([0, 4])
    title("updraft\$-\$environment humidity,\ncloud water (g kg\$^{-1}\$)")
    # xlabel("sink rate (km\$^{-1}\$)")
    ylabel("z (km)")
    text(0.05, 3.4, "b")

    subplot(4,2,5)
    levs = 0:0.05:0.5
    norm = PyPlot.matplotlib.colors.BoundaryNorm(levs, 256)
    pcolormesh(tot_sink*1e3, z[1:ntp]/1e3, w[1:ntp,:], norm=norm, cmap=ColorMap("RdYlBu_r"))
    colorbar()
    plot(tot_sink*1e3, ztop[:]/1e3, "k", label="cloud top height")
    ylim([0, 4])
    xlabel("sink rate "*L"\alpha + \epsilon"*"(km\$^{-1}\$)")
    title("cloud-mean vertical velocity (m s\$^{-1}\$)")
    text(0.05, 3.4, "c")

    tight_layout()
    return gcf()
end

end # module 
