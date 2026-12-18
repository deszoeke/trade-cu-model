# test_DIMsink.jl -- deprecated DIMsink (mesoscale sink-rate) experiment branch.
# Requires test_TradeCuExperiments.jl to have been run first (ctx, ExpDict, controlsink,
# qm, qs, qcb, divg, sfc_adv, and the TradeCuAnalysis.jl functions).
# The DIMsink experiments in the #= deprecate ... =# block below must be un-commented
# before the code that uses ExpDict["DIMsink"] etc. will run.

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

# computes dlnM output between experiments e-c
dlog(x,y) = log(x/y)
dlnM = multop(dlog, [:output, :M], ExpDict["DIMsink"], ExpDict["control-sink"]);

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
