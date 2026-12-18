# test_SinkExpDict.jl -- batch of control sink-rate experiments (SinkExpDict, sink -10%..+10%).
# Requires test_TradeCuExperiments.jl to have been run first (ctx, control,
# and the TradeCuAnalysis.jl functions, e.g. cloud_ratio).

SinkExpDict = define_sink_experiments(; ctx=ctx, control=control)

# cloud fraction ratio vs. sink rate ratio for all pairs of sink experiments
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
