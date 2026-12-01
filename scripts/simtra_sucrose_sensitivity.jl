using FulbrightPorous
fp_plot_defaults()
# MCMC sampling with Turing
using Turing

# Load fit results from disk recomputing
fitdats = load(datadir("exp_pro", "simtra_sucrose_fitdata.jld2"), "fitdats")
results = load(datadir("exp_pro", "simtra_sucrose_fitresults.jld2"))
@unpack errs, mcfit_cases, mcfits, cases_Rps = results


@model function sigma_likelihood(pomcs, fitdats, saveats)

    Nv ~ LogUniform(1e-6, 1e0) # μm^-3
    Sv ~ LogUniform(1e-16, 1e0) # cm^3
    Cv ~ LogUniform(1e-2, 1e2) # m^(1//2)
    Rv ~ LogUniform(1e-2, 1e0) # cm^2*Torr*hr/g
    k0v ~ LogUniform(1e-14, 1e-10) # s^-1
    kfv ~ LogUniform(1e-14, 1e-5) # s^-1
    K1v ~ LogUniform(0.1, 10.0) # K
    K2v ~ Uniform(216, 270) # K

    # k_args = exp10.([kfac, Kfac, θfac]) .* fit_guess[5:7]
    # allvals = [Nfac, Sfac, Cfac, Rfac, k0fac, kffac, K1fac, K2fac]
    newps = (;
        N = ConstPhysProp(Nv * u"μm^-3"),
        S = ConstPhysProp(Sv * u"cm^3"),
        C = Cv * sqrt(u"mm"),
        Rs = Rv * u"cm^2*Torr*hr/g",
        k_f = Sigmoid_k(
            k0v * u"s^-1",
            kfv * u"s^-1",
            K1v * u"K",
            K2v * u"K",
        )
    )

    sqerr = mapreduce(+, pomcs, fitdats, saveats) do pomc, fitdat, saveat
        p = setproperties(pomc, newps)
        # @info "check1" p.N
        sol = solve(ODEProblem(p), odealg_chunk4; saveat)
        # @info "check2" sol[end] sol.retcode
        obj_exp(sol, fitdat; weights=loss_weighting(t=1e-2u"hr^-2"))
    end

    if isfinite(sqerr)
        Turing.@addlogprob! -sqerr
    else
    #     # @info "check" newpo.N.val newpo.S.val newpo.C.val newpo.Rs.val sol.t[end] sol[1,end]
        Turing.@addlogprob! -Inf
    end
    return newps, sqerr
end

function make_mc_pass(casenums)
    subdat = filter(x->parse(Int, x.name)∈casenums, cases_Rps)
    (Tuple(subdat.pomc), Tuple(subdat.fitdat))
end

mc16 = make_mc_pass((1,6))
case16_fitting = sigma_likelihood(mc16..., [ustrip.(u"hr", f.t) for f in mc16[2]])

# Debugging and profiling to check if there are obvious performance gains to be had   
smallalg = Turing.NUTS(10, 0.65)
guess_params = (Nv = 1e-4, Sv = 1e-6, Cv = 5.0, Rv = 1e-1, k0v = 1e-13, kfv = 1e-10, K1v = 1.0, K2v = 250.0)
init_single = [InitFromParams(guess_params)]

# using Turing.DynamicPPL
# using LogDensityProblems
# ldf = LogDensityFunction(case16_params, getlogjoint_internal, LinkAll(); adtype=AutoForwardDiff(chunksize=4));
# x = rand(ldf)
# @time LogDensityProblems.logdensity_and_gradient(ldf, x)
# DynamicPPL.DebugUtils.model_warntype(case16_params)
# @profview for _ in 1:100; LogDensityProblems.logdensity_and_gradient(ldf, x); end
# Turing.DynamicPPL.TestUtils.AD.run_ad(case16_params, AutoForwardDiff(); test=false, benchmark=true, params=init_single[1])

# Runs in ~140s for 40 samples on my laptop
smallsamp = @time sample(case16_fitting, smallalg, MCMCSerial(), 40, 1; initial_params=init_single, adtype=AutoForwardDiff(chunksize=8))


# Runs in 400-600s on my laptop, when Julia is started with 4 threads
nthreads = 4
init_set = [InitFromParams(guess_params) for i in 1:nthreads]
smallsamp16 = @time sample(case16_fitting, smallalg, MCMCThreads(), 40, nthreads; initial_params = init_set, adtype=AutoForwardDiff(chunksize=8))

# Runs in ~1.5hrs on laptop; make sure Julia is started with 4 threads (--threads=4)
alg = NUTS(75, 0.65)
samp16 = @time sample(case16_fitting, alg, MCMCThreads(), 500, nthreads; initial_params=init_set, adtype=AutoForwardDiff(chunksize=8))
safesave(datadir("exp_pro", "case1-6_sampling.jld2"), @strdict smallsamp16 samp16 )


# Later, can just reload the sampling from disk instead of rerunning it
samp16 = load(datadir("exp_pro", "case1-6_sampling.jld2"), "samp16")


table = Table(map(eachindex(samp16[:log_density])) do i
    (N = samp16[:Nv][i]*u"μm^-3",
     S = samp16[:Sv][i]*u"cm^3",
     C = samp16[:Cv][i]*sqrt(u"mm"),
     Rs= samp16[:Rv][i]*u"cm^2*Torr*hr/g",
     k0= samp16[:k0v][i]*u"s^-1",
     kf= samp16[:kfv][i]*u"s^-1",
     Θ = samp16[:K1v][i]*u"K",
     Tact= samp16[:K2v][i]*u"K",
     Nl =  log10(samp16[:Nv][i]),
     Sl =  log10(samp16[:Sv][i]),
     Cl =  log10(samp16[:Cv][i]),
     Rsl=  log10(samp16[:Rv][i]),
     k0l=  log10(samp16[:k0v][i]),
     kfl = log10(samp16[:kfv][i]),
     Θl  = log10(samp16[:K1v][i]),
     Tactl=log10(samp16[:K2v][i]),
     logprob = samp16[:log_density][i],
     prob = exp(samp16[:log_density][i]),
     sqerr = -samp16[:loglikelihood][i],
    )
end )
table = sort(table, by=x->x.logprob) # Least likely first
α95 = table.logprob[length(table)÷20]
α50 = table.logprob[length(table)÷2]


vars = [:N, :S, :C, :Rs, :k0, :kf, :Θ, :Tact]

fitnum = 11 # Use the 11th fit, which is sigmoid rate constant on cases 1 and 6
trans = mcfit_cases[fitnum].trans
best_u = mcfits[fitnum]
bestfit = transform(trans, best_u)
best_q = [bestfit.N.val, bestfit.S.val, bestfit.C, bestfit.Rs,
        bestfit.k_f.k0, bestfit.k_f.kf, bestfit.k_f.K1, bestfit.k_f.K2]

begin
ticks_dict = Dict(
    :N => [1e-5, 1e-3, 1e-1],
    :S => 10.0 .^ (-4:-4:-12),
    :C => [1e0, 1e1, 1e2],
    :Rs => [1e-2, 1e-1, 1e0],
    :k0 => [1e-14, 1e-12, 1e-10],
    :kf => [1e-12, 1e-9, 1e-6],
    :Θ => [1e-1, 1e0, 1e1],
    :Tact => 240:5:265,
)

plotsd = Dict{Tuple, Any}()
plotsv = []
# cmap = cgrad(:isoluminant_cgo_70_c39_n256, rev=true, scale=:log)
# marker_z = table.logprob
cmap = cgrad(:isoluminant_cgo_70_c39_n256, scale=:exp)
marker_z = table.sqerr
# cmap = cgrad(:redsblues, [0.5], categorical=true),
# marker_z = table.logprob.>α50,
for i in eachindex(vars)
    for j in eachindex(vars)
        pl = scatter(getproperty(table, vars[j]), getproperty(table, vars[i]);
            markeralpha=0.15, markerstrokewidth=0, 
            colorbar_entry=false,
            c = cmap,
            marker_z,
            xscale = (vars[j] ∈ [:Tact] ? :identity : :log10),
            yscale = (vars[i] ∈ [:Tact] ? :identity : :log10),
            xticks = ticks_dict[vars[j]],
            yticks = ticks_dict[vars[i]],
            # xlabel="$(vars[j])", ylabel="$(vars[i])", label="",
            xlabel="\$$(replace(string(vars[j]), r"^(.)(.*)" => s"\1_\\mathrm{\2}"))\$\n", 
            ylabel="\$$(replace(string(vars[i]), r"^(.)(.*)" => s"\1_\\mathrm{\2}"))\$\n", 
            # yguidefontrotation=-90,
            label="",
            right_margin=-5Plots.px,
            top_margin=-5Plots.px,
            unitformat=(l,u)->l*"["*latexify(u)*"]",
            framestyle=:box,
            )
        scatter!([best_q[j]], [best_q[i]], label="", marker=:star, ms=10, c=:black)
        plotsd[(vars[j],vars[i])] = pl
        if j != 1
            plot!(ylabel="", yticks=(ticks_dict[vars[i]], []), left_margin=-5Plots.px)
        # else
        #     plot!(left_margin=50Plots.px)
        end
        if i != 8
            plot!(xlabel="", xticks=(ticks_dict[vars[j]], []), bottom_margin=-5Plots.px)
        end
        if j == 5
            plot!(left_margin=0Plots.px, right_margin=10Plots.px)
        end
        # Top row and rightmost row not generated at all, to keep the rest of the grid in order
        if i == 1 || j == 8
            continue

        # On or above the diagonal, create an empty plot
        elseif i <= j 
            
            # Fill one of the empty squares with a colorbar
            if i == 5 && j == 6
                cb = scatter(
                    fill(NaN, length(table)), fill(NaN, length(table));
                    label="",
                    # cmap = cgrad(:isoluminant_cgo_70_c39_n256),
                    # marker_z = exp.(table.sqerr),
                    c = cmap,
                    marker_z,
                    colorbar_ticks = (collect(extrema(table.prob)), ["High probability", "Low probability"]),
                    showaxis=false, grid=false,
                    margins = -50Plots.px
                )
                Plots.annotate!(cb, 5.0, 1.2, "Loss \$L(\\theta)\$")
                push!(plotsv, cb)
            else
            # This margin has an effect on the others, apparently?...
                push!(plotsv, plot(showaxis=false, grid=false, margins=-50Plots.px), )
            end
            continue
        end
        push!(plotsv, pl)
    end
end
plot(plotsv..., layout=(7,7), size=(1400,1400))
end
savefig(plotsdir("mcmc_cornerplot.png"))