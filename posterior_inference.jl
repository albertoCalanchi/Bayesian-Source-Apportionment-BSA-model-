
include("packages.jl")
using LaTeXStrings

# Loading the MCMC samples
results=load("MCMC_fit_40gg_10k.jld2")["data"]

# Setting the burn-in
n_iter = length(results[:chain])
burn_in = Int(0.6*n_iter)  # Calcolare il burn-in (primo 60%)
#burn_in = 1

it_max_k = zeros(K)
for it in 1:n_iter
    for k in 1:K
        it_max_k[k] += haskey(results[:chain][it],k)
    end
end
it_max_k = Int.(it_max_k)







# betas
k=1
p_beta = Plots.Plot{Plots.GRBackend}[]
for num in 1:4
    p_beta_curr = plot()  # Inizializza il grafico
    plot!(burn_in:n_iter, [results[:chain][i][k][:beta][num] for i in burn_in:n_iter])
    plot!([burn_in,n_iter], [theta_true[2][:beta][num], theta_true[2][:beta][num]])
    push!(p_beta, p_beta_curr)
end
plot(p_beta...)


# Posterior 95% CIs for covariates (no intercept)
k=2
xx = 2:4
beta_CI = plot()
plot!(xx.+0.2, [quantile([results[:chain][i][k][:beta][num] for i in burn_in:n_iter], 0.975) for num in 2:4], seriestype=:scatter, shape=:hline, mc=:darkorange1, ms=5, markerstrokewidth=3, label="")
plot!(xx.+0.2, [quantile([results[:chain][i][k][:beta][num] for i in burn_in:n_iter], 0.025) for num in 2:4], seriestype=:scatter, shape=:hline, mc=:darkorange1, ms=5, markerstrokewidth=3, label="")
for num in 2:4
    lower = quantile([results[:chain][i][k][:beta][num] for i in burn_in:n_iter], 0.025)
    upper = quantile([results[:chain][i][k][:beta][num] for i in burn_in:n_iter], 0.975)
    plot!([num+0.2, num+0.2], [lower, upper], line=:darkorange1,  markerstrokewidth=3, ribbon=false, label="", lw=2)
end
plot!(xx.+0.2, [median([results[:chain][i][k][:beta][num] for i in burn_in:n_iter]) for num in 2:4], seriestype=:scatter, mc=:darkorange1, ms=4, label=L"\beta_1"*" posterior median")
plot!(xx.+0.2, [theta_true[1][:beta][num] for num in 2:4], seriestype=:scatter, mc=:black, shape=:xcross, markerstrokewidth=2.5, ms=5, label="")
#plot!(xlabel="pollutant c", ylabel="sigma2", title="Intervalli di credibilità per sigma2", legend=:bottomright)
k=1
xx = 2:4
plot!(xx.-0.2, [quantile([results[:chain][i][k][:beta][num] for i in burn_in:n_iter], 0.975) for num in 2:4], seriestype=:scatter, shape=:hline, mc=:deepskyblue, ms=5, markerstrokewidth=3, label="")
plot!(xx.-0.2, [quantile([results[:chain][i][k][:beta][num] for i in burn_in:n_iter], 0.025) for num in 2:4], seriestype=:scatter, shape=:hline, mc=:deepskyblue, ms=5, markerstrokewidth=3, label="")
for num in 2:4
    lower = quantile([results[:chain][i][k][:beta][num] for i in burn_in:n_iter], 0.025)
    upper = quantile([results[:chain][i][k][:beta][num] for i in burn_in:n_iter], 0.975)
    plot!([num-0.2, num-0.2], [lower, upper], line=:deepskyblue,  markerstrokewidth=3, ribbon=false, label="", lw=2)
end
plot!(xx.-0.2, [median([results[:chain][i][k][:beta][num] for i in burn_in:n_iter]) for num in 2:4], seriestype=:scatter, mc=:deepskyblue, ms=4, label=L"\beta_2"*" posterior median")
plot!(xx.-0.2, [theta_true[2][:beta][num] for num in 2:4], seriestype=:scatter, mc=:black, shape=:xcross, markerstrokewidth=2.5, ms=5, label="True value")
plot!(xx[1:2].+0.5, seriestype="vline", linestyle=:dash, line=:grey40, label="")
plot!(xticks=(xx,["Urban Area"; "Suburban Area"; "Elevation"]))
beta_CI
plot!(size=(600,300))
savefig(beta_CI, "plot_beta.pdf")





# rho
p_rho = plot()  # Inizializza il grafico
plot!(burn_in:n_iter, [results[:chain][i][k][:rho] for i in burn_in:n_iter])
plot!([burn_in,n_iter], [theta_true[k][:rho], theta_true[k][:rho]])




# phi
p_phi = plot()  # Inizializza il grafico
plot!(burn_in:n_iter, [results[:chain][i][k][:phi] for i in burn_in:n_iter])
plot!([burn_in,n_iter], [theta_true[k][:phi], theta_true[k][:phi]])






# gammas
p_gamma = Plots.Plot{Plots.GRBackend}[]
for num in 1:N
    p_gamma_curr = plot()  # Inizializza il grafico
    plot!(burn_in:n_iter, [results[:chain][i][k][:gamma][num] for i in burn_in:n_iter])
    plot!([burn_in,n_iter], [theta_true[2][:gamma][num], theta_true[2][:gamma][num]])
    push!(p_gamma, p_gamma_curr )
end
plot(p_gamma[1:9]...)
plot(p_gamma[10:18]...)
plot(p_gamma[19:27]...)
plot(p_gamma[28:32]...)
plot(p_gamma[5])


p_gamma = plot()
plot!(1:N, [median([results[:chain][i][k][:gamma][num] for i in burn_in:n_iter]) for num in 1:N], seriestype=:scatter, label="Mediana", ms=3, mc=:black)
for num in 1:N
    lower = quantile([results[:chain][i][k][:gamma][num] for i in burn_in:n_iter], 0.025)
    upper = quantile([results[:chain][i][k][:gamma][num] for i in burn_in:n_iter], 0.975)
    plot!([num, num], [lower, upper], line=:blue, label="", lw=0.5, alpha=0.7)
end
plot!(1:N, [quantile([results[:chain][i][k][:gamma][num] for i in burn_in:n_iter], 0.975) for num in 1:N], seriestype=:scatter, mc=:blue, ms=1, label="97.5% quantile")
plot!(1:N, [quantile([results[:chain][i][k][:gamma][num] for i in burn_in:n_iter], 0.025) for num in 1:N], seriestype=:scatter, mc=:blue, ms=1, label="2.5% quantile")
plot!(1:N, [theta_true[2][:gamma][num] for num in 1:N], seriestype=:scatter, mc=:red, ms=4, label="Valore vero", shape=:xcross)
plot!(xlabel="sito i", ylabel="γ", title="Intervalli di credibilità per γ_$k", legend=:topleft)

p_gamma



# # tau
# p_tau = Plots.Plot{Plots.GRBackend}[]
# for num in 1:N
#     p_tau_curr = plot()  # Inizializza il grafico
#     plot!(burn_in:n_iter, [results[:chain][i][k][:tau][num] for i in burn_in:n_iter])
#     plot!([burn_in,n_iter], [theta_true[k][:tau][num], theta_true[k][:tau][num]])
#     push!(p_tau, p_tau_curr )
# end
# plot(p_tau[1:9]...)
# plot(p_tau[10:18]...)
# plot(p_tau[19:27]...)
# plot(p_tau[28:32]...)
# plot(p_tau[1])


# f
k=1
num = 15
p_f = plot()  # Inizializza il grafico
plot!(burn_in:n_iter, [results[:chain][i][k][:f][num] for i in burn_in:n_iter])
plot!([burn_in,n_iter], [theta_true[2][:f][num], theta_true[2][:f][num]])


k = 1
p_f = plot()  # Inizializza il grafico
plot!(1:T, [median([results[:chain][i][k][:f][num] for i in burn_in:it_max_k[k]]) for num in 1:T], linewidth=2, label="f posterior median")
plot!(1:T, [quantile([results[:chain][i][k][:f][num] for i in burn_in:it_max_k[k]], 0.025) for num in 1:T], linestyle=:dash, linecolor=:blue,  label="f posterior 95% CIs")
plot!(1:T, [quantile([results[:chain][i][k][:f][num] for i in burn_in:it_max_k[k]], 0.975) for num in 1:T], linestyle=:dash, linecolor=:blue, label=missing)
plot!(1:T, theta_true[2][:f], linecolor=:red,  label="true f")

# standardizzo
k=1
p_f = plot()  # Inizializza il grafico
f_med = [median([results[:chain][i][k][:f][num] for i in burn_in:n_iter]) for num in 1:T]
plot!(1:T, f_med  ./ norm(f_med ,2))
plot!(1:T, [quantile([results[:chain][i][k][:f][num] for i in burn_in:n_iter], 0.025) for num in 1:T]./ norm(f_med ,2), linestyle=:dash, linecolor=:blue)
plot!(1:T, [quantile([results[:chain][i][k][:f][num] for i in burn_in:n_iter], 0.975) for num in 1:T]./ norm(f_med ,2), linestyle=:dash, linecolor=:blue)
plot!(1:T, theta_true[2][:f]./ norm(theta_true[2][:f] ,2), linecolor=:red)

# gamma std
p_gamma = plot()
plot!(1:N, [median([results[:chain][i][k][:gamma][num] for i in burn_in:n_iter]) for num in 1:N] .+ log(norm(f_med ,2)), seriestype=:scatter, ms=5)
plot!(1:N, [quantile([results[:chain][i][k][:gamma][num] for i in burn_in:n_iter], 0.975) for num in 1:N] .+ log(norm(f_med ,2)), seriestype=:scatter, mc=:blue, ms=2)
plot!(1:N, [quantile([results[:chain][i][k][:gamma][num] for i in burn_in:n_iter], 0.025) for num in 1:N] .+ log(norm(f_med ,2)), seriestype=:scatter, mc=:blue, ms=2)
plot!(1:N, [theta_true[2][:gamma][num] for num in 1:N] .+ log(norm(theta_true[2][:f] ,2)), seriestype=:scatter, mc=:red, ms=3)







# Posterior 95% CIs for g_ki(t)
p_g = Plots.Plot{Plots.GRBackend}[]
for staz in 1:N
    p_g_curr = plot(legend=false)
    plot!(1:T, [median([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter]) for num in 1:T], linewidth=2, label="g_$staz posterior median")
    plot!(1:T, [quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.025) for num in 1:T], linestyle=:dash, linecolor=:blue, label="g_$staz posterior 95% CIs")
    plot!(1:T, [quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.975) for num in 1:T], linestyle=:dash, linecolor=:blue, label=missing)
    plot!(1:T, theta_true[2][:g][staz,:], linecolor=:red, label="true g_$staz")
    push!(p_g, p_g_curr)
end

plot!(p_g[1:9]...)
plot(p_g[10:18]...)
plot(p_g[19:26]...)

#plot x poster
plot(p_g[1])
staz=2
plot!(1:T, [median([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter]) for num in 1:T], linewidth=2, label="g_$staz posterior median")
plot!(1:T, [quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.025) for num in 1:T], linestyle=:dash, linecolor=:blue, label="g_$staz posterior 95% CIs")
plot!(1:T, [quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.975) for num in 1:T], linestyle=:dash, linecolor=:blue, label=missing)
plot!(1:T, theta_true[2][:g][staz,:], linecolor=:red, label="true g_$staz")
staz=3
plot!(1:T, [median([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter]) for num in 1:T], linewidth=2, label="g_$staz posterior median")
plot!(1:T, [quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.025) for num in 1:T], linestyle=:dash, linecolor=:blue, label="g_$staz posterior 95% CIs")
plot!(1:T, [quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.975) for num in 1:T], linestyle=:dash, linecolor=:blue, label=missing)
plot!(1:T, theta_true[2][:g][staz,:], linecolor=:red, label="true g_$staz")

#plotting ribbons
k=1
p_gk1 = plot(legend=false, title=L"k = 2")
staz=1
xxqt = [1:T; reverse(1:T)]
yyqt = [[quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.025) for num in 1:T]; 
        reverse([quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.975) for num in 1:T])]
plot!(xxqt, yyqt, st=:shape, fc=:orange, lw=0.1, seriesalpha=0.4, label=false)
plot!(1:T, [median([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter]) for num in 1:T], linecolor=:darkorange1, linewidth=2, label=L"g_{%$(staz) 2}(t)"*" posterior median")
plot!(1:T, theta_true[2][:g][staz,:], linecolor=:black, linestyle=:dash, label="")
staz=2
xxqt = [1:T; reverse(1:T)]
yyqt = [[quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.025) for num in 1:T]; 
        reverse([quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.975) for num in 1:T])]
plot!(xxqt, yyqt, st=:shape, fc=:blues, lw=0.1, seriesalpha=0.7, label=false)
plot!(1:T, [median([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter]) for num in 1:T], linecolor=:dodgerblue, linewidth=2, label=L"g_{%$(staz) 2}(t)"*" posterior median")
plot!(1:T, theta_true[2][:g][staz,:], linecolor=:black, linestyle=:dash, label="")
staz=3
xxqt = [1:T; reverse(1:T)]
yyqt = [[quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.025) for num in 1:T]; 
        reverse([quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.975) for num in 1:T])]
plot!(xxqt, yyqt, st=:shape, fc=:olivedrab2, lw=0.1, seriesalpha=0.5, label=false)
plot!(1:T, [median([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter]) for num in 1:T], linecolor=:olivedrab, linewidth=2, label=L"g_{%$(staz) 2}(t)"*" posterior median")
plot!(1:T, theta_true[2][:g][staz,:], linecolor=:black, linestyle=:dash, label=L"g_{i2}(t)"*" true value")


k=2
p_gk2 = plot(legend=:bottomright, title=L"k = 1")
staz=1
xxqt = [1:T; reverse(1:T)]
yyqt = [[quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.025) for num in 1:T]; 
        reverse([quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.975) for num in 1:T])]
plot!(xxqt, yyqt, st=:shape, fc=:orange, lw=0.1, seriesalpha=0.4, label=false)
plot!(1:T, [median([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter]) for num in 1:T], linecolor=:darkorange1, linewidth=2, label=L"g_{%$(staz) k}(t)"*" posterior median")
plot!(1:T, theta_true[1][:g][staz,:], linecolor=:black, linestyle=:dash, label="")
staz=2
xxqt = [1:T; reverse(1:T)]
yyqt = [[quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.025) for num in 1:T]; 
        reverse([quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.975) for num in 1:T])]
plot!(xxqt, yyqt, st=:shape, fc=:blues, lw=0.1, seriesalpha=0.7, label=false)
plot!(1:T, [median([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter]) for num in 1:T], linecolor=:dodgerblue, linewidth=2, label=L"g_{%$(staz) k}(t)"*" posterior median")
plot!(1:T, theta_true[1][:g][staz,:], linecolor=:black, linestyle=:dash, label="")
staz=3
xxqt = [1:T; reverse(1:T)]
yyqt = [[quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.025) for num in 1:T]; 
        reverse([quantile([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter], 0.975) for num in 1:T])]
plot!(xxqt, yyqt, st=:shape, fc=:olivedrab2, lw=0.1, seriesalpha=0.5, label=false)
plot!(1:T, [median([results[:chain][i][k][:g][staz, num] for i in burn_in:n_iter]) for num in 1:T], linecolor=:olivedrab, linewidth=2, label=L"g_{%$(staz) k}(t)"*" posterior median")
plot!(1:T, theta_true[1][:g][staz,:], linecolor=:black, linestyle=:dash, label=L"g_{ik}(t)"*" true value")

pgk = plot([p_gk2,p_gk1]...)
plot!(size=(1000,350))
savefig(pgk, "plot_g.pdf")






# Traceplots for g_ki(t)
p_g_trace = plot() 
staz=1
day=25
plot!(burn_in:n_iter, [results[:chain][i][k][:g][staz,day] for i in burn_in:n_iter])
plot!([burn_in,n_iter], [theta_true[2][:g][staz,day], theta_true[2][:g][staz,day]])





# Traceplots for h_kc
k=2
p_h = Plots.Plot{Plots.GRBackend}[]
for num in 1:C
    p_h_curr = plot()  # Inizializza il grafico
    plot!(burn_in:n_iter, [results[:chain][i][k][:h][num] for i in burn_in:n_iter])
    plot!([burn_in,n_iter], [theta_true[1][:h][num], theta_true[1][:h][num]])
    push!(p_h, p_h_curr)
end
plot(p_h...)


# Posterior 95% CIs for h_kc
k = 2
xx = 1:C
h_CI = plot()
plot!(xx.+0.2, [quantile([results[:chain][i][k][:h][num] for i in burn_in:n_iter], 0.975) for num in 1:C], seriestype=:scatter, shape=:hline, mc=:darkorange1, ms=5, markerstrokewidth=3, label="")
plot!(xx.+0.2, [quantile([results[:chain][i][k][:h][num] for i in burn_in:n_iter], 0.025) for num in 1:C], seriestype=:scatter, shape=:hline, mc=:darkorange1, ms=5, markerstrokewidth=3, label="")
for num in 1:C
    lower = quantile([results[:chain][i][k][:h][num] for i in burn_in:n_iter], 0.025)
    upper = quantile([results[:chain][i][k][:h][num] for i in burn_in:n_iter], 0.975)
    plot!([num+0.2, num+0.2], [lower, upper], line=:darkorange1, markerstrokewidth=3, ribbon=false, label="", lw=2)
end
plot!(xx.+0.2, [median([results[:chain][i][k][:h][num] for i in burn_in:n_iter]) for num in 1:C], seriestype=:scatter, mc=:darkorange1, ms=4, label=L"h_{1c}"*" posterior median")
plot!(xx.+0.2, [theta_true[1][:h][num] for num in 1:C], seriestype=:scatter, mc=:black, shape=:xcross, markerstrokewidth=2.5, ms=5, label="")
#plot!(xlabel="pollutant c", ylabel="h", title="Intervalli di credibilità per h_$k", legend=:topleft)
k = 1
plot!(xx.-0.2, [quantile([results[:chain][i][k][:h][num] for i in burn_in:n_iter], 0.975) for num in 1:C], seriestype=:scatter, shape=:hline, mc=:deepskyblue, ms=5, markerstrokewidth=3, label="")
plot!(xx.-0.2, [quantile([results[:chain][i][k][:h][num] for i in burn_in:n_iter], 0.025) for num in 1:C], seriestype=:scatter, shape=:hline, mc=:deepskyblue, ms=5, markerstrokewidth=3, label="")
for num in 1:C
    lower = quantile([results[:chain][i][k][:h][num] for i in burn_in:n_iter], 0.025)
    upper = quantile([results[:chain][i][k][:h][num] for i in burn_in:n_iter], 0.975)
    plot!([num-0.2, num-0.2], [lower, upper], line=:deepskyblue, markerstrokewidth=3, ribbon=false, label="", lw=2)
end
plot!(xx.-0.2, [median([results[:chain][i][k][:h][num] for i in burn_in:n_iter]) for num in 1:C], seriestype=:scatter, mc=:deepskyblue, ms=4, label=L"h_{2c}"*" posterior median")
plot!(xx.-0.2, [theta_true[2][:h][num] for num in 1:C], seriestype=:scatter, mc=:black, shape=:xcross, markerstrokewidth=2.5, ms=5, label="True value")
plot!(xx[1:(C-1)].+0.5, seriestype="vline", linestyle=:dash, line=:grey40, label="")
plot!(xticks = (xx, "pollutant ".*string.(1:C)))
h_CI
plot!(size=(850,300))
savefig(h_CI, "plot_h.pdf")



# Traceplots sigma_c
p_sigma = Plots.Plot{Plots.GRBackend}[]
for num in 1:C
    p_sigma_curr = plot()  # Inizializza il grafico
    plot!(burn_in:n_iter, [results[:chain_sigma2_c][i][num] for i in burn_in:n_iter])
    plot!([burn_in,n_iter], [dat[:sigma2_c][num],dat[:sigma2_c][num]])
    push!(p_sigma, p_sigma_curr)
end
plot(p_sigma...)


# Posterior 95% CIs for sigma_c
sigma_CI = plot()
plot!(1:C, [quantile([results[:chain_sigma2_c][i][num] for i in burn_in:n_iter], 0.975) for num in 1:C], seriestype=:scatter, shape=:hline, mc=:deeppink, ms=5, markerstrokewidth=3, label="")
plot!(1:C, [quantile([results[:chain_sigma2_c][i][num] for i in burn_in:n_iter], 0.025) for num in 1:C], seriestype=:scatter, shape=:hline, mc=:deeppink, ms=5, markerstrokewidth=3, label="")
for num in 1:C
    lower = quantile([results[:chain_sigma2_c][i][num] for i in burn_in:n_iter], 0.025)
    upper = quantile([results[:chain_sigma2_c][i][num] for i in burn_in:n_iter], 0.975)
    plot!([num, num], [lower, upper], line=:deeppink,  markerstrokewidth=3, ribbon=false, label="", lw=2)
end
plot!(1:C, [median([results[:chain_sigma2_c][i][num] for i in burn_in:n_iter]) for num in 1:C], seriestype=:scatter, mc=:deeppink, ms=4, label=L"\sigma^2_c"*" posterior median")
plot!(1:C, [dat[:sigma2_c][num] for num in 1:C], seriestype=:scatter, mc=:black, shape=:xcross, markerstrokewidth=2.5, ms=5, label="True value")
#plot!(xlabel="pollutant c", ylabel="sigma2", title="Intervalli di credibilità per sigma2", legend=:bottomright)
sigma_CI

beta_sigma = plot([beta_CI,sigma_CI]...)
plot!(size=(950,300))
savefig(beta_sigma, "plot_beta_sigma.pdf")





# Posterior insample predictive distribution for y_ic(t)
staz = 30 #selct station 1:32
p_y = Plots.Plot{Plots.GRBackend}[]
for comp in 1:C
    p_y_curr = plot()
    plot!(1:T, [median([results[:chain_y][i][staz, comp, num] for i in burn_in:n_iter]) for num in 1:T], label="y_$comp median", linewidth=2)
    plot!(1:T, [quantile([results[:chain_y][i][staz, comp, num] for i in burn_in:n_iter], 0.025) for num in 1:T], linestyle=:dash, linecolor=:blue, label="y_$comp 95% CIs")
    plot!(1:T, [quantile([results[:chain_y][i][staz, comp, num] for i in burn_in:n_iter], 0.975) for num in 1:T], linestyle=:dash, linecolor=:blue, label=missing)
    plot!(1:T, dat[:y][staz, comp, :], linecolor=:red, label="true y_$comp")
    push!(p_y, p_y_curr)
end

plot(p_y...)
plot(p_y[1])



# Shrinkage: eta_k
results[:chain_delta][n_iter]
results[:chain][n_iter][1][:inv_eta]
results[:chain][n_iter][2][:inv_eta]
results[:chain][n_iter][3][:inv_eta]
results[:chain][n_iter][4][:inv_eta]
results[:chain][n_iter][5][:inv_eta]

# Traceplots eta_k
burn_in = 8000
eta_trace = plot(burn_in:n_iter,[results[:chain][i][1][:inv_eta] for i in burn_in:n_iter])
for k in 2:K
    plot!(burn_in:it_max_k[k],[results[:chain][i][k][:inv_eta] for i in burn_in:it_max_k[k]]) 
end
eta_trace 

# Traceplots delta_k
burn_in = 8
delta_trace = plot(burn_in:n_iter,[results[:chain_delta][i][1] for i in burn_in:n_iter])
for k in 2:K
    plot!(burn_in:it_max_k[k],[results[:chain_delta][i][k] for i in burn_in:it_max_k[k]]) 
end
delta_trace



results[:runtime]/60/60
