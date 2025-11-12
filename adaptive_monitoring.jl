k = 1 #source
i = 9 #site

#monitoring acceptance rate
print_acceptance_rate_tau(results[:chain_acceptance_rate],i)

print_acceptance_rate_gamma(results[:chain_acceptance_rate],k,i)

print_acceptance_rate_rho(results[:chain_acceptance_rate],k)

print_acceptance_rate_phi(results[:chain_acceptance_rate],k)

print_acceptance_rate_h(results[:chain_acceptance_rate], k)

k=1
#monitoring standard deviation of proposal
print_adaptive_gamma_sd(results[:chain_adaptive_parameters],k,i)

print_adaptive_tau_sd(results[:chain_adaptive_parameters],i)

print_adaptive_rho_sd(results[:chain_adaptive_parameters],k)

print_adaptive_phi_sd(results[:chain_adaptive_parameters],k)

using Distributions
using Plots

# Imposta i parametri della distribuzione Gamma
α = 100   # shape parameter
θ = 3     # scale parameter

# Crea la distribuzione Gamma
gamma_dist = Gamma(α, θ)

# Genera valori per l'asse x (evitando x=0 per evitare problemi con α < 1)
x = range(0.0001, 500, length=1000)

# Calcola la densità di probabilità (PDF) per ciascun x
pdf_values = pdf.(gamma_dist, x)

# Crea il plot
plot(x, pdf_values, 
     label="Gamma(α=0.02, θ=1)", 
     title="Distribuzione Gamma", 
     xlabel="x", 
     ylabel="Densità di probabilità",
     linewidth=2,
     color=:blue)

# Aggiungi una griglia per migliore leggibilità
plot!(grid=true)

# Opzionale: imposta limiti agli assi per visualizzazione migliore
plot!(xlim=(0, 5), ylim=(0, 5))