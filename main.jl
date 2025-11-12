include("packages.jl")
include("utilities.jl")
include("fit_MCMC.jl")
include("priors.jl")
include("proposal_functions.jl")
include("sampling_functions.jl")
include("target_functions.jl")
include("simulated_data.jl")
include("adaptive_parameters.jl")


# Set a fixed seed
seed = 12101997

df = CSV.read("./FinalStations.csv", DataFrame; delim=',')


# Parametri
K_true = 2  #numero di fonti
N = 32 #numero di siti
T = 40 #365
C = 6 # numero di inquinanti
    
    
# generating simulated data
tt, dat, theta_true = simulate_data(df, seed, N, C, T, K_true)


    
K=2

####################################################################################

# Iperparametri per MCMC
hyperparam = Dict(
    # prior
    :tau_prior_sd => sqrt(3), 
    # :rho_prior_shape => 2.0, 
    # :rho_prior_scale => 0.2,
    :phi_prior_shape => 100.0,    #2.0,
    :phi_prior_scale => 3.0,  #0.002,
    :delta_1_prior_shape => 10,
    :delta_1_prior_scale => 1,
    :delta_prior_shape => 20,
    :delta_prior_scale => 1,
    :prior_h_alpha0 => ones(C),
    :prior_sc_a => [2+0.5*var(dat[:y][:,c,:])^2 for c in 1:C],
    :prior_sc_b => [var(dat[:y][:,c,:])+0.5*var(dat[:y][:,c,:])^3 for c in 1:C],
    #proposal
    # :tau_proposal_sd => 0.01,
    # :rho_proposal_sd => 0.01, 
    :phi_proposal_sd => 0.01,
    :gamma_proposal_sd => 0.01,
    :h_proposal_sd => 0.01
)
    
    
theta0 = Dict{Int64, Dict{Any,Any}}()
for k in 1:K
    theta0[k] = Dict(
        :rho => 0.3,
        :phi => 350.0, #1/500.0,
        :beta => zeros(4),
        :tau => zeros(N),
        #:tau => theta_true[k][:tau],
        :gamma => zeros(N),
        :Sigma_gamma => I(N),
        :h =>  ones(C)./C,
        :f => zeros(T),
        :g => zeros(N, T),
        :Sigma_f => I(T),
        :Sigma_f_inv => I(T),
        :inv_eta => 1
    )
end



# Iterazioni di MCMC
n_iter = 1000

Random.seed!(seed)
results = fit_model(tt, K, dat, theta0, n_iter, hyperparam)

# Export MCMC otput as disctionary 
save("MCMC_fit_15000_delta.jld2", "data", results)

