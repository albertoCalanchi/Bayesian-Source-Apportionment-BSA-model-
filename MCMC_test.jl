include("packages.jl")
include("utilities.jl")
include("fit_MCMC.jl")
include("priors.jl")
include("proposal_functions.jl")
include("sampling_functions.jl")
include("target_functions.jl")
include("simulated_data.jl")
include("adaptive_parameters.jl")

#' Fit BSA Model
#'
#' @param y data
#' @param n_iter number of posterior samples
#' @param theta0 parameter initializations
#' @param hyperparam hyperparameters
#' @param pinned_point pinned point for identifiability of structural signal
#' @param pinned_value value of f at the pinned point


# theta0_test = deepcopy(theta_true)
# K_true = 2
# K = 3
# for k in 1:K_true
#     theta0_test[k][:g] = zeros(N, T)
#     theta0_test[k][:h] = ones(C)./C
#     theta0_test[k][:beta] = zeros(4)
#     theta0_test[k][:tau] = zeros(N)
#     theta0_test[k][:gamma] = zeros(N)
#     theta0_test[k][:Sigma_gamma] = I(N)
#     theta0_test[k][:phi] = 1/500.0
#     theta0_test[k][:f] = zeros(T)
#     theta0_test[k][:rho] = 0.3
#     theta0_test[k][:Sigma_f] = I(T)
#     theta0_test[k][:Sigma_f_inv] = I(T)
#     theta0_test[k][:inv_eta] = 1
# end
# Set a fixed seed
seed = 12101997

df = CSV.read("./FinalStations.csv", DataFrame; delim=',')


# Parametri
K_true = 2  #numero di fonti
N = 32 #numero di siti
T = 40 #180
C = 6 # numero di inquinanti
    
    
# generating simulated data
tt, dat, theta_true = simulate_data(df, seed, N, C, T, K_true)

####################################################################################

# Iperparametri per MCMC
hyperparam = Dict(
    # prior
    :tau_prior_sd => sqrt(3), 
    # :rho_prior_shape => 2.0, 
    # :rho_prior_scale => 0.2,
    :phi_prior_shape => 100.0, 
    :phi_prior_scale => 4.0,  #3.0,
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


    
K=10

theta0_test = Dict{Int64, Dict{Any,Any}}()
for k in 1:K
    theta0_test[k] = Dict(
        :rho => 0.1,   #0.3,
        :phi => 400.0,   #350.0,
        :beta => zeros(4),
        #:tau => zeros(N),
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


# Funzione per il fitting del modello RPAGP (Random Process Approximate GP)


function fit_test_model(tt, K, dat, theta0, n_iter, hyperparam)

    N = size(dat[:y], 1) #32
    C = size(dat[:y], 2) #6
    T = size(dat[:y], 3) #365

    B = 50 #adaptive batch size

    # Inizializzazione delle catene
    chain = Vector{Any}(undef, n_iter)
    chain_y = Vector{Any}(undef, n_iter)
    chain_sigma2_c = Vector{Any}(undef, n_iter)
    chain_delta = Vector{Any}(undef,n_iter) #creo chain_delta
    chain_ar = Vector{Any}(undef, n_iter) #contains evolution of acceptance rate of adaptive parameters
    chain_adaptive = Vector{Any}(undef, n_iter) #contains evolution proposal parameters

    chain_ar[1] = Dict{Int64, Dict{Any,Any}}()
    for k in 1:K
        chain_ar[1][k] = Dict(
            #:tau => ones(N), #viene aggiornata sono quella di chain_ar[1] ma per comodità creiamo dizionario cosi
            #:rho => 1,
            :phi => 1,
            :gamma => ones(N),
            :h => 1,
        )
    end

    chain_adaptive[1] = Dict{Int64, Dict{Any,Any}}()
    for k in 1:K
        chain_adaptive[1][k] = Dict(
            #:tau_proposal_sd => hyperparam[:tau_proposal_sd]*ones(N), #viene aggiornata sono quella di chan_ar[1] ma per comodità creiamo dizionario cosi
            #:rho_proposal_sd => hyperparam[:rho_proposal_sd],
            :phi_proposal_sd => hyperparam[:phi_proposal_sd],
            :gamma_proposal_sd => hyperparam[:gamma_proposal_sd]*ones(N),
            :h_proposal_sd => hyperparam[:h_proposal_sd],
        )
    end



    dist = euclid_dist(dat[:staz_coords][:, 1], dat[:staz_coords][:, 2], N)


    # Inizializzazione della prima iterazione della catena
    chain[1] = deepcopy(theta0)
    chain_sigma2_c[1] = [var(dat[:y][:,c,:]) for c in 1:C] 
    #chain_sigma2_c[1] = dat[:sigma2_c]
    chain_delta[1] = ones(K) #inizializzo chain_delta

    for k in 1:K
        chain[1][k][:Sigma_f] = sq_exp_kernel(tt, chain[1][k][:rho]) #toeplitz matrix 
        #chain[1][k][:Sigma_f] = matrix_AR(tt, chain[1][k][:rho])
        chain[1][k][:Sigma_f_inv] = trench(chain[1][k][:Sigma_f])    #toeplitz matrix fast inversion
        chain[1][k][:f] = new_sample_f_k(k, tt, dat[:y], chain[1], chain_sigma2_c[1])
        chain[1][k][:g] = get_mu_g_matrix(tt, chain[1][k])
        chain[1][k][:Sigma_gamma] = get_Sigma_gamma(dist, chain[1][k][:phi])
        chain[1][k][:inv_eta] = 1 / prod(chain_delta[1][1:k]) #inizializzo eta (chiamo eta direttamente il fattore moltiplicativo e non il suo inverso per ragioi di comodità)
    end 

    chain_y[1] = sample_y_post(chain[1], chain_sigma2_c[1], N, C, T)

    start = time()
    # Iterazioni
    for iter in 2:n_iter

        if (iter/n_iter*100) % 10 == 0.0
            println(" ...", floor(Int, (iter / n_iter) * 100), "%")
        end
    
        chain_ar[iter]=deepcopy(chain_ar[iter-1])
        chain_adaptive[iter]=deepcopy(chain_adaptive[iter-1])

        #update proposal_sd
        if (iter-1) % B == 0.0
            chain_adaptive[iter]=get_adaptive_parameters(get_ar_batch(chain_ar, iter, K, N, C, B),chain_adaptive[iter-1], K, N, C, iter)
        end

        current = deepcopy(chain[iter - 1])
        # shrinkage
        if (iter % 500) == 0.0
            K_new = deepcopy(K)
            for k in 1:K
                f_med = [median([chain[i][k][:f][num] for i in (iter-499):(iter-1)]) for num in 1:T]
                if all(<=(0.5), abs.(f_med))
                    K_new = K_new-1
                    delete!(current,k)
                end
            end
            println("new value K:", K_new)
            K=K_new
        end

        #chain_sigma2_c[iter] = deepcopy(chain_sigma2_c[iter-1])
        chain_sigma2_c[iter] = sample_sigma2_c(current, dat[:y], hyperparam)

        #chain_delta[iter] = deepcopy(chain_delta[iter-1])
        chain_delta[iter] = sample_delta(chain_delta[iter-1], current, hyperparam) #sampling dei delta to be implemented
        
        #tau_new, chain_ar[iter][1][:tau] = sample_tau(tt, current, hyperparam, chain_adaptive[iter][1])
        

        for k in 1:K
            current[k][:inv_eta] = 1 / prod(chain_delta[iter][1:k]) #aggiorno eta
            #current[k][:tau] = tau_new
            current[k][:f] = new_sample_f_k(k, tt, dat[:y], current, chain_sigma2_c[iter])
            # for i in 1:N
            #     current[k][:g][i,:] = sample_g_ik(i, k, tt, dat[:y], current, chain_sigma2_c[iter])
            # end
            current[k][:h], chain_ar[iter][k][:h] = sample_h_k(k, dat[:y], chain_sigma2_c[iter], current, hyperparam, chain_adaptive[iter][k])
            current[k][:beta] = sample_beta_k(current[k], dat[:X])
            current[k][:gamma], chain_ar[iter][k][:gamma] = new_sample_gamma_k(tt, k, dat[:y], current, chain_sigma2_c[iter], dat[:X], chain_adaptive[iter][k])
            current[k][:phi], current[k][:Sigma_gamma], chain_ar[iter][k][:phi] = sample_phi_k(dist, dat[:X], current[k], hyperparam, chain_adaptive[iter][k])
            #current[k][:rho], current[k][:Sigma_f], current[k][:Sigma_f_inv], chain_ar[iter][k][:rho] = sample_rho_k(tt, current[k], hyperparam, chain_adaptive[iter][k])
            current[k][:g] = get_mu_g_matrix(tt, current[k])
        end


        chain[iter] = deepcopy(current)
        
        
        # Registrazione dei campioni dell'iterazione corrente
        chain_y[iter] = sample_y_post(current, chain_sigma2_c[iter], N, C, T)
        
        #calcolo acceptance rate
        chain_ar[iter] = compute_acceptance_rate(chain_ar, iter, K, N, C)

    end


    println("\n")
    fine = time()
    # Stampa del tempo di esecuzione
    runtime = fine - start
    println("Tempo di esecuzione: ", runtime)

    # Restituzione del risultato come dizionario
    idx_thinning = collect(15:15:n_iter)
    return Dict(
        :chain => chain[idx_thinning],
        :chain_y => chain_y[idx_thinning],
        :chain_sigma2_c => chain_sigma2_c[idx_thinning],
        :runtime => runtime,
        :chain_acceptance_rate => chain_ar[idx_thinning],
        :chain_adaptive_parameters => chain_adaptive[idx_thinning],
        :chain_delta => chain_delta[idx_thinning]
    )
end

n_iter = 150000

Random.seed!(seed)
results = fit_test_model(tt, K, dat, theta0_test, n_iter, hyperparam)


#save("MCMC_fit_40gg_10k.jld2", "data", results)
save("MCMC_fit_180gg_10k.jld2", "data", results)