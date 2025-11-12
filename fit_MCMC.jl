
include("packages.jl")
include("utilities.jl")
include("priors.jl")
include("proposal_functions.jl")
include("sampling_functions.jl")
include("target_functions.jl")

#' Fit BSA Model
#'
#' @param y data
#' @param n_iter number of posterior samples
#' @param theta0 parameter initializations
#' @param hyperparam hyperparameters
#' @param pinned_point pinned point for identifiability of structural signal
#' @param pinned_value value of f at the pinned point


# Funzione per il fitting del modello RPAGP (Random Process Approximate GP)
function fit_model(tt, K, dat, theta0, n_iter, hyperparam)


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
            :tau => ones(N), #viene aggiornata sono quella di chan_ar[1] ma per comodità creiamo dizionario cosi
            :rho => 1,
            :phi => 1,
            :gamma => ones(N),
            :h => 1,
        )
    end

    chain_adaptive[1] = Dict{Int64, Dict{Any,Any}}()
    for k in 1:K
        chain_adaptive[1][k] = Dict(
            
            :tau_proposal_sd => hyperparam[:tau_proposal_sd]*ones(N), #viene aggiornata sono quella di chan_ar[1] ma per comodità creiamo dizionario cosi
            :rho_proposal_sd => hyperparam[:rho_proposal_sd],
            :phi_proposal_sd => hyperparam[:phi_proposal_sd],
            :gamma_proposal_sd => hyperparam[:gamma_proposal_sd]*ones(N),
            :h_proposal_sd => hyperparam[:h_proposal_sd],
        )
    end


    dist = euclid_dist(dat[:staz_coords][:, 1], dat[:staz_coords][:, 2], N)
    

    # Inizializzazione della prima iterazione della catena
    chain[1] = deepcopy(theta0)
    chain_sigma2_c[1] = [var(dat[:y][:,c,:]) for c in 1:C]
    chain_delta[1] = ones(K) #inizializzo chain_delta

    for k in 1:K
        chain[1][k][:Sigma_f] = sq_exp_kernel(tt, chain[1][k][:rho]) #toeplitz matrix 
        chain[1][k][:Sigma_f_inv] = trench(chain[1][k][:Sigma_f])    #toeplitz matrix fast inversion
        chain[1][k][:f] = sample_f_k(tt, chain[1][k])
        chain[1][k][:Sigma_gamma] = get_Sigma_gamma(dist, chain[1][k][:phi])
        chain[1][k][:gamma] = rand(MvNormal(zeros(N), chain[1][k][:Sigma_gamma]))
        chain[1][k][:inv_eta] = 1 ./ prod(chain_delta[1][1:k]) #inizializzo eta (chiamo eta direttamente il fattore moltiplicativo e non il suo inverso per ragioi di comodità)
        chain[1][k][:g] = get_mu_g_matrix(tt, chain[1][k])
    end 
    
    chain_y[1] = sample_y_post(chain[1], chain_sigma2_c[1], N, C, T)
    
    start = time()
    # Iterazioni
    for iter in 2:n_iter

        if (iter/n_iter*100) % 10 == 0.0
            println(" ...", floor(Int, (iter / n_iter) * 100), "%")
        end
        #println(iter)

        chain_ar[iter]=deepcopy(chain_ar[iter-1])
        chain_adaptive[iter]=deepcopy(chain_adaptive[iter-1])

        #update proposal_sd
        if (iter-1) % B == 0.0

            chain_adaptive[iter]=get_adaptive_parameters(get_ar_batch(chain_ar, iter, K, N, C, B),chain_adaptive[iter-1], K, N, C, iter)
       
        end



        curr = deepcopy(chain[iter - 1])
        chain_sigma2_c[iter] = sample_sigma2_c(curr, dat[:y], hyperparam)
        tau_new, chain_ar[iter][1][:tau] = sample_tau(tt, curr, hyperparam, chain_adaptive[iter][1])
        chain_delta[iter] = sample_delta(chain_delta[iter-1], curr, hyperparam) #sampling dei delta to be implemented
        #chain_delta[iter] = chain_delta[iter-1]

        for k in 1:K
            curr[k][:inv_eta] = (1 ./ prod(chain_delta[iter][1:k])) 
            curr[k][:tau] = tau_new
            for i in 1:N
                curr[k][:g][i,:] = sample_g_ik(i, k, tt, dat[:y], curr, chain_sigma2_c[iter])
            end
            curr[k][:h], chain_ar[iter][k][:h] = sample_h_k(k, dat[:y], chain_sigma2_c[iter], curr, hyperparam, chain_adaptive[iter][k])
            curr[k][:f] = sample_f_k(tt, curr[k])
            curr[k][:beta] = sample_beta_k(curr[k], dat[:X])
            curr[k][:gamma], chain_ar[iter][k][:gamma] = sample_gamma_k(tt, curr[k], dat[:X], hyperparam, chain_adaptive[iter][k])
            curr[k][:phi], curr[k][:Sigma_gamma], chain_ar[iter][k][:phi] = sample_phi_k(dist, dat[:X], curr[k], hyperparam, chain_adaptive[iter][k])
            #curr[k][:rho], curr[k][:Sigma_f], curr[k][:Sigma_f_inv], chain_ar[iter][k][:rho] = sample_rho_k(tt, curr[k], hyperparam, chain_adaptive[iter][k])
        end


        chain[iter] = deepcopy(curr)
        
        
        # Registrazione dei campioni dell'iterazione corrente
        chain_y[iter] = sample_y_post(curr, chain_sigma2_c[iter], N, C, T)
        
        #calcolo acceptance rate
        chain_ar[iter] = compute_acceptance_rate(chain_ar, iter, K, N, C)

    end

    
    println("\n")
    fine = time()
    # Stampa del tempo di esecuzione
    runtime = fine - start
    println("Tempo di esecuzione: ", runtime)

    # Restituzione del risultato come dizionario
    return Dict(
        :chain => chain,
        :chain_y => chain_y,
        :chain_sigma2_c => chain_sigma2_c,
        :runtime => runtime,
        :chain_acceptance_rate => chain_ar,
        :chain_adaptive_parameters => chain_adaptive,
        :chain_delta => chain_delta
    )
end