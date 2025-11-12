include("packages.jl")
include("utilities.jl")
include("fit_MCMC.jl")
include("priors.jl")
include("proposal_functions.jl")
include("sampling_functions.jl")
include("target_functions.jl")
include("simulated_data.jl")
include("adaptive_parameters.jl")


df_true = CSV.read("./true_3days_data.csv", DataFrame; delim=',')
df = CSV.read("./FinalStations.csv", DataFrame; delim=',')




n_iter = 200000
K=10 #Numero di sources da cui si vuole iniziare la catena

#decidere T (massimo 122)
T = 60
C = 6
K_true = 2
# Ottieni i valori unici di SiteName
site_names = unique(df_true.SiteName)
filtered_df = df[in.(df."Local Site Name", Ref(site_names)), :]        #filtra solo le stazioni presenti in df_true
sort!(filtered_df, :"Local Site Name")                     #ordina in ordine alfabetico (come lo sono in df_true)




#preprocessing

N = length(site_names)  # 22
num_cols = size(df_true, 2)          # 9... 6 contaminants+site_name+data+giorno
T_tot = length(unique(df_true.t))     #totale tempi disponibili

# Crea array 3D
matrice_3d = zeros(Float64, N, num_cols-3, T_tot)
#crea dictionary che per ogni stazione contiene gli indici di tempo in cui quella stazione ha misurazioni
Times = Dict{Int, Vector{Int64}}()


# Riempì l'array 3D
for (i, site) in enumerate(site_names)


    sito_df = df_true[df_true.SiteName .== site, :]
    println("dimensione_sito....",size(sito_df,1))
    Times[i] = zeros(Float64, size(sito_df,1))
    

    
    for c in 1:num_cols-3

        count = 1

        for t in sito_df.t

            matrice_3d[i, c, t] = sito_df[count, c+2]
            
            Times[i][count] = Int.(t)
            count = count + 1

        end    

    end
end











#setting hyperparameters


seed = 12101997
# generating simulated data
tt, dat, theta_true = simulate_data(filtered_df, seed, N, C, T, K_true)




for i in 1:N
    
    Times[i] = filter!(x -> x <= T, Times[i])
    #Times[i] = 1:T   #usare per dati simulati
    #deleteat!(Times[i], min(i,T)) #usare se si vuole togliere qualche misurazione simulata
end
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
    :delta_prior_shape => 35,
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






#sostituisco dati generati con dati veri commentare se si vogliono fare test con dati simulati
dat[:y] = matrice_3d[:,:,1:T].+log(10)


function fit_real_data(tt, K, dat, theta0, n_iter, hyperparam, Times, passo)

    N = size(dat[:y], 1) #32
    C = size(dat[:y], 2) #6
    T = size(dat[:y], 3) #365

    B = 50 #adaptive batch size

    # Inizializzazione delle catene
    chain = Vector{Any}(undef, n_iter)
    chain_y = Vector{Any}(undef, n_iter)
    chain_y_unobs = Vector{Any}(undef, n_iter)
    chain_sigma2_c = Vector{Any}(undef, n_iter)
    chain_delta = Vector{Any}(undef,n_iter) #creo chain_delta
    chain_ar = Vector{Any}(undef, n_iter) #contains evolution of acceptance rate of adaptive parameters
    chain_adaptive = Vector{Any}(undef, n_iter) #contains evolution proposal parameters
    chain_k = Vector{Int}(undef, n_iter)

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
    chain_y_unobs[1] = zeros(Float64, N, C, T)

    for i in 1:N, c in 1:C

        chain_y_unobs[1][i,c,Times[i]] = deepcopy(dat[:y][i,c,Times[i]]) 

    end



    for k in 1:K
        chain[1][k][:Sigma_f] = sq_exp_kernel(tt, chain[1][k][:rho], passo) #toeplitz matrix 
        #chain[1][k][:Sigma_f] = matrix_AR(tt, chain[1][k][:rho])
        chain[1][k][:Sigma_f_inv] = trench(chain[1][k][:Sigma_f])    #toeplitz matrix fast inversion
        chain[1][k][:f] = new_sample_f_k(k, tt, chain_y_unobs[1], chain[1], chain_sigma2_c[1])
        chain[1][k][:g] = get_mu_g_matrix(tt, chain[1][k])
        chain[1][k][:Sigma_gamma] = get_Sigma_gamma(dist, chain[1][k][:phi])
        chain[1][k][:inv_eta] = 1 / prod(chain_delta[1][1:k]) #inizializzo eta (chiamo eta direttamente il fattore moltiplicativo e non il suo inverso per ragioi di comodità)
    end 

    chain_y[1] = sample_y_post(chain[1], chain_sigma2_c[1], N, C, T)

    start = time()
    # Iterazioni
    for iter in 2:n_iter
        println(iter)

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
        if (iter % 500) == 0.0 && K > 3 && iter < n_iter/2

            no_deleted_k = Vector{Int64}()
            K_new = deepcopy(K)
            for k in 1:K
                f_med = [median([chain[i][k][:f][num] for i in (iter-499):(iter-1)]) for num in 1:T]
                if all(<=(0.5), (f_med))
                    K_new = K_new-1
                    delete!(current,k)


                end
               
                if !all(<=(0.5), (f_med))
                    push!(no_deleted_k, k)
                    println("nodeleted....",k)
 

                end

            end
            println("new value K:", K_new)

       
            for k in  1:K_new
                if k != no_deleted_k[k]
                    current[k] = current[no_deleted_k[k]]
                    chain_adaptive[iter][k] = chain_adaptive[iter][no_deleted_k[k]]
                    chain_ar[iter][k] = chain_ar[iter][no_deleted_k[k]]
                    println("uaaa")
                end
            end
            if K_new < K
                for k in K_new + 1 : K
                    delete!(current, k)
                    delete!(chain_adaptive[iter], k)
                    delete!(chain_ar[iter], k)
                end
            end
            K = deepcopy(K_new)
               
        end

        chain_k[iter] = K


        #chain_sigma2_c[iter] = deepcopy(chain_sigma2_c[iter-1])
        chain_sigma2_c[iter] = sample_sigma2_c(current, chain_y_unobs[iter-1], hyperparam)

        #chain_delta[iter] = deepcopy(chain_delta[iter-1])
        chain_delta[iter] = sample_delta(chain_delta[iter-1], current, hyperparam) #sampling dei delta to be implemented
        
        #tau_new, chain_ar[iter][1][:tau] = sample_tau(tt, current, hyperparam, chain_adaptive[iter][1])
        

        for k in 1:K
            current[k][:inv_eta] = 1 / prod(chain_delta[iter][1:k]) #aggiorno eta
            #current[k][:tau] = tau_new
            current[k][:f] = new_sample_f_k(k, tt, chain_y_unobs[iter-1], current, chain_sigma2_c[iter])
            # for i in 1:N
            #     current[k][:g][i,:] = sample_g_ik(i, k, tt, dat[:y], current, chain_sigma2_c[iter])
            # end
            current[k][:h], chain_ar[iter][k][:h] = sample_h_k_real(k, chain_y_unobs[iter-1], chain_sigma2_c[iter], current, hyperparam, chain_adaptive[iter][k], Times)
            current[k][:beta] = sample_beta_k(current[k], dat[:X])
            current[k][:gamma], chain_ar[iter][k][:gamma] = new_sample_gamma_k_real(tt, k, chain_y_unobs[iter-1], current, chain_sigma2_c[iter], dat[:X], chain_adaptive[iter][k], Times)
            current[k][:phi], current[k][:Sigma_gamma], chain_ar[iter][k][:phi] = sample_phi_k(dist, dat[:X], current[k], hyperparam, chain_adaptive[iter][k])
            #current[k][:rho], current[k][:Sigma_f], current[k][:Sigma_f_inv], chain_ar[iter][k][:rho] = sample_rho_k(tt, current[k], hyperparam, chain_adaptive[iter][k])
            current[k][:g] = get_mu_g_matrix(tt, current[k])
        end


        chain[iter] = deepcopy(current)
        
        
        # Registrazione dei campioni dell'iterazione corrente
        chain_y[iter] = sample_y_post(current, chain_sigma2_c[iter], N, C, T)
        chain_y_unobs[iter] = deepcopy(chain_y[iter])

        for i in 1:N, c in 1:C

           chain_y_unobs[iter][i,c,Times[i]] = deepcopy(dat[:y][i,c,Times[i]]) 

          # chain_y_unobs[1][i,c,!Times[i]] = chain_y[1][i,c,!Times[i]] 
        end
        
        #calcolo acceptance rate
        chain_ar[iter] = compute_acceptance_rate(chain_ar, iter, K, N, C)

    end


    println("\n")
    fine = time()
    # Stampa del tempo di esecuzione
    runtime = fine - start
    println("Tempo di esecuzione: ", runtime)

    # Restituzione del risultato come dizionario
    idx_thinning = collect(20:20:n_iter)
    return Dict(
        :chain => chain[idx_thinning],
        :chain_y => chain_y[idx_thinning],
        :chain_sigma2_c => chain_sigma2_c[idx_thinning],
        :runtime => runtime,
        :chain_acceptance_rate => chain_ar[idx_thinning],
        :chain_adaptive_parameters => chain_adaptive[idx_thinning],
        :chain_delta => chain_delta[idx_thinning],
        :chain_k => chain_k[idx_thinning]
    )
end
passo=3

results = fit_real_data(tt, K, dat, theta0_test, n_iter, hyperparam, Times, passo)

save("MCMC_fit_real_data.jld2", "data", results)












