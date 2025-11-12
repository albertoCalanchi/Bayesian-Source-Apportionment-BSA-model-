
include("packages.jl")


#' Generate covariance matrix for square exponential kernel.
#'
#' @param t Vector of time points.
#' @param rho Length scale.
#' @param alpha Amplitude.
#' @param nugget Covariance nugget.
function sq_exp_kernel(tt, rho, passo; alpha=1)
    T = length(tt)

    # Toeplitz matrix
    first_row = alpha^2 .* exp.(-( 0.5 * rho^2) .* (0:passo:((T-1)*passo)).^2)
    #first_row[findall(first_row .< 1e-10)] .= 0 
    first_row[1] += 1e-9 # per evitare problemi numerici
    K = SymmetricToeplitz(first_row)
    #K += nugget .* I(n_time)   
    #K = (K + K')/2
    #println(isposdef(K))
    #println(K)
    return K
end



#' Generate covariance matrix for square exponential kernel.
#'
#' @param D matrix of Euclidean distances.
#' @param phi Length scale.
#' @param alpha Amplitude.
#' @param nugget Covariance nugget.
function get_Sigma_gamma(D, phi; alpha=1, nugget=1e-9)
    N = size(D, 1)
    # Calcolo dell'esponenziale quadratico
    K = alpha^2 .* exp.(- (D.^2) ./ (2 * phi^2))
    K += nugget .* I(N)   
    K = (K + K')/2
    # if !isposdef(K)
    #     println(K)
    # end
    return K
end




# function get_Sigma_i(i, tt, theta)
#     T = length(tt)
#     K = Matrix{Float64}(undef, T, T)

#     # Popola la matrice K
#     for ii in 1:T
#         for jj in 1:T
#             K[ii, jj] = exp(- (0.5 * theta[:rho]^2) * (tt[ii] - tt[jj] - theta[:tau][i])^2)
#         end
#     end

#     return K
# end






# Calcolo della distanza euclidea
function euclid_dist(x::Vector{Float64}, y::Vector{Float64}, n::Int)
    
    R = 6371.0
    dist = zeros(Float64, n, n)

    for i in 1:n
        for j in 1:n
            lat1, lon1 = deg2rad(x[i]), deg2rad(y[i])
            lat2, lon2 = deg2rad(x[j]), deg2rad(y[j])

            dlat = lat2 - lat1
            dlon = lon2 - lon1
            
            a = sin(dlat / 2)^2 + cos(lat1) * cos(lat2) * sin(dlon / 2)^2
            dist[i, j] = 2 * R * asin(min(1, sqrt(a)))  # Usa arcsin (asin in Julia)
            
        end
    end
    return dist
end





#' Get g_ki mean
#'
#' @param i Subject index (scalar, 1 < i < n).
#' @param t Vector of time instances.
#' @param f Vector of values for f.
#' @param theta Named list of parameter values.
#' @param gamma Vector of values for gamma.
#' @param Sigma_f_inv Inverse covariance matrix of f.
function get_mu_g(i, tt, theta)
    
    # Calcola Sigma_i usando la funzione get_Sigma_i (presupposta definita)
    #Sigma_i = get_Sigma_i(i, tt, theta)
    
    # Calcola mu come il prodotto Sigma_i * Sigma_f_inv * f
    #mu = exp(theta[:gamma][i]) .* Sigma_i * theta[:Sigma_f_inv] * theta[:f]
    mu = exp(theta[:gamma][i]) .* theta[:f]
    
    return mu
end



#' Get mu_g for all trials, output in matrix form
#'
#' @param g Matrix of observed trial data.
#' @param f Vector of f values.
#' @param theta Parameter values.
#' @param Sigma_f_inv Inverse covariance matrix of f (n_time x n_time).
function get_mu_g_matrix(tt, theta)
    # Inizializza la matrice y_hat con il numero di righe e colonne di y
    N = size(theta[:g], 1)
    T = size(theta[:g], 2)
    
    g_hat = Matrix{Float64}(undef, N, T)

    # Popola ogni colonna di y_hat utilizzando la funzione get_mu_g
    for i in 1:N
        g_hat[i, :] = get_mu_g(i, tt, theta)
        

    end
    
    return g_hat
end



#' Get Sigma_g_i (Section 4.6.2)
#' @param beta_i Trial specific amplitude beta_i
#' @param Sigma_f Covariance matrix of f. (n_time x n_time)
#' @param Sigma_nu Covariance AR process (n_time x n_time)
# function get_Sigma_g_i(i, tt, theta) 

#     Sigma_i = get_Sigma_i(i, tt, theta)
#     K = exp(2*theta[:gamma][i]) .* theta[:inv_eta].* (theta[:Sigma_f] -  Sigma_i * theta[:Sigma_f_inv] * (Sigma_i)') 
#     K = K + 1e-6 .* I(size(Sigma_i, 1))
#     # Simmetrizzo
#     K  = (K  + K') / 2

#     #println("staz: ", i, "posdef:", isposdef(K))
#     #println("staz: ", i, "symmetric:", issymmetric(K))
#     return K
# end






# #' Summary output MCMC
# #' @param results output from fit_RPAGP
# #' @param dat_trials simulated data in long format 
# #' @param y data
# #' @param burn_in burn in 
# function getSummaryOutput(results, dat_trials, g, burn_in)
#     n = size(g, 1)  # Numero di trials
#     n_time = size(g, 2)  # Numero di time points
#     n_iter = length(results[:chain])  # Numero di iterazioni
#     n_final = n_iter - burn_in  # Iterazioni rimanenti dopo il burn-in
    
#     # Ottieni le stime delle prove singole
#     GSTE = getSingleTrialEstimates(results, burn_in, n, n_time)
    
#     g_hat = GSTE[:g_hat]

#     f_hat = GSTE[:chain_f_burned]

#     # Definisci i quantili
#     probs = [0.025, 0.5, 0.975]
    
#     # Inizializza un array per i quantili
#     g_hat_quantiles = Array{Float64}(undef, 3, n, n_time)
    
#     # Calcola i quantili per ogni time point e trial
#     for ii in 1:n
#         for t in 1:n_time
#             g_hat_quantiles[:, ii, t] = quantile(g_hat[ii, t, :], probs)
#         end
#     end
    
#     # Estrai i quantili
#     lower = Vector(reshape(g_hat_quantiles[1, :, :], n_time * n))
#     median = Vector(reshape(g_hat_quantiles[2, :, :], n_time * n))
#     upper = Vector(reshape(g_hat_quantiles[3, :, :], n_time * n))
#     mean_f= vec(mean(f_hat, dims=2))

#     # Aggiungi i quantili ai dati esistenti
#     out = DataFrame(dat_trials)
#     out.lwr = lower
#     out.med = median
#     out.upr = upper

    
#     return out, mean_f, g_hat_quantiles
# end




# #' get singleTrialEstimates 
# #' @param results output from fit_RPAGP
# #' @param burn_in burn_in period
# function getSingleTrialEstimates(results, burn_in, n, n_time)
#     n_iter = length(results[:chain])  # Numero di iterazioni
#     n_final = n_iter - burn_in  # Iterazioni rimanenti dopo il burn-in
    
#     # - Estrazione di beta
#     chain_gamma_burned = zeros(n, n_final)  # Matrice per beta
#     ss = 1
#     for tt in (burn_in+1):n_iter
#         chain_gamma_burned[:, ss] = results[:chain][tt][:gamma]  # gamma dalla catena
#         ss += 1
#     end
    
#     # - Estrazione di f
#     chain_f_burned = zeros(n_time, n_final)  # Matrice per f
#     ss = 1
#     for tt in (burn_in+1):n_iter
#         chain_f_burned[:, ss] = results[:chain_f][tt]  # f dalla catena
#         ss += 1
#     end
    
#     # - Calcolo di y_hat
#     g_hat = zeros(n, n_time, n_final)  # Array per le stime
#     for tt in 1:n_final
#         for ii in 1:n
#             g_hat[ii, :, tt] = chain_gamma_burned[ii, tt] * chain_f_burned[:, tt]
#         end
#     end
    
#     return Dict(:g_hat => g_hat, :chain_f_burned => chain_f_burned)
# end



# #' Transform an upper triangular matrix to symmetric
# #' @param m upper triangular matrix
# function ultosymmetric(m)
#     m = m + transpose(m) - Diagonal(Diagonal(m))
#     return m
# end


function matrix_AR(tt, rho; alpha=1)
    T = length(tt)

    # Toeplitz matrix
    first_row = rho.^(0:(T-1)) ./ (1-rho^2)
    first_row[findall(first_row .< 1e-8)] .= 0 
    #first_row[1] += 1e-6 # per evitare problemi numerici
    K = SymmetricToeplitz(first_row)
    #K += nugget .* I(n_time)   
    #K = (K + K')/2
    #println(isposdef(K))
    #println(K)
    return K
end


# function get_Sigma_i_AR(i, tt, theta)
#     T = length(tt)
#     K = Matrix{Float64}(undef, T, T)

#     # Popola la matrice K
#     for ii in 1:T
#         for jj in 1:T
#             K[ii, jj] = rho.^(abs(tt[ii] - tt[jj] - theta[:tau][i])) ./ (1-rho^2)
#         end
#     end

#     return K
# end


# function get_Sigma_g_i_AR(i, tt, theta) 

#     Sigma_i = get_Sigma_i_AR(i, tt, theta)
#     K = exp(2*theta[:gamma][i]) .* theta[:inv_eta].* (theta[:Sigma_f] -  (Sigma_i)' * theta[:Sigma_f_inv] * Sigma_i) 
#     K = K + 1e-6 .* I(size(Sigma_i, 1))
#     # Simmetrizzo
#     K  = (K  + K') / 2
#     K[findall(K .< 1e-8)] .= 0 
#     #println("staz: ", i, "posdef:", isposdef(K))
#     #println("staz: ", i, "symmetric:", issymmetric(K))
#     return K
# end
