include("packages.jl")
include("utilities.jl")
include("proposal_functions.jl")
include("target_functions.jl")



# function sample_tau_k(tt, current, hyperparam)
#     curr = deepcopy(current)
#     N = length(curr[:tau])

#     for i in 1:N
#         proposed = deepcopy(curr)
#         proposed[:tau][i] = propose_tau_i(curr[:tau][i], hyperparam)

#         lik_current = target_g_ki(i, tt, curr)
#         prior_current = prior[:tau_i](curr[:tau][i], hyperparam)
        
#         lik_proposed = target_g_ki(i, tt, proposed)
#         prior_proposed = prior[:tau_i](proposed[:tau][i], hyperparam)
        
#         prob = exp(lik_proposed + prior_proposed - lik_current - prior_current)
#         if prob > rand()
#             curr[:tau][i] = deepcopy(proposed[:tau][i])
#         end
#     end

#     return curr[:tau]
# end

function sample_delta(delta, current_theta, hyperparam)
    K = length(current_theta)
    delta_new = deepcopy(delta)
    T = size(current_theta[1][:g], 2)
    for k in 2:K
        delta_new[K-k+2] = sample_delta_k(K-k+2, T, delta_new, current_theta, hyperparam)
    end
    delta_new[1] = sample_delta_1(1, T, delta_new, current_theta, hyperparam)
    return delta_new
end

function sample_delta_1(k, T, delta, current_theta, hyperparam)
    K = length(current_theta)
    a_tilde = 0.5*T*(K - k + 1) + hyperparam[:delta_1_prior_shape]
    b_sum_m = 0

    for m in k:K
        prod_delta=1
        for l in (1:m)[Not(k)]
            
            prod_delta = prod_delta * delta[l]
        end
        b_sum_m += (prod_delta .* ((current_theta[m][:f])' * current_theta[m][:Sigma_f_inv] * current_theta[m][:f]))
    end
    b_tilde = 1/ (0.5*b_sum_m + (1/hyperparam[:delta_1_prior_scale]))
    #b_tilde = 1 ./ b_tilde
    return rand(Gamma(a_tilde, b_tilde))
end

function sample_delta_k(k, T, delta, current_theta, hyperparam)
    K = length(current_theta)
    a_tilde = 0.5*T*(K - k + 1) + hyperparam[:delta_prior_shape]
    b_sum_m = 0

    for m in k:K
        prod_delta=1
        for l in (1:m)[Not(k)]
            prod_delta = prod_delta * delta[l]
        end
        b_sum_m += (prod_delta .* ((current_theta[m][:f])' * current_theta[m][:Sigma_f_inv] * current_theta[m][:f]))
    end
    b_tilde = 1 / (0.5 * b_sum_m + (1 / hyperparam[:delta_prior_scale]))
    return rand(Gamma(a_tilde, b_tilde))
end



    

# function sample_tau(tt, current_theta, hyperparam, adaptive_proposal_parameters)
#     curr = deepcopy(current_theta)
#     N = length(curr[1][:tau])
#     K = length(curr)
#     flag = zeros(N)

#     for i in 1:N
#         proposed = deepcopy(curr)
#         tau_new = propose_tau_i(curr[1][:tau][i], adaptive_proposal_parameters, i)
#         lik_current = lik_proposed = 0.0
#         for k in 1:K
#             proposed[k][:tau][i] = tau_new
#             lik_current += target_g_ki(i, tt, curr[k])
#             lik_proposed += target_g_ki(i, tt, proposed[k])
#         end
        
#         prior_current = prior[:tau_i](curr[1][:tau][i], hyperparam)
#         prior_proposed = prior[:tau_i](proposed[1][:tau][i], hyperparam)
        
#         prob = exp(lik_proposed + prior_proposed - lik_current - prior_current)
#         if prob > rand()
#             for k in 1:K
#                 curr[k][:tau][i] = deepcopy(proposed[k][:tau][i])
#             end
#             flag[i] = 1
#         end
#     end

#     return curr[1][:tau], flag
# end



function sample_rho_k(tt, current_theta, hyperparam, adaptive_proposal_parameters, passo)
    T = length(tt)
    
    proposed = deepcopy(current_theta)
    proposed[:rho] = exp( propose_log_rho(log(current_theta[:rho]), adaptive_proposal_parameters) )#nuova proposal_sd adattiva
    proposed[:Sigma_f] = sq_exp_kernel(tt, proposed[:rho], passo)
    #Sigma_f_prop_inv = inv(Sigma_f_prop)
    proposed[:Sigma_f_inv] = trench(proposed[:Sigma_f])

    
    lik_current = target_g_k_prod(tt, current_theta) + target_f_k(current_theta)
    prior_current = prior[:rho](current_theta[:rho], hyperparam) + log(current_theta[:rho])
    
    lik_proposed = target_g_k_prod(tt, proposed) + target_f_k(proposed)
    prior_proposed = prior[:rho](proposed[:rho], hyperparam) + log(proposed[:rho])
    
    prob = exp( lik_proposed + prior_proposed  - lik_current - prior_current )
    
    if prob > rand()
        return proposed[:rho], proposed[:Sigma_f], proposed[:Sigma_f_inv], 1

    else
        return current_theta[:rho], current_theta[:Sigma_f], current_theta[:Sigma_f_inv], 0
    end
end





# function sample_f_k(tt, theta)
#     N = size(theta[:g], 1)
#     T = size(theta[:g], 2)
    
#     A = (1/theta[:inv_eta]) .* theta[:Sigma_f_inv]
#     b = zeros(T)
        
#     for i in 1:N
#         Sigma_g_i = get_Sigma_g_i(i, tt, theta)
#         Sigma_i = get_Sigma_i(i, tt, theta)
        
#         L = Sigma_i * theta[:Sigma_f_inv]
#         G = inv(Sigma_g_i) * L
#         #A += L' * G
#         A += exp(2*theta[:gamma][i]) .* L' * G
#         #b += (theta[:g][i, :]' * G)[:]
#         b += exp(theta[:gamma][i]).*(theta[:g][i, :]' * G)'
#     end

#     Sigma_f_post = inv(A)
#     Sigma_f_post = (Sigma_f_post + Sigma_f_post') / 2
    
#     return rand(MultivariateNormal(Sigma_f_post * b, Sigma_f_post))
# end




# function sample_gamma_k(tt, current_theta, X, hyperparam, adaptive_proposal_parameters)
#     N = size(X, 1)
#     curr = deepcopy(current_theta)
#     flag=zeros(N)

#     for i in 1:N
#         proposed = deepcopy(curr)
#         proposed[:gamma][i] = propose_gamma_i(curr[:gamma][i], adaptive_proposal_parameters, i)
        

#         lik_current = target_g_ki(i, tt, curr)
#         #prior_current = marginal_gamma_i(i, curr, Sigma_gamma, X)
#         prior_current = target_gamma_k(curr, X)
        
#         lik_proposed = target_g_ki(i, tt, proposed)
#         #prior_proposed = marginal_gamma_i(i, proposed, Sigma_gamma, X)
#         prior_proposed = target_gamma_k(proposed, X)

#         prob = exp(lik_proposed + prior_proposed - lik_current - prior_current)
#         if prob > rand()
#             curr[:gamma][i] = deepcopy(proposed[:gamma][i])
#             flag[i] = 1
#         end
#     end

#     return  curr[:gamma], flag
# end

function new_sample_gamma_k(tt, k, y_ict, current_theta, sigma2_c, X, adaptive_proposal_parameters)
    N = size(X, 1)
    curr = deepcopy(current_theta)
    flag=zeros(N)

   for i in 1:N
        proposed = deepcopy(curr)
        proposed[k][:gamma][i] = propose_gamma_i(curr[k][:gamma][i], adaptive_proposal_parameters, i)
        #proposed[k][:g][i,:] = get_mu_g(i, tt, proposed[k])

        lik_current = target_y_i(y_ict, curr, sigma2_c, i)
        #prior_current = marginal_gamma_i(i, curr, Sigma_gamma, X)
        prior_current = target_gamma_k(curr[k], X)
        
        lik_proposed = target_y_i(y_ict, proposed, sigma2_c, i)
        #prior_proposed = marginal_gamma_i(i, proposed, Sigma_gamma, X)
        prior_proposed = target_gamma_k(proposed[k], X)

        prob = exp(lik_proposed + prior_proposed - lik_current - prior_current)
        if prob > rand()
            curr[k][:gamma][i] = deepcopy(proposed[k][:gamma][i])
            flag[i] = 1
        end
   end

   return  curr[k][:gamma], flag
end



function new_sample_gamma_k_real(tt, k, y_ict, current_theta, sigma2_c, X, adaptive_proposal_parameters, Times)
    N = size(X, 1)
    curr = deepcopy(current_theta)
    flag=zeros(N)

    for i in 1:N
        proposed = deepcopy(curr)
        proposed[k][:gamma][i] = propose_gamma_i(curr[k][:gamma][i], adaptive_proposal_parameters, i)
        #proposed[k][:g][i,:] = get_mu_g(i, tt, proposed[k])

        lik_current = target_y_i_real(y_ict, curr, sigma2_c, i, Times)
        #prior_current = marginal_gamma_i(i, curr, Sigma_gamma, X)
        prior_current = target_gamma_k(curr[k], X)
        
        lik_proposed = target_y_i_real(y_ict, proposed, sigma2_c, i, Times)
        #prior_proposed = marginal_gamma_i(i, proposed, Sigma_gamma, X)
        prior_proposed = target_gamma_k(proposed[k], X)

        prob = exp(lik_proposed + prior_proposed - lik_current - prior_current)
        if prob > rand()
            curr[k][:gamma][i] = deepcopy(proposed[k][:gamma][i])
            flag[i] = 1
        end
    end

    return  curr[k][:gamma], flag
end



function sample_beta_k(current_theta, X)
    inv_S = inv(current_theta[:Sigma_gamma])
    S = inv(X' * inv_S * X + I(size(X,2)))
    S = (S+S')/2
    m = S' * X' * inv_S' * current_theta[:gamma]

    return rand(MvNormal(m, S))
end




function sample_phi_k(D, X, current_theta, hyperparam, adaptive_proposal_parameters)
    
    proposed = deepcopy(current_theta)
    proposed[:phi] = exp( propose_log_phi(log(current_theta[:phi]), adaptive_proposal_parameters) )
    
    Sigma_gamma_prop = get_Sigma_gamma(D, proposed[:phi])
    Sigma_gamma_curr = get_Sigma_gamma(D, current_theta[:phi])
    
    lik_current = target_gamma_k(current_theta, X)
    prior_current = prior[:phi](current_theta[:phi], hyperparam) + log(current_theta[:phi])
    
    lik_proposed = target_gamma_k(proposed, X) 
    prior_proposed = prior[:phi](proposed[:phi], hyperparam) + log(proposed[:phi])
    
    prob = exp(lik_proposed + prior_proposed - lik_current - prior_current) 
    
    if prob > rand()
        return proposed[:phi], Sigma_gamma_prop, 1

    else
        return current_theta[:phi], Sigma_gamma_curr, 0
    end
end


function sample_sigma2_c(current_theta, y_ict, hyperparam)
    N = size(y_ict, 1)
    C = size(y_ict, 2)
    T = size(y_ict, 3)
    K = length(current_theta)     #number of entries in the dictionary
   
    sigma2_out = zeros(C)
    for c in 1:C
        tmp = 0.0
        for i in 1:N
            for t in 1:T
                y_mean = 0.0
                for k in 1:K
                    y_mean += current_theta[k][:g][i,t] * current_theta[k][:h][c]
                end
                tmp +=  (y_ict[i,c,t] -  y_mean)^2
            end
        end
        b_new = hyperparam[:prior_sc_b][c] + 0.5 * tmp
        a_new = hyperparam[:prior_sc_a][c] + (N*T*0.5)
       #println("a=", a_new, "b=", b_new)
        sigma2_out[c] = rand(InverseGamma(a_new, b_new))
    end

    return sigma2_out
end

function sample_sigma2_c_real(current_theta, y_ict, hyperparam, Times)
    N = size(y_ict, 1)
    C = size(y_ict, 2)
    K = length(current_theta)     #number of entries in the dictionary
   
    sigma2_out = zeros(C)
    for c in 1:C
        tmp = 0.0
        for i in 1:N

            for t in Times[i]

                y_mean = 0.0
                for k in 1:K
                    y_mean += current_theta[k][:g][i,t] * current_theta[k][:h][c]
                    
                end
                tmp +=  (y_ict[i,c,t] -  y_mean)^2

            end
        end
        b_new = hyperparam[:prior_sc_b][c] + 0.5 * tmp
        

        tmp = 0.0

        for i in 1:N
            tmp += length(Times[i])
        end

        a_new = hyperparam[:prior_sc_a][c] + (tmp*0.5)
        
        #println("a=", a_new, "b=", b_new, "temp=", tmp, "hyperparam=",hyperparam[:prior_sc_b][c] )
        sigma2_out[c] = rand(InverseGamma(a_new, b_new))
    end

    return sigma2_out
end




function sample_h_k(k, y_ict, sigma_c, current_theta, hyperparam, adaptive_proposal_parameters)
    C = size(current_theta[k][:h],1)
    curr_alr = log.(current_theta[k][:h][1:(C-1)]./current_theta[k][:h][C]) #additive log ratio
    prop_alr = propose_h_alr(curr_alr, adaptive_proposal_parameters)

    proposed = deepcopy(current_theta)
    proposed[k][:h] = softmax([prop_alr; 0])
    
    lik_current = likelihood_y(y_ict, current_theta, sigma_c)
    prior_current = prior[:h](current_theta[k][:h], hyperparam) + sum(curr_alr) - C * logsumexp([curr_alr; 0])
    
    lik_proposed = likelihood_y(y_ict, proposed, sigma_c)
    prior_proposed = prior[:h](proposed[k][:h], hyperparam) + sum(prop_alr) - C * logsumexp([prop_alr; 0])

    prob = exp(lik_proposed + prior_proposed  - lik_current - prior_current) 
    
    if prob > rand()
        return proposed[k][:h], 1 
    else
        return current_theta[k][:h], 0
    end
end

function sample_h_k_real(k, y_ict, sigma_c, current_theta, hyperparam, adaptive_proposal_parameters, Times)
    C = size(current_theta[k][:h],1)
    curr_alr = log.(current_theta[k][:h][1:(C-1)]./current_theta[k][:h][C]) #additive log ratio
    prop_alr = propose_h_alr(curr_alr, adaptive_proposal_parameters)

    proposed = deepcopy(current_theta)
    proposed[k][:h] = softmax([prop_alr; 0])
    
    lik_current = likelihood_y_real(y_ict, current_theta, sigma_c, Times)
    prior_current = prior[:h](current_theta[k][:h], hyperparam) + sum(curr_alr) - C * logsumexp([curr_alr; 0])
    
    lik_proposed = likelihood_y_real(y_ict, proposed, sigma_c, Times)
    prior_proposed = prior[:h](proposed[k][:h], hyperparam) + sum(prop_alr) - C * logsumexp([prop_alr; 0])

    prob = exp(lik_proposed + prior_proposed  - lik_current - prior_current) 
    
    if prob > rand()
        return proposed[k][:h], 1 
    else
        return current_theta[k][:h], 0
    end
end




# function sample_g_ik(i, k, tt, y_ict, current_theta, sigma2_c)
#     T = length(tt)
#     C = length(current_theta[k][:h])
#     K = length(current_theta)
#     inv_Sg = inv( get_Sigma_g_i(i, tt, current_theta[k]) )
#     # variance
#     S = inv( sum(current_theta[k][:h].^2 ./ sigma2_c[1:C]).*I(T) + inv_Sg )
#     S = (S+S')/2
#     # mean
#     m_temp = get_mu_g(i, tt, current_theta[k])' * inv_Sg
#     for c in 1:C
#         sum_no_k = zeros(T)
#         for l in (1:K)[Not(k)]
#             sum_no_k += current_theta[l][:g][i,:] .* current_theta[l][:h][c]
#         end
#         m_temp += (current_theta[k][:h][c] / sigma2_c[c]) .* (y_ict[i,c,:] - sum_no_k)'
#     end
#     m = (m_temp * S)'
#     #println(isposdef(S))
#     return rand(MultivariateNormal(m[:,1], S))
# end



function sample_y_post(current_theta, sigma2_c, N, C, Times)
    
    N = size(current_theta[1][:g], 1)
    C = length(sigma2_c)
    T = size(current_theta[1][:g], 2)
    K = length(current_theta)
    y_out = zeros(Float64, N, C, T)

    for c in 1:C
        for i in 1:N
            for t in 1:T
                y_mean = 0.0
                for k in 1:K
                    y_mean += current_theta[k][:g][i,t] * current_theta[k][:h][c]
                end
                y_out[i,c,t] = rand(Normal(y_mean, sqrt(sigma2_c[c])))
            end
        end
    end

    return y_out
end



function new_sample_f_k_real(k, tt, y_ict, current_theta, sigma2_c, Times)
    T = length(tt)
    C = length(current_theta[k][:h])
    N = size(current_theta[k][:g], 1)
    K = length(current_theta)
    #inv_Sg = inv( get_Sigma_g_i(i, tt, current_theta[k]) )
    # variance 


    S = inv( sum(exp.(2 .* current_theta[k][:gamma])) * sum(current_theta[k][:h].^2 ./ sigma2_c) .* I(T) + current_theta[k][:Sigma_f_inv]./current_theta[k][:inv_eta] )
    S = (S+S')/2
    
    # mean
    m_temp = zeros(T)
    for c in 1:C, i in 1:N
        sum_no_k = zeros(length(Times[i]))
        for l in (1:K)[Not(k)]
            sum_no_k += (current_theta[l][:h][c] * exp(current_theta[l][:gamma][i])) .* current_theta[l][:f][Times[i]]

        end
        m_temp[Times[i]] += (current_theta[k][:h][c] * exp(current_theta[k][:gamma][i]) / sigma2_c[c]) .* (y_ict[i,c,Times[i]] - sum_no_k)
    end
    m = S * m_temp

    return rand(MultivariateNormal(m, S))
end


function new_sample_f_k(k, tt, y_ict, current_theta, sigma2_c)
    T = length(tt)
    C = length(current_theta[k][:h])
    N = size(current_theta[k][:g], 1)
    K = length(current_theta)
    #inv_Sg = inv( get_Sigma_g_i(i, tt, current_theta[k]) )
    # variance 
    S = inv( sum(exp.(2 .* current_theta[k][:gamma])) * sum(current_theta[k][:h].^2 ./ sigma2_c) .* I(T) + current_theta[k][:Sigma_f_inv]./current_theta[k][:inv_eta] )
    S = (S+S')/2
    # mean
    m_temp = zeros(T)
    for c in 1:C, i in 1:N
        sum_no_k = zeros(T)
        for l in (1:K)[Not(k)]
            sum_no_k += (current_theta[l][:h][c] * exp(current_theta[l][:gamma][i])) .* current_theta[l][:f]
        end
        m_temp += (current_theta[k][:h][c] * exp(current_theta[k][:gamma][i]) / sigma2_c[c]) .* (y_ict[i,c,:] - sum_no_k)
    end
    m = S * m_temp
    return rand(MultivariateNormal(m, S))
end


