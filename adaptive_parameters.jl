function get_adaptive_parameters(curr_adaptive_ar, curr_adaptive_param, K, N, C, iter)


    adaptive_delta=min(0.05, 1/sqrt(iter))


    new_adaptive_param = deepcopy(curr_adaptive_param)
    # for i in 1:N

    #     if curr_adaptive_ar[1][:tau][i] < 0.44
    #        new_adaptive_param[1][:tau_proposal_sd][i]=exp(log(curr_adaptive_param[1][:tau_proposal_sd][i])-adaptive_delta)
    #     else
    #         new_adaptive_param[1][:tau_proposal_sd][i]=exp(log(curr_adaptive_param[1][:tau_proposal_sd][i])+adaptive_delta)
    #     end
    # end


    for k in 1:K

        if curr_adaptive_ar[k][:phi] < 0.44
            new_adaptive_param[k][:phi_proposal_sd]=exp(log(curr_adaptive_param[k][:phi_proposal_sd])-adaptive_delta)
        else
            new_adaptive_param[k][:phi_proposal_sd]=exp(log(curr_adaptive_param[k][:phi_proposal_sd])+adaptive_delta)
    
        end

        # if curr_adaptive_ar[k][:rho] < 0.44
        #     new_adaptive_param[k][:rho_proposal_sd]=exp(log(curr_adaptive_param[k][:rho_proposal_sd])-adaptive_delta)
        # else
        #     new_adaptive_param[k][:rho_proposal_sd]=exp(log(curr_adaptive_param[k][:rho_proposal_sd])+adaptive_delta)
        
        # end

        if curr_adaptive_ar[k][:h] < 0.44
            new_adaptive_param[k][:h_proposal_sd]=exp(log(curr_adaptive_param[k][:h_proposal_sd])-adaptive_delta)
        else
            new_adaptive_param[k][:h_proposal_sd]=exp(log(curr_adaptive_param[k][:h_proposal_sd])+adaptive_delta)
        
        end





        for i in 1:N
            if curr_adaptive_ar[k][:gamma][i] < 0.44
                new_adaptive_param[k][:gamma_proposal_sd][i]=exp(log(curr_adaptive_param[k][:gamma_proposal_sd][i])-adaptive_delta)

            else
                new_adaptive_param[k][:gamma_proposal_sd][i]=exp(log(curr_adaptive_param[k][:gamma_proposal_sd][i])+adaptive_delta)
            end
        end

        
    end


    return new_adaptive_param
end


function compute_acceptance_rate(chain_ar, iter, K, N, C)

    new_acceptance_rate = deepcopy(chain_ar[iter])

    # for i in 1:N
    #     new_acceptance_rate[1][:tau][i] = (chain_ar[iter][1][:tau][i]+chain_ar[iter-1][1][:tau][i]*(iter-1))/iter
    # end

    for k in 1:K
        #new_acceptance_rate[k][:rho] = (chain_ar[iter][k][:rho]+chain_ar[iter-1][k][:rho]*(iter-1))/iter
        new_acceptance_rate[k][:phi] = (chain_ar[iter][k][:phi]+chain_ar[iter-1][k][:phi]*(iter-1))/iter
        new_acceptance_rate[k][:h] = (chain_ar[iter][k][:h]+chain_ar[iter-1][k][:h]*(iter-1))/iter
        
        for i in 1:N
            new_acceptance_rate[k][:gamma][i] = (chain_ar[iter][k][:gamma][i]+chain_ar[iter-1][k][:gamma][i]*(iter-1))/iter
        end
    end
    return new_acceptance_rate

end


function get_ar_batch(chain_ar, iter, K, N, C, B)

    batch_acceptance_rate = deepcopy(chain_ar[iter])

    # for i in 1:N
    #     batch_acceptance_rate[1][:tau][i] = (chain_ar[iter][1][:tau][i] * iter - chain_ar[iter-B][1][:tau][i]*(iter-B))/B
    # end
    for k in 1:K
        
        
        #batch_acceptance_rate[k][:rho] = chain_ar[iter][k][:rho]
        batch_acceptance_rate[k][:phi] = chain_ar[iter][k][:phi]
        batch_acceptance_rate[k][:h] = chain_ar[iter][k][:h] 
     
        for i in 1:N
                batch_acceptance_rate[k][:gamma][i] = chain_ar[iter][k][:gamma][i] 
        end

        if k <= length(chain_ar[iter-B])
            
            #batch_acceptance_rate[k][:rho] = (chain_ar[iter][k][:rho] * iter - chain_ar[iter-B][k][:rho]*(iter-B))/B
            batch_acceptance_rate[k][:phi] = (chain_ar[iter][k][:phi] * iter - chain_ar[iter-B][k][:phi]*(iter-B))/B
            batch_acceptance_rate[k][:h] = (chain_ar[iter][k][:h] * iter - chain_ar[iter-B][k][:h]*(iter-B))/B
     
            for i in 1:N
                batch_acceptance_rate[k][:gamma][i] = (chain_ar[iter][k][:gamma][i] * iter - chain_ar[iter-B][k][:gamma][i]*(iter-B))/B
            end

        end

        

 
    end
    return batch_acceptance_rate

end


function print_acceptance_rate_rho(chain_ar, k)

    n_iter = size(chain_ar)[1]
    ar_vector = Vector{Float64}(undef, n_iter)

    for iter in 1:n_iter
        ar_vector[iter] = chain_ar[iter][k][:rho]
    end

    plot(ar_vector)

end

function print_acceptance_rate_phi(chain_ar, k)

    n_iter = size(chain_ar)[1]
    ar_vector = Vector{Float64}(undef, n_iter)

    for iter in 1:n_iter
        ar_vector[iter] = chain_ar[iter][k][:phi]
    end

    plot(ar_vector)

end

function print_acceptance_rate_h(chain_ar, k)

    n_iter = size(chain_ar)[1]
    ar_vector = Vector{Float64}(undef, n_iter)

    for iter in 1:n_iter
        ar_vector[iter] = chain_ar[iter][k][:h]
    end

    plot!(ar_vector, label = "\$h_{$k}\$ acceptance rate")

end

function print_acceptance_rate_gamma(chain_ar, k, i)

    n_iter = size(chain_ar)[1]
    n_iter = 5000
    ar_vector = Vector{Float64}(undef, n_iter)

    for iter in 1:n_iter
        ar_vector[iter] = chain_ar[iter][k][:gamma][i]
    end

    plot!(ar_vector, label = "\$\\gamma_{1$i}\$ acceptance rate", title = "Acceptance rate")

end

function print_acceptance_rate_tau(chain_ar, i)

    n_iter = size(chain_ar)[1]
    ar_vector = Vector{Float64}(undef, n_iter)

    for iter in 1:n_iter
        ar_vector[iter] = chain_ar[iter][1][:tau][i]
    end

    plot(ar_vector)

end

function print_adaptive_rho_sd(chain_ar, k)

    n_iter = size(chain_ar)[1]
    ar_vector = Vector{Float64}(undef, n_iter)

    for iter in 1:n_iter
        ar_vector[iter] = chain_ar[iter][k][:rho_proposal_sd]
    end

    plot(ar_vector)

end

function print_adaptive_phi_sd(chain_ar, k)

    n_iter = size(chain_ar)[1]
    ar_vector = Vector{Float64}(undef, n_iter)

    for iter in 1:n_iter
        ar_vector[iter] = chain_ar[iter][k][:phi_proposal_sd]
    end

    plot(ar_vector)

end

function print_adaptive_h_sd(chain_ar, k)

    n_iter = size(chain_ar)[1]
    ar_vector = Vector{Float64}(undef, n_iter)

    for iter in 1:n_iter
        ar_vector[iter] = chain_ar[iter][k][:h_proposal_sd]
    end

    plot(ar_vector)

end

function print_adaptive_gamma_sd(chain_ar, k, i)

    n_iter = size(chain_ar)[1]
    n_iter = 5000
    ar_vector = Vector{Float64}(undef, n_iter)

    for iter in 1:n_iter
        ar_vector[iter] = chain_ar[iter][k][:gamma_proposal_sd][i]
    end

    plot!(subplot = 2, ar_vector, label = "\$\\gamma_{1$i}\$ proposal sd", title = "Proposal sd")

end

function print_adaptive_tau_sd(chain_ar, i)

    n_iter = size(chain_ar)[1]
    ar_vector = Vector{Float64}(undef, n_iter)

    for iter in 1:n_iter
        ar_vector[iter] = chain_ar[iter][1][:tau_proposal_sd][i]
    end

    plot(ar_vector)

end


