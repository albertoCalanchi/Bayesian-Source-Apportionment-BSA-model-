include("packages.jl")
include("utilities.jl")
include("priors.jl")
include("proposal_functions.jl")
include("sampling_functions.jl")
include("target_functions.jl")


function simulate_data(df, seed, N, C, T, K)
    # Impostazione del seed
    Random.seed!(seed)

    intercept = ones(N)
    x1 = zeros(N)
    x2 = zeros(N)

    for cont in 1:N
        if df[cont, 8] == "SUBURBAN"
            x1[cont] = 1
        end
        
        if df[cont, 8] == "URBAN AND CENTER CITY"
            x2[cont] = 1
        end

    end

    # Design matrix: sites' territorial characterization
    X = Matrix(DataFrame(intercept=intercept, suburban=x1, urban=x2, ElevationSTD = (df[:, 3].- mean(df[:, 3])) ./ std(df[:, 3])))
    # Geographical coordinates: latitude and longitude
    staz_coords = Matrix(DataFrame(Latitude = df[:, 1], Longitude = df[:, 2]))  
    maximum(euclid_dist(staz_coords[: , 1], staz_coords[: , 2], N))


    # Parametri del modello: 40gg
    theta = Dict{Int64, Dict{Any,Any}}()
    theta[1] = Dict(
        :rho => 0.3,
        :phi => 300.0,   #1/300.0,
        :beta => [-0.4, -0.2, 0.2, 0.2],
        :tau => zeros(N), #rand(Normal(0, 1), N),
        :gamma => zeros(N),
        :Sigma_gamma => zeros(N, N),
        :h =>  ones(C)./C,
        :f => zeros(T),
        :g => zeros(N, T),
        :Sigma_f => zeros(T, T),
        :Sigma_f_inv => zeros(T, T),
        :inv_eta => 1
    )
    theta[2] = Dict(
        :rho => 0.3,
        :phi => 400.0,   #1/400.0,
        :beta => [-0.2, 0.2, -0.3, 0.1],
        :tau => theta[1][:tau],
        :gamma => zeros(N),
        :Sigma_gamma => zeros(N, N),
        :h =>  ones(C)./C,
        :f => zeros(T),
        :g => zeros(N, T),
        :Sigma_f => zeros(T, T),
        :Sigma_f_inv => zeros(T, T),
        :inv_eta => 1,
    )


    # # Parametri del modello: 180gg
    # theta = Dict{Int64, Dict{Any,Any}}()
    # theta[1] = Dict(
    #     :rho => 0.1,
    #     :phi => 350.0,   #1/300.0,
    #     :beta => [0.5, -0.2, 0.2, 0.5],
    #     :tau => zeros(N), #rand(Normal(0, 1), N),
    #     :gamma => zeros(N),
    #     :Sigma_gamma => zeros(N, N),
    #     :h =>  ones(C)./C,
    #     :f => zeros(T),
    #     :g => zeros(N, T),
    #     :Sigma_f => zeros(T, T),
    #     :Sigma_f_inv => zeros(T, T),
    #     :inv_eta => 1
    # )

    # theta[2] = Dict(
    #     :rho => 0.1,
    #     :phi => 500.0,   #1/400.0,
    #     :beta => [-1.5, 0.2, -0.2, -0.2],
    #     :tau => theta[1][:tau],
    #     :gamma => zeros(N),
    #     :Sigma_gamma => zeros(N, N),
    #     :h =>  ones(C)./C,
    #     :f => zeros(T),
    #     :g => zeros(N, T),
    #     :Sigma_f => zeros(T, T),
    #     :Sigma_f_inv => zeros(T, T),
    #     :inv_eta => 1,
    # )

    #println(keys(theta))

    # Funzione per generare i dati (devi definire `generate_data` in Julia)
    tt, dat, theta_true = generate_data(X, staz_coords, theta, N, C, T, K)
  



    # salvo i dati simulati per ogni k=1,..,K
    # df_new = Dict{Int64, DataFrame}()
    # dat_trials = Dict{Int64, DataFrame}()
    # for k in 1:K
    #     theta_true[k][:gamma] = dat[:gamma][:,k]
    #     df_new[k] = DataFrame(dat[:g][:, k, :], :auto)
    #     # "Melt" della matrice (equivalente a reshape2::melt in R)
    #     dat_trials[k] = stack(df_new[k], variable_name = "time", value_name = "value")
    #     # Aggiungiamo una colonna per il trial
    #     dat_trials[k].trial = repeat(1:n,T)
    # end



    ##########################################################################################

    k = 1
    p1 = plot()

    # Local source contributions (g_ik) per i=1,...,n
    for i in 1:N
        # Scegli un colore in base al valore di `n_sources` (o `k`)
        plot!(p1, 1:T, theta_true[k][:g][i, 1:T], linecolor = :red, lw = 1)
    end

    # Aggiungere global source contribution (f)
    plot!(p1, 1:T, theta_true[k][:f][1:T], label = "f", linecolor = :black, linewidth = 2)

    # Specifiche grafiche
    xlabel!(p1, "Time")
    ylabel!(p1, "")
    plot!(p1, legend=:false)
    display(p1)
    

    k = 2 
    p2 = plot()

    # Local source contributions (g_ik) per i=1,...,n
    for i in 1:N
        # Scegli un colore in base al valore di `n_sources` (o `k`)
        plot!(p2, 1:T, theta_true[k][:g][i, 1:T], linecolor = :red, lw = 1)
    end

    # Aggiungere global source contribution (f)
    plot!(p2, 1:T, theta_true[k][:f][1:T], label = "f", linecolor = :black, linewidth = 2)

    # Specifiche grafiche
    xlabel!(p2, "Time")
    ylabel!(p2, "")
    plot!(p2, legend=:false)
    display(p2)


    for c in 1:C
        @eval $(Symbol(:pyc, c)) = plot()
        for i in 1:N
            # Scegli un colore in base al valore di `n_sources` (o `k`)
            plot!((@eval $(Symbol(:pyc, c))), 1:T, dat[:y][i, c, 1:T], linecolor = :black, lw = 1)
        end
        # Specifiche grafiche
        xlabel!((@eval $(Symbol(:pyc, c))), "Time")
        ylabel!((@eval $(Symbol(:pyc, c))), "")
        plot!((@eval $(Symbol(:pyc, c))), legend=:false)
        display(@eval $(Symbol(:pyc, c)))
    end

   
    return tt, dat, theta_true

end


function generate_data(X, staz_coords, theta, N, C, T, K)
    
    # Generating time discretization: T days
    tt = range(1, stop=T, length=T)

    dist = euclid_dist(staz_coords[:, 1], staz_coords[:, 2], N)

    for k in 1:K
        theta_k = theta[k]

        theta_k[:Sigma_f] = sq_exp_kernel(tt, theta_k[:rho],1) 
        #theta_k[:Sigma_f] = matrix_AR(tt, theta_k[:rho])
        theta_k[:Sigma_f_inv] = trench(theta_k[:Sigma_f])

        # Genera il vettore f dalla distribuzione normale multivariata con media zero e matrice varianza Sigma_f
        theta_k[:f] = rand(MvNormal(zeros(T), theta_k[:Sigma_f]))
        
        # Calcola Sigma_gamma usando la funzione get_Sigma_gamma (presupposta definita)
        theta_k[:Sigma_gamma] = get_Sigma_gamma(dist, theta_k[:phi])
        theta_k[:gamma] = rand(MvNormal(X*theta_k[:beta], theta_k[:Sigma_gamma]))

        theta_k[:h] = rand(Dirichlet(ones(C)))
        theta_k[:g] = get_mu_g_matrix(tt, theta_k)
        # Loop attraverso ciascuna colonna i
        # for i in 1:N
        #     theta_k[:g][i, :] = rand(MultivariateNormal(get_mu_g(i, tt, theta_k) , get_Sigma_g_i(i, tt, theta_k)))
        # end
    end
    

    # Generating the y_ic(t)
    mu_y = zeros(N, C, T)
    y = zeros(N, C, T)
    sigma2_y = zeros(C)

    for i in 1:N
        for c in 1:C
            for k in 1:K
                mu_y[i,c,:] += (theta[k][:g][i, :] .* theta[k][:h][c])
            end
        end
    end

    for c in 1:C
        sigma2_y[c] = var(mu_y[:,c,:])/10
        for i in 1:N
            for t in 1:T
                y[i,c,t] = rand(Normal(mu_y[i,c,t], sqrt(sigma2_y[c])))
            end
        end
    end

    # Restituisce un dizionario contenente le matrici g, f, gamma
    return tt, Dict(:y => y, :sigma2_c => sigma2_y, :staz_coords => staz_coords, :X => X), theta

end
