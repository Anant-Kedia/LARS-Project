set.seed(20)
n <- 30
p <- 50
beta <- c(rep(0,40), rep(1,5), rep(0,5)) #1xp
X <- matrix(rnorm(n*p, 0, 1),n,p) #nxp
epsilon <- rnorm(n, 0, 1)
Y <- X%*%beta + epsilon


gen_corr_cutoff <- function(std_x, std_y, mu, active_set_c, M = 1000)
{
    std_temp <- std_x[, active_set_c]
    res <- std_y - mu
    n <- nrow(std_temp)
    p <- ncol(std_temp)
    corr <- c()
    
    for(m in 1:M){
        for(j in 1:p){
            
            ind_rand <- sample(1:n)
            #Creates a Scrambled Vector
            temp_vec <- std_temp[ind_rand,j]
            std_temp[, j]<- temp_vec
        }
        #Computes_Correlation_From_Scrambled_Vector
        corr <- c(corr, t(std_temp) %*% res)
    }
    cor_cutoff <- quantile(corr[M/2 + 1: M], 0.5)
    return(cor_cutoff)
}



lars_test <- function(x, y, print_predictors = FALSE, eps = 1e-4)
{
    n <- dim(x)[1]
    p <- dim(x)[2] #Number of predictors
    
    std_x <- scale(x)
    std_y <- scale(y) #Standardizing Predictors and Response
    mu <- c(rep(0, n))
    beta_matrix <- matrix(0, nrow = n, ncol = p)
    
    active_set <- c()
    active_set_c <- c(1:p)
    
    for (i in 2:n-1) # Main loop of the algorithm (Weird bug here, i starts at 0 if 1:n-1)
    {
        correlations <- t(std_x) %*% (std_y - mu) #c = X'(y-mu)
        sign_vector <- sign(correlations)
        
        max_corr <- max(abs(correlations[active_set_c]))
        max_corr_index <- match(max_corr, abs(correlations))
        if(print_predictors == TRUE)
        {print(max_corr_index)}
        print(max_corr)
        
        #Testing the new covariate
        cutoff<- gen_corr_cutoff(std_x, std_y, mu, active_set_c)
        print(cutoff)
        if(max_corr < cutoff)
        {break}
        
        #Introducing the new covariate
        active_set = c(active_set, max_corr_index)
        active_set_c = active_set_c[!active_set_c == max_corr_index]
        C_hat <- abs(correlations[max_corr_index])
        
        #Computing X_a
        X_a <- matrix(nrow = n)
        for (j in active_set)
        {
            X_a <- cbind(X_a, (std_x[,j]*sign_vector[j]))
        }
        X_a <- X_a[,-1]
        
        #Computing the other values as per the paper
        One_a <- c(rep(1,length(active_set)))
        chi_a <- solve((t(X_a) %*% X_a) + diag(eps, nrow=length(active_set))) %*% One_a
        u_a <- X_a %*% chi_a
        a <- t(std_x) %*% u_a
        
        #Calculating optimal gamma
        gamma_vector <-c()
        
        for (j in active_set_c)
        {
            temp <- c((C_hat - correlations[j])/(1 - a[j]), (C_hat + correlations[j])/(1 + a[j]))
            if (length(temp[temp>0]) == 0)
            {gamma_vector <- c(gamma_vector, 0)}
            else
            {gamma_vector <- c(gamma_vector, min(temp))}
        }
        gam_hat <- min(gamma_vector)
        
        #Updating mu and beta
        mu = mu + (gam_hat*u_a)
        for (j in 1:length(active_set))
        {
            chi = chi_a[j]
            beta_matrix[i+1,active_set[j]] = beta_matrix[i,active_set[j]] + (gam_hat*chi)
        }
        print(beta_matrix[i+1,max_corr_index])
    }
    
    return(beta_matrix)
    
}
View(lars_test(X,Y, print_predictors = TRUE))