######################################################
######################################################
######################################################
# PPCA

# Añadiendo ruido a los datos
library(mvtnorm)
dataset <- dataset + t(rmvnorm(n = J, mean=rep(0,I), sigma = diag(ncol=I,nrow=I)))
mu <- dataset %>% summarise_all(mean) %>% unlist # Se almacena la media para el modelo generativo
sigma <- dataset %>% summarise_all(sd) %>% unlist

# Centrado de datos
dataset <- scale(dataset)
X <- t(dataset)


##########################
# Información auxiliar
D <- dim(X)[1] # dimensiones originales
M <- 2 # dimensiones retenidas



##########################
# Estimación de parámetros

# Obtención del espacio latente

S <- cov(t(X)) # Matriz de covarianzas empírica

U <- eigen(S)$vectors # Matriz de autovectores de S
U_m <- U[,1:M] # Matriz de autovectores reducida

lambda <- eigen(S)$values # autovalores de S
L_m <- diag(lambda[1:M])

sigma2 <- (1/(D-M))*sum(lambda[(M+1):D]) # Varianza isotrópica

library(expm)
W <- U_m %*% (L_m - diag(sigma2, nrow=M, ncol=M)) # Matriz de pesos

# p(z|x)

MM <- t(W) %*% W + diag(sigma2, nrow=M, ncol=M) # Matriz auxiliar

E_Z_given_X <- solve(MM) %*% t(W) %*% X
covar_Z_given_X <- sigma2*solve(MM) # En esta matriz se almacenan las varianzas de cada dimension latente

# Reconstrucción: p(x|z)

X_ <- W %*% E_Z_given_X

# la varianza de p(x|z) es sigma2 %*% I

sigma2



##########################
# Error de reconstrucción

ECM <- apply(X - X_, 2, var)



##########################
# Verosimilitud de las observaciones

C <- W %*% t(W) + diag(sigma2, nrow=D, ncol=D)

log_likelihood <- function(x){
  lik <- -(M/2)*log(2*pi) - 0.5*log(det(C)) - 0.5 * t(x) %*% solve(C) %*% x
  lik
}

log_likelihoods <- apply(X,2,log_likelihood)
likelihoods <- exp(log_likelihoods)
