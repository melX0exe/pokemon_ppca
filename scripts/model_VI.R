######################################################
######################################################
######################################################
# PPCA - Inferencia variacional

# Hiperparámetros
tol <- 1e-4 # tolerancia
max_iter <- 100 # número máximo de iteraciones



##########################
# Información auxiliar
D <- dim(X)[1] # dimensiones originales
M <- 4 # dimensiones retenidas



##########################
# Estimación de parámetros

# Inicialización de parámetros
W_0 <- t(rmvnorm(n = M, mean=rep(0,I), sigma = diag(ncol=I,nrow=I))) # Matriz de pesos
sigma2_0 <- runif(n = 1) # Varianza isotrópica
MM_0 <- t(W_0) %*% W_0 + diag(sigma2_0, nrow=M, ncol=M) # Matriz M inicial


# Inicial el bucle

it <- 1


W <- W_0
MM <- MM_0
sigma2 <- 1
loss <- c(-Inf,rep(NA,max_iter))
delta <- Inf

while (it < max_iter & delta > tol){
  
  # E-Step
  
  E_Z <- solve(MM) %*% t(W) %*% X
  
  # T1
  T1 <- D*J*0.5*log(2*pi*sigma2)
  
  T2 <- 0
  T3 <- 0
  T4 <- 0
  T5 <- 0
  
  # Perdida
  
  loss[it+1] <- 0
  
  for (i in 1:J){
    
    Xi <- matrix(X[,i], ncol=1) # Para prevenir errores
    
    E_Zi <- E_Z[,i]
    E_Zi_ZiT <- (sigma2 * solve(MM) + E_Zi %*% t(E_Zi))
    
    # T2
    T2 <- T2 + 0.5*sum(diag(E_Zi_ZiT))
    
    # T3
    T3 <- T3 + 1/(2*sigma2)*sum(Xi^2)
    
    # T4
    T4 <-  T4 - 1/sigma2 * t(E_Z[,i]) %*% t(W) %*% Xi
    
    # T5
    T5 <- T5 + 1/(2*sigma2) * sum(diag(E_Zi_ZiT %*% t(W) %*% W))
    
    ###
    # Pérdida
    loss[it+1] <- - (loss[it+1] + T1 + T2 + T3 + T4 + T5)
    
  }
  
  
  
  ############
  # M-Step
  
  # Actualizacion W
  
  W_new_T1 <- matrix(rep(0,I*M), nrow=I, ncol=M)
  W_new_T2 <- matrix(rep(0,M*M), nrow=M, ncol=M)
  
  for (i in 1:J){
    
    Xi <- matrix(X[,i], ncol=1) # Para prevenir errores
    
    E_Zi <- E_Z[,i]
    E_Zi_ZiT <- (sigma2 * solve(MM) + E_Zi %*% t(E_Zi))
    
    W_new_T1 <- W_new_T1 + Xi %*% t(E_Zi)
    W_new_T2 <- W_new_T2 + E_Zi_ZiT
  }
  
  W_new <- W_new_T1 %*% solve(W_new_T2)
  
  # Actualizacion sigma2
  
  sigma2_new <- 0
  
  for (i in 1:J){
    
    Xi <- matrix(X[,i], ncol=1) # Para prevenir errores
    
    E_Zi <- E_Z[,i]
    E_Zi_ZiT <- (sigma2 * solve(MM) + E_Zi %*% t(E_Zi))
    
    sigma2_new <- sigma2_new + sum(Xi^2) - 2 * t(E_Zi) %*% t(W_new) %*% Xi + sum(diag(E_Zi_ZiT %*% t(W_new) %*% W_new))
    sigma2_new <- as.numeric(sigma2_new) # Para prevenir errores
    
  }
  
  sigma2_new <- sigma2_new / (J*D)
  
  W <- W_new
  sigma2 <- sigma2_new
  MM <- t(W) %*% W + diag(sigma2, nrow=M, ncol=M)
  
  cat("Epoch:", it, "| loss:", loss[it+1], "\n")
  
  if (it>1){
    delta <- abs((loss[it+1] - loss[it])/loss[it])
  }
  
  it = it + 1
  
}

loss <- loss[!is.na(loss)]

windows()
plot(loss,type="l", main="Función de coste")


