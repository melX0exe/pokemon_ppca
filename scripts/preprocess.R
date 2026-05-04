# Añadiendo ruido a los datos
library(mvtnorm)
dataset <- dataset + t(rmvnorm(n = J, mean=rep(0,I), sigma = diag(ncol=I,nrow=I)))
mu <- dataset %>% summarise_all(mean) %>% unlist # Se almacena la media para el modelo generativo
sigma <- dataset %>% summarise_all(sd) %>% unlist

# Centrado de datos
dataset <- scale(dataset)
X <- t(dataset)