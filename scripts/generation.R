G <- 10 # Cuántas observaciones queremos generar

library(mvtnorm)
new_Z <- t(rmvnorm(n = G, mean=rep(0,M), sigma = diag(ncol=M,nrow=M)))

raw_generation <- W %*% new_Z
rownames(raw_generation) <- colnames(dataset)

new_data <- sweep(raw_generation, 1, sigma, "*")
new_data <- sweep(new_data, 1, mu, "+")
new_data <- round(new_data)

print(new_data)
