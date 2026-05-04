windows()
plot(ECM,
     main="Error de reconstrucción de las observaciones",
     type="l")

windows()
plot(log_likelihoods,
     main = "Log-verosimilitud de las observaciones",
     type="l")

windows()
plot(E_Z_given_X[1,], E_Z_given_X[2,], main = "Bi-plot de las dimensiones latentes")
for (i in 1:I){
  arrows(0,0,W[i,1],W[i,2],col="red",code=2)
}

# Anomalías en reconstrucción
dataset_with_names[order(log_likelihoods, decreasing = FALSE),] %>% print


