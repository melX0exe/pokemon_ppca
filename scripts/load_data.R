library(readr)
All_Pokemon <- read_csv("data/All_Pokemon.csv")
View(All_Pokemon)

library(tidyverse)
dataset <- All_Pokemon %>% 
  filter(`Final Evolution`==1) %>%
  dplyr::select(HP, Att, Def, Spa, Spd, Spe)

dataset_with_names <- All_Pokemon %>% 
  filter(`Final Evolution`==1)

I <- dim(dataset)[2] # filas en el modelo (igual que D) (rasgos)
J <- dim(dataset)[1] # columnas en el modelo (observaciones)
