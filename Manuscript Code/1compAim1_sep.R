#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
jobid = as.integer(args[1])


library(rstan)
library(dplyr)


input <- read.csv("review_table.csv") %>%
  subset(., Isotype == "IgG1")

study.id <- c("Arm 2014","Negrea 2011","Kasper 2006","Zhang 2017","Hua 2014","Zhuang 2016","Baruch 2017","Kurrasch 2013","Trial 2024")
filter_input <- input %>%
  filter(Study.Identifier == study.id[jobid])


N = nrow(filter_input)
J = rep(100,N)
n_k = filter_input$N
AUC_k = filter_input$Mean
s_k2 = filter_input$SD
t_end = filter_input$Endpoints
rows_list <- list()
for (i in 1:N) {
  sequence_length <- J[i]
  sequence <- seq(0.01, t_end[i], length.out = sequence_length)
  if (sequence_length < max(J)) {
    sequence <- c(sequence, rep(0, max(J) - sequence_length))
  }
  rows_list[[i]] <- sequence
}
tmtx <- do.call(rbind, rows_list)
t = matrix(data=tmtx,nrow=N,ncol=max(J))
dose = filter_input$Intervention.Dose


metaData <- list(
  N=N,
  J=J,
  n_k=n_k,
  AUC_k=AUC_k,
  s_k2=s_k2,
  t=t,
  Dose=dose
)

n_chains=4
n_cores=n_chains


# Compile the Stan model
meta_model <- stan_model("1compAim1.stan")
meta_fitted <- sampling(
  meta_model,
  seed = jobid,
  data = metaData,
  chains = n_chains, 
  cores = n_cores,
  iter = 1500,
  warmup = 1000
)
saveRDS(meta_fitted, file = paste0(jobid,"_1compAim1result.rds"))
