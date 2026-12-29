runInd <- 1
args <- commandArgs(TRUE)
for(i in 1:length(args)){
  eval(parse(text = args[[i]]))
}
print(runInd)

library("ngBap")
library("pcalg")
library("greedyBAPs")
library("BCD")
library("dHSIC")

#######
# 10/21/22: Update to include RCD call
#

calc_shd <- function(B, D, trueB, trueD){
  p <- ncol(B)
  est <- ifelse(D == 1, 1, ifelse(t(D) == 1, 2, ifelse(B == 1, 3, 0)))
  truth <- ifelse(trueD == 1, 1, ifelse(t(trueD) == 1, 2, ifelse(trueB == 1, 3, 0)))
  sum(est[lower.tri(est)] != truth[lower.tri(est)])
}

one.run.baps <- function(p, n,  dist, restrict = 1){

  bap <- greedyBAPs::generateUniformBAP(p = p, N = 1)
  directedEdges <- (bap[[1]] == 1) + 0
  bidirectedEdges <- (bap[[1]] == 100) + diag(p)

  dat <- ngBap::rBAP(n = n, p = p, dist = dist, B = directedEdges, Omega = bidirectedEdges, shuffle = F, signs = F)

  Y <- scale(dat$Y, scale = T, center = T)

  out05EL_4 <- ngBap::bang(Y, K = 4, level = .05, verbose = F, restrict = restrict, testType = "empLik")
  out01EL_4 <- ngBap::bang(Y, K = 4, level = .01, verbose = F, restrict = restrict, testType = "empLik")
  out001EL_4 <- ngBap::bang(Y, K = 4, level = .001, verbose = F, restrict = restrict, testType = "empLik")

  bangMod05EL_4 <- BCD::ricf(out05EL_4$dEdge, out05EL_4$bEdge, t(dat$Y), tol = 1e-8)
  bangMod01EL_4 <- BCD::ricf(out01EL_4$dEdge, out01EL_4$bEdge, t(dat$Y), tol = 1e-8)
  bangMod001EL_4 <- BCD::ricf(out001EL_4$dEdge, out001EL_4$bEdge, t(dat$Y), tol = 1e-8)

  bangScore05EL_4 = mean(mvtnorm::dmvnorm(dat$Y, sigma = bangMod05EL_4$SigmaHat, log = T)) - (sum(out05EL_4$dEdge) + (sum(out05EL_4$bEdge) - p)/2) * log(n) / n
  bangScore01EL_4 = mean(mvtnorm::dmvnorm(dat$Y, sigma = bangMod01EL_4$SigmaHat, log = T)) - (sum(out01EL_4$dEdge) + (sum(out01EL_4$bEdge) - p)/2) * log(n) / n
  bangScore001EL_4 = mean(mvtnorm::dmvnorm(dat$Y, sigma = bangMod001EL_4$SigmaHat, log = T)) - (sum(out001EL_4$dEdge) + (sum(out001EL_4$bEdge) - p)/2) * log(n) / n

  bangExact05EL_4 = calc_shd(out05EL_4$bEdge, out05EL_4$dEdge, dat$bidirectEdges, dat$directEdges)
  bangExact01EL_4 = calc_shd(out01EL_4$bEdge, out01EL_4$dEdge, dat$bidirectEdges, dat$directEdges)
  bangExact001EL_4 = calc_shd(out001EL_4$bEdge, out001EL_4$dEdge, dat$bidirectEdges, dat$directEdges)



  out05EL_6 <- ngBap::bang(Y, K = 6, level = .05, verbose = F, restrict = restrict, testType = "empLik")
  out01EL_6 <- ngBap::bang(Y, K = 6, level = .01, verbose = F, restrict = restrict, testType = "empLik")
  out001EL_6 <- ngBap::bang(Y, K = 6, level = .001, verbose = F, restrict = restrict, testType = "empLik")

  bangMod05EL_6 <- BCD::ricf(out05EL_6$dEdge, out05EL_6$bEdge, t(dat$Y), tol = 1e-8)
  bangMod01EL_6 <- BCD::ricf(out01EL_6$dEdge, out01EL_6$bEdge, t(dat$Y), tol = 1e-8)
  bangMod001EL_6 <- BCD::ricf(out001EL_6$dEdge, out001EL_6$bEdge, t(dat$Y), tol = 1e-8)

  bangScore05EL_6 = mean(mvtnorm::dmvnorm(dat$Y, sigma = bangMod05EL_6$SigmaHat, log = T)) - (sum(out05EL_6$dEdge) + (sum(out05EL_6$bEdge) - p)/2) * log(n) / n
  bangScore01EL_6 = mean(mvtnorm::dmvnorm(dat$Y, sigma = bangMod01EL_6$SigmaHat, log = T)) - (sum(out01EL_6$dEdge) + (sum(out01EL_6$bEdge) - p)/2) * log(n) / n
  bangScore001EL_6 = mean(mvtnorm::dmvnorm(dat$Y, sigma = bangMod001EL_6$SigmaHat, log = T)) - (sum(out001EL_6$dEdge) + (sum(out001EL_6$bEdge) - p)/2) * log(n) / n

  bangExact05EL_6 = calc_shd(out05EL_6$bEdge, out05EL_6$dEdge, dat$bidirectEdges, dat$directEdges)
  bangExact01EL_6 = calc_shd(out01EL_6$bEdge, out01EL_6$dEdge, dat$bidirectEdges, dat$directEdges)
  bangExact001EL_6 = calc_shd(out001EL_6$bEdge, out001EL_6$dEdge, dat$bidirectEdges, dat$directEdges)



  ret <- c(bangScore05EL_4 = bangScore05EL_4,
           bangScore01EL_4 = bangScore01EL_4,
           bangScore001EL_4 = bangScore001EL_4,

           bangExact05EL_4 = bangExact05EL_4,
           bangExact01EL_4 = bangExact01EL_4,
           bangExact001EL_4 = bangExact001EL_4,

           bangScore05EL_6 = bangScore05EL_6,
           bangScore01EL_6 = bangScore01EL_6,
           bangScore001EL_6 = bangScore001EL_6,

           bangExact05EL_6 = bangExact05EL_6,
           bangExact01EL_6 = bangExact01EL_6,
           bangExact001EL_6 = bangExact001EL_6)

  return(ret)

}



##########################################################
library(parallel)
sim.size <- 20
clust.size <- 5


### param.grid size: 288 ###
param.grid <- expand.grid(n = c(5000, 10000, 25000, 50000), dist = c("t"), p = c(6,8))
param.grid <- rbind(param.grid, param.grid, param.grid, param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)



n <- param.grid[runInd, 1]
dist <- as.character(param.grid[runInd, 2])
p <- param.grid[runInd, 3]

cover <- data.frame(p = rep(p, sim.size), n = rep(n, each = sim.size), dist = rep(dist, each = sim.size))


cl <- makeCluster(clust.size)
clusterExport(cl, ls())


out <- parSapply(cl, 1:sim.size, function(i){one.run.baps(p = p, n = n, dist = dist, restrict = 1)})

out <- t(out)



stopCluster(cl)

cover <- cbind(cover, data.matrix(out))
cover <- data.frame(apply(cover, MAR = 2, unlist))

write.table(cover, paste("../resultsRev/bowFreeT/bap6_",runInd,".csv", sep = ""), row.names = F, sep = ",")

#################

param.grid <- expand.grid(n = c(5000, 10000, 25000, 50000), dist = c("t"), p = c(6,8))
param.grid <- rbind(param.grid, param.grid, param.grid, param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)

runInd <- 1
dat <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bowFreeT/bap6_",runInd,".csv", sep = ""))
names(dat)
missing <- c()
for(runInd in 1:nrow(param.grid)){
  if(file.exists(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bowFreeT/bap6_",runInd,".csv", sep = ""))){
    temp <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bowFreeT/bap6_",runInd,".csv", sep = ""))
    dat <- rbind(dat, temp)
  } else{
    missing <- c(missing, runInd)
  }
}


out <- aggregate(cbind(bangExact05EL_4, bangExact01EL_4, bangExact001EL_4, bangExact05EL_6, bangExact01EL_6, bangExact001EL_6) ~ n + p + dist, data = dat, FUN = mean)
out[, -c(1:3)] <- round(out[, -c(1:3)], 2)
out
# #
# out_exact <- aggregate(cbind(bangExact05EL, bangExact01EL, bangExact001EL, bangExact05DH, bangExact01DH, bangExact001DH, rcdExact05, rcdExact01, rcdExact001) ~
#                          n + dist, data = dat, FUN = function(x){mean(x == 0)})
# out_exact[, -c(1:2)] <- round(out_exact[, -c(1:2)], 2)
# out_exact
#
# #
# out <- aggregate(cbind(timeDH05.elapsed, timeDH01.elapsed, timeDH001.elapsed, timeRCD05, timeRCD01, timeRCD001) ~ n + dist, data = dat, FUN = mean)
# out[, -c(1:2)] <- round(out[, -c(1:2)], 2)
# out
