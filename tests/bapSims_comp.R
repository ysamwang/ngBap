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
# Compare different versions of BANG
#

calc_shd <- function(B, D, trueB, trueD){
  p <- ncol(B)
  est <- ifelse(D == 1, 1, ifelse(t(D) == 1, 2, ifelse(B == 1, 3, 0)))
  truth <- ifelse(trueD == 1, 1, ifelse(t(trueD) == 1, 2, ifelse(trueB == 1, 3, 0)))
  sum(est[lower.tri(est)] != truth[lower.tri(est)])
}

one.run.baps <- function(p, n,  dist, K = 4, d, b, restrict = 1, signs = T, simInd, runInd){

  dat <- ngBap::rBAP(n = n, p = p, dist = dist, d = d, b = b, ancestral = F, shuffle = T, signs = signs)

  Y <- dat$Y
  Y <- scale(Y, scale = F)

  timeEL05 <- system.time(out05EL <- ngBap::bang(Y, K = K, level = .05, verbose = F, restrict = restrict, testType = "empLik"))[3]
  timeEL01 <- system.time(out01EL <- ngBap::bang(Y, K = K, level = .01, verbose = F, restrict = restrict, testType = "empLik"))[3]
  timeEL001 <- system.time(out001EL <- ngBap::bang(Y, K = K, level = .001, verbose = F, restrict = restrict, testType = "empLik"))[3]

  bangMod05EL <- BCD::ricf(out05EL$dEdge, out05EL$bEdge, t(dat$Y), tol = 1e-8)
  bangMod01EL <- BCD::ricf(out01EL$dEdge, out01EL$bEdge, t(dat$Y), tol = 1e-8)
  bangMod001EL <- BCD::ricf(out001EL$dEdge, out001EL$bEdge, t(dat$Y), tol = 1e-8)

  bangScore05EL = mean(mvtnorm::dmvnorm(dat$Y, sigma = bangMod05EL$SigmaHat, log = T)) - (sum(out05EL$dEdge) + (sum(out05EL$bEdge) - p)/2) * log(n) / n
  bangScore01EL = mean(mvtnorm::dmvnorm(dat$Y, sigma = bangMod01EL$SigmaHat, log = T)) - (sum(out01EL$dEdge) + (sum(out01EL$bEdge) - p)/2) * log(n) / n
  bangScore001EL = mean(mvtnorm::dmvnorm(dat$Y, sigma = bangMod001EL$SigmaHat, log = T)) - (sum(out001EL$dEdge) + (sum(out001EL$bEdge) - p)/2) * log(n) / n

  bangExact05EL = calc_shd(out05EL$bEdge, out05EL$dEdge, dat$bidirectEdges, dat$directEdges)
  bangExact01EL = calc_shd(out01EL$bEdge, out01EL$dEdge, dat$bidirectEdges, dat$directEdges)
  bangExact001EL = calc_shd(out001EL$bEdge, out001EL$dEdge, dat$bidirectEdges, dat$directEdges)


  timeEL05_new <- system.time(out05EL_new <- ngBap::bang2(Y, K = K, level = .05, verbose = F, restrict = restrict, testType = "empLik"))[3]
  timeEL01_new <- system.time(out01EL_new <- ngBap::bang2(Y, K = K, level = .01, verbose = F, restrict = restrict, testType = "empLik"))[3]
  timeEL001_new <- system.time(out001EL_new <- ngBap::bang2(Y, K = K, level = .001, verbose = F, restrict = restrict, testType = "empLik"))[3]

  bangMod05EL_new <- BCD::ricf(out05EL_new$dEdge, out05EL_new$bEdge, t(dat$Y), tol = 1e-8)
  bangMod01EL_new <- BCD::ricf(out01EL_new$dEdge, out01EL_new$bEdge, t(dat$Y), tol = 1e-8)
  bangMod001EL_new <- BCD::ricf(out001EL_new$dEdge, out001EL_new$bEdge, t(dat$Y), tol = 1e-8)

  bangScore05EL_new = mean(mvtnorm::dmvnorm(dat$Y, sigma = bangMod05EL_new$SigmaHat, log = T)) - (sum(out05EL_new$dEdge) + (sum(out05EL_new$bEdge) - p)/2) * log(n) / n
  bangScore01EL_new = mean(mvtnorm::dmvnorm(dat$Y, sigma = bangMod01EL_new$SigmaHat, log = T)) - (sum(out01EL_new$dEdge) + (sum(out01EL_new$bEdge) - p)/2) * log(n) / n
  bangScore001EL_new = mean(mvtnorm::dmvnorm(dat$Y, sigma = bangMod001EL_new$SigmaHat, log = T)) - (sum(out001EL_new$dEdge) + (sum(out001EL_new$bEdge) - p)/2) * log(n) / n

  bangExact05EL_new = calc_shd(out05EL_new$bEdge, out05EL_new$dEdge, dat$bidirectEdges, dat$directEdges)
  bangExact01EL_new = calc_shd(out01EL_new$bEdge, out01EL_new$dEdge, dat$bidirectEdges, dat$directEdges)
  bangExact001EL_new = calc_shd(out001EL_new$bEdge, out001EL_new$dEdge, dat$bidirectEdges, dat$directEdges)

  trueMod <- BCD::ricf(dat$directEdges, dat$bidirectEdges, t(dat$Y), tol = 1e-8)


  ret <- c(trueScore = mean(mvtnorm::dmvnorm(dat$Y, sigma = trueMod$SigmaHat, log = T)) - (sum(dat$directEdges) + (sum(dat$bidirectEdges) - p)/2) * log(n) / n,

           bangScore05EL = bangScore05EL,
           bangScore01EL = bangScore01EL,
           bangScore001EL = bangScore001EL,

           bangExact05EL = bangExact05EL,
           bangExact01EL = bangExact01EL,
           bangExact001EL = bangExact001EL,

           bangScore05EL_new = bangScore05EL_new,
           bangScore01EL_new = bangScore01EL_new,
           bangScore001EL_new = bangScore001EL_new,

           bangExact05EL_new = bangExact05EL_new,
           bangExact01EL_new = bangExact01EL_new,
           bangExact001EL_new = bangExact001EL_new,




           timeEL05 = timeEL05, timeEL01 = timeEL01, timeEL001 = timeEL001,
           timeEL05_new = timeEL05_new, timeEL01_new = timeEL01_new, timeEL001_new = timeEL001_new)

  return(ret)

}



##########################################################
library(parallel)
sim.size <- 200
clust.size <- 15

p <- 6
### param.grid size: 288 ###
param.grid <- expand.grid(n = c(500, 1000, 2500, 10000, 25000, 50000), dist = c("gamma", "unif", "t", "lognormal"),
                          regime = c("sparse", "medium", "dense"), signs = c(T, F))
param.grid <- rbind(param.grid, param.grid)




n <- param.grid[runInd, 1]
dist <- as.character(param.grid[runInd, 2])
regime <- as.character(param.grid[runInd, 3])
signs <- param.grid[runInd, 4]

cover <- data.frame(p = rep(p, sim.size), n = rep(n, each = sim.size), dist = rep(dist, each = sim.size),
                    regime = rep(regime, sim.size), signs = rep(signs, sim.size))


if (dist == "gauss"){
  K <- 4
} else if (dist == "gamma") {
  K <- 3
} else if (dist == "unif") {
  K <- 4
} else if (dist == "t") {
  K <- 6
} else if (dist == "lognormal") {
  K <- 3
} else if (dist == "laplace") {
  K <- 4
}



if(regime == "sparse"){

  d <- p/2
  b <- p/2

} else if (regime == "medium") {

  d <- p
  b <- p

} else {

  d <- p * 1.5
  b <- p

}

cl <- makeCluster(clust.size)
clusterExport(cl, ls())


out <- parSapply(cl, 1:sim.size, function(i){one.run.baps(p = p, n = n, dist = dist, K = K, d = d, b = b, restrict = 1, signs = signs, simInd = i, runInd = runInd)})

out <- t(out)



stopCluster(cl)

cover <- cbind(cover, data.matrix(out))
cover <- data.frame(apply(cover, MAR = 2, unlist))

write.table(cover, paste("../resultsRev/bangComp/bap_",runInd,".csv", sep = ""), row.names = F, sep = ",")

####
p <- 6
### param.grid size: 288 ###
param.grid <- expand.grid(n = c(500, 1000, 2500, 10000, 25000, 50000), dist = c("gamma", "unif", "t", "lognormal"),
                          regime = c("sparse", "medium", "dense"), signs = c(T, F))
param.grid <- rbind(param.grid, param.grid)

i <- 1
dat <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bangComp/bap_", i, ".csv", sep =""))
for(i in 2:nrow(param.grid)){
  if(file.exists(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bangComp/bap_", i, ".csv", sep =""))){
    dat <- rbind(dat, read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bangComp/bap_", i, ".csv", sep ="")))
  }
}

names(dat)
out <- cbind(aggregate(bangExact05EL ~ n + dist + regime + signs, data = dat, FUN = mean),
      aggregate(bangExact05EL_new ~ n + dist + regime + signs, data = dat, FUN = mean)[,5],

      aggregate(bangExact01EL ~ n + dist + regime + signs, data = dat, FUN = mean)[,5],
      aggregate(bangExact01EL_new ~ n + dist + regime + signs, data = dat, FUN = mean)[,5],
      aggregate(bangExact001EL ~ n + dist + regime + signs, data = dat, FUN = mean)[,5],
      aggregate(bangExact001EL_new ~ n + dist + regime + signs, data = dat, FUN = mean)[,5])

colnames(out) <- c("n", "dist", "regime", "signs", paste(rep(c("old", "new"), times = 3), rep(c("05","01", "001"), each  = 2), sep = "_"))
mean(out[,5] <= out[,6])
mean(out[,7] <= out[,8])
mean(out[,9] <= out[,10])
out[which(out$signs == T),]

out_sd <- cbind(aggregate(bangExact05EL ~ n + dist + regime + signs, data = dat, FUN = sd)[,1:4],

             aggregate(bangExact01EL ~ n + dist + regime + signs, data = dat, FUN = sd)[,5]/ sqrt(500),
             aggregate(bangExact01EL_new ~ n + dist + regime + signs, data = dat, FUN = sd)[,5]/ sqrt(500),
             aggregate(bangExact001EL ~ n + dist + regime + signs, data = dat, FUN = sd)[,5]/ sqrt(500),
             aggregate(bangExact001EL_new ~ n + dist + regime + signs, data = dat, FUN = sd)[,5]/ sqrt(500))
colnames(out_sd) <- c("n", "dist", "regime", "signs", paste(rep(c("old", "new"), times = 3), rep(c("05","01", "001"), each  = 2), sep = "_"))

aggregate(bangExact05EL - bangExact05EL_new ~ n + dist + regime + signs, data = dat, FUN = mean)[,1:5]
aggregate(bangExact05EL - bangExact05EL_new ~ n + dist + regime + signs, data = dat, FUN = sd)[,5] / sqrt(500)
aggregate(bangExact05EL - bangExact05EL_new ~ n + dist + regime + signs, data = dat, FUN = mean)[,5]/ (aggregate(bangExact05EL - bangExact05EL_new ~ n + dist + regime + signs, data = dat, FUN = sd)[,5] / sqrt(500))
