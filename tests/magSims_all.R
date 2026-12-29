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

checkAncest <- function(adj){
  p <- ncol(adj)
  directedEdges <- (adj == 1) + 0
  bidirectedEdges <- (adj == 100) + diag(p)
  totalEdges <- (solve(diag(p) - directedEdges) - diag(p)) != 0

  return(all(totalEdges + bidirectedEdges <= 1))
}


one.run.mags <- function(p, n,  dist, K = 4,restrict = 1, simInd, runInd, d = NULL, b = NULL){


  dat <- ngBap::rBAP(n = n, p = p, dist = dist, d = d, b = b,
                       shuffle = T, signs = F, ancestral = T)



  Y <- scale(round(dat$Y, 8), scale = F, center = T)

  truePAG <- ngBap::mag2pag(dat$direc, dat$bidirectEdges)

  timeEL05 <- system.time(out05EL <- ngBap::bang(Y, K = K, level = .05, verbose = F, restrict = restrict, testType = "empLik"))[3]
  timeEL01 <- system.time(out01EL <- ngBap::bang(Y, K = K, level = .01, verbose = F, restrict = restrict, testType = "empLik"))[3]
  timeEL001 <- system.time(out001EL <- ngBap::bang(Y, K = K, level = .001, verbose = F, restrict = restrict, testType = "empLik"))[3]


  bangMAG05EL = all(ngBap::mag2pag(out05EL$dEdge, out05EL$bEdge)@amat == truePAG@amat)
  bangMAG01EL = all(ngBap::mag2pag(out01EL$dEdge, out01EL$bEdge)@amat == truePAG@amat)
  bangMAG001EL = all(ngBap::mag2pag(out001EL$dEdge, out001EL$bEdge)@amat == truePAG@amat)

  bangExact05EL = calc_shd(out05EL$bEdge, out05EL$dEdge, dat$bidirectEdges, dat$directEdges)
  bangExact01EL = calc_shd(out01EL$bEdge, out01EL$dEdge, dat$bidirectEdges, dat$directEdges)
  bangExact001EL = calc_shd(out001EL$bEdge, out001EL$dEdge, dat$bidirectEdges, dat$directEdges)



  timeGBS <- system.time(gbap_out <- greedyBAPs::greedySearch(cov(Y), n = n, n.restarts = 100))[3]
  gbapB <- t(ifelse(gbap_out$final.bap == 1, 1, 0))
  gbapOm <- ifelse(gbap_out$final.bap == 100, 1, 0) + diag(rep(1, p))
  gbsMAG =  all(ngBap::mag2pag(gbapB, gbapOm)@amat == truePAG@amat)




  timeFCI05 <- system.time(fciPAG05 <- pcalg::fciPlus(suffStat = list(C = cor(Y), n = n), indepTest = pcalg::gaussCItest, alpha = .05, p = p, verbose = F))[3]
  timeFCI01 <- system.time(fciPAG01 <- pcalg::fciPlus(suffStat = list(C = cor(Y), n = n), indepTest = pcalg::gaussCItest, alpha = .01, p = p, verbose = F))[3]
  timeFCI001 <- system.time(fciPAG001 <- pcalg::fciPlus(suffStat = list(C = cor(Y), n = n), indepTest = pcalg::gaussCItest, alpha = .001, p = p, verbose = F))[3]

  fciMAG05 = all(fciPAG05@amat == truePAG@amat)
  fciMAG01 = all(fciPAG01@amat == truePAG@amat)
  fciMAG001 = all(fciPAG001@amat == truePAG@amat)



  if(n < 10000) {

    timeDH05 <- system.time(out05DH <- ngBap::bang(Y, K = K, level = .05, verbose = F, restrict = restrict, testType = "dhsic"))[3]
    timeDH01 <- system.time(out01DH <- ngBap::bang(Y, K = K, level = .01, verbose = F, restrict = restrict, testType = "dhsic"))[3]
    timeDH001 <- system.time(out001DH <- ngBap::bang(Y, K = K, level = .001, verbose = F, restrict = restrict, testType = "dhsic"))[3]


    bangMAG05DH = all(ngBap::mag2pag(out05DH$dEdge, out05DH$bEdge)@amat == truePAG@amat)
    bangMAG01DH = all(ngBap::mag2pag(out01DH$dEdge, out01DH$bEdge)@amat == truePAG@amat)
    bangMAG001DH = all(ngBap::mag2pag(out001DH$dEdge, out001DH$bEdge)@amat == truePAG@amat)

    bangExact05DH = calc_shd(out05DH$bEdge, out05DH$dEdge, dat$bidirectEdges, dat$directEdges)
    bangExact01DH = calc_shd(out01DH$bEdge, out01DH$dEdge, dat$bidirectEdges, dat$directEdges)
    bangExact001DH = calc_shd(out001DH$bEdge, out001DH$dEdge, dat$bidirectEdges, dat$directEdges)




    ### Write data to disk, and then run RCD and pass adjacency matrix back to R
    write.csv(round(Y, 8), paste("temp/mag_obs_",runInd, "_", simInd, ".csv", sep = ""), row.names = F)

    system(paste('python3 rcd_sim2_call.py ', runInd, ' ', simInd, sep = ""), wait = T)

    rcd_adj_05 <- read.csv(paste("temp/rcd_mag05_", runInd, "_", simInd, ".csv", sep = ""), header=T)[, -1]
    rcd05_dEdge <- ifelse(is.na(rcd_adj_05), 0, rcd_adj_05 != 0)
    rcd05_bEdge <- is.na(rcd_adj_05) + diag(p)

    rcd_adj_01 <- read.csv(paste("temp/rcd_mag01_", runInd, "_", simInd, ".csv", sep = ""), header=T)[,-1]
    rcd01_dEdge <- ifelse(is.na(rcd_adj_01), 0, rcd_adj_01 != 0)
    rcd01_bEdge <- is.na(rcd_adj_01) + diag(p)

    rcd_adj_001 <- read.csv(paste("temp/rcd_mag001_", runInd, "_", simInd, ".csv", sep = ""), header=T)[,-1]
    rcd001_dEdge <- ifelse(is.na(rcd_adj_001), 0, rcd_adj_001 != 0)
    rcd001_bEdge <- is.na(rcd_adj_001) + diag(p)

    rcd_time <- c(unlist(read.csv(paste("temp/rcd_mag_time_", runInd, "_", simInd, ".csv", sep = ""), header=T)[,-1]))

    rcdMAG05 = all(ngBap::mag2pag(rcd05_dEdge, rcd05_bEdge)@amat == truePAG@amat)
    rcdMAG01 = all(ngBap::mag2pag(rcd01_dEdge, rcd01_bEdge)@amat == truePAG@amat)
    rcdMAG001 = all(ngBap::mag2pag(rcd001_dEdge, rcd001_bEdge)@amat == truePAG@amat)


    rcdExact05 = calc_shd(rcd05_bEdge, rcd05_dEdge, dat$bidirectEdges, dat$directEdges)
    rcdExact01 = calc_shd(rcd01_bEdge, rcd01_dEdge, dat$bidirectEdges, dat$directEdges)
    rcdExact001 = calc_shd(rcd001_bEdge, rcd001_dEdge, dat$bidirectEdges, dat$directEdges)


    system(paste("rm temp/*mag*_", runInd, "_", simInd, ".csv", sep = ""))



  } else {

    bangMAG05DH = NA
    bangMAG01DH = NA
    bangMAG001DH = NA

    bangExact01DH = NA
    bangExact001DH = NA
    bangExact05DH = NA
    timeDH05 <- NA; timeDH01 <- NA; timeDH001 <- NA;

    rcdMAG05 = NA
    rcdMAG01 = NA
    rcdMAG001 = NA

    rcdExact05 = NA
    rcdExact01 = NA
    rcdExact001 = NA
    rcd_time <- rep(NA, 3)

  }






  ret <- c(
    bangMAG05EL = bangMAG05EL, bangMAG01EL = bangMAG01EL, bangMAG001EL = bangMAG001EL,
    bangExact05EL = bangExact05EL, bangExact01EL = bangExact01EL, bangExact001EL = bangExact001EL,
    bangMAG05DH = bangMAG05DH, bangMAG01DH = bangMAG01DH, bangMAG001DH = bangMAG001DH,
    bangExact05DH = bangExact05DH, bangExact01DH = bangExact01DH, bangExact001DH = bangExact001DH,

    rcdMAG05 = rcdMAG05,  rcdMAG01 = rcdMAG01, rcdMAG001= rcdMAG001,
    rcdExact05= rcdExact05, rcdExact01= rcdExact01, rcdExact001 = rcdExact001,

    gbsMAG = gbsMAG,
    fciMAG05 = fciMAG05, fciMAG01 = fciMAG01, fciMAG001 = fciMAG001,

    timeEL05 = timeEL05, timeEL01 = timeEL01, timeEL001 = timeEL001,
    timeDH05 = timeDH05, timeDH01 = timeDH01, timeDH001 = timeDH001,
    timeRCD05 = rcd_time[1], timeRCD01 =  rcd_time[2], timeRCD001 =  rcd_time[3],
    timeGBS = timeGBS,
    timeFCI05 = timeFCI05, timeFCI01 = timeFCI01, timeFCI001 = timeFCI001)

  return(ret)

}



##########################################################
library(parallel)
sim.size <- 10
clust.size <- 6

p <- 6
### param.grid size: 180 ###
param.grid <- expand.grid(n = c(10000, 25000, 50000), dist = c("gamma", "unif", "t", "lognormal"),
                          regime = c("sparse", "medium", "dense"))

param.grid <- rbind(param.grid, param.grid, param.grid, param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)




n <- param.grid[runInd, 1]
dist <- as.character(param.grid[runInd, 2])
regime <- as.character(param.grid[runInd, 3])

cover <- data.frame(p = rep(p, sim.size), n = rep(n, each = sim.size), dist = rep(dist, each = sim.size),
                    regime = rep(regime, each = sim.size))


if (dist == "gauss"){
  K <- 4
} else if (dist == "gamma") {
  K <- 3
} else if (dist == "unif") {
  K <- 4
} else if (dist == "t") {
  K <- 4
} else if (dist == "lognormal") {
  K <- 3
} else if (dist == "laplace") {
  K <- 4
}

if(regime == "sparse"){
  d <- b <- p/2
} else if (regime == "medium"){
  d <- b <- p
} else if (regime == "dense"){
  d <- p * 1.5
  b <- p
} else if (regime == "all"){
  d <- b <- NULL
}

if(dist == "t"){


cl <- makeCluster(clust.size)
clusterExport(cl, ls())


out <- parSapply(cl, 1:sim.size, function(i){one.run.mags(p = p, n = n, dist = dist, K = K,
                                                          restrict = 1, simInd = i, runInd = runInd, d = d, b = b)})

out <- t(out)



stopCluster(cl)

cover <- cbind(cover, data.matrix(out))
cover <- data.frame(apply(cover, MAR = 2, unlist))

write.table(cover, paste("../resultsRev/mag/mag6a_",runInd,".csv", sep = ""), row.names = F, sep = ",")
}
####
# param.grid <- expand.grid(n = c(10000, 25000, 50000), dist = c("gamma", "unif", "t", "lognormal"),
#                           regime = c("sparse", "medium", "dense"))
#
# param.grid <- rbind(param.grid, param.grid, param.grid, param.grid, param.grid)
#
# runInd <- 1
# dat <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/mag/mag6_",runInd,".csv", sep = ""), sep = ",")
# for(runInd in 2:nrow(param.grid)){
#   dat <- rbind(dat,
#                read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/mag/mag6_",runInd,".csv", sep = ""), sep = ",")
#   )
# }
#
# dat[, c(11:22, 30:35)] <- -1
#
# param.grid <- expand.grid(n = c(10000, 25000, 50000), dist = c("gamma", "unif", "t", "lognormal"),
#                           regime = c("sparse", "medium", "dense"))
#
# param.grid <- rbind(param.grid, param.grid, param.grid, param.grid, param.grid)
# param.grid <- rbind(param.grid, param.grid)
#
# runInd <- 1
# dat1 <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/mag/mag6a_",runInd,".csv", sep = ""), sep = ",")
# for(runInd in 2:nrow(param.grid)){
#   if(file.exists(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/mag/mag6a_",runInd,".csv", sep = ""))){
#     temp <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/mag/mag6a_",runInd,".csv", sep = ""))
#
#     dat1 <- rbind(dat1, temp)
#   } else{
#     missing <- c(missing, runInd)
#   }
#
# }
#
# outSHD <- aggregate(cbind(bangExact05EL, bangExact01EL, bangExact001EL) ~  n + dist + regime, data= dat, FUN = mean)
# outSHD1 <- aggregate(cbind(bangExact05EL, bangExact01EL, bangExact001EL) ~  n + dist + regime, data= dat1, FUN = mean)
#


