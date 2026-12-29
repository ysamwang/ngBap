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
# 10/15/22: Setting with p = 16
#

calc_shd <- function(B, D, trueB, trueD){
  p <- ncol(B)
  est <- ifelse(D == 1, 1, ifelse(t(D) == 1, 2, ifelse(B == 1, 3, 0)))
  truth <- ifelse(trueD == 1, 1, ifelse(t(trueD) == 1, 2, ifelse(trueB == 1, 3, 0)))
  sum(est[lower.tri(est)] != truth[lower.tri(est)])
}

one.run.baps <- function(p, n,  dist, K = 4, restrict = 1, signs = F, d = d, b = b){

  dat <- ngBap::rBAP(n = n, p = p, dist = dist, d = d, b = b,
                     shuffle = T, signs = F, ancestral = F)

  Y <- scale(round(dat$Y, 8), scale = F, center = T)

  t1 <- system.time(out05EL <- ngBap::bang(Y, K = K, level = .05, verbose = T, restrict = restrict, testType = "empLik"))
  t2 <- system.time(out01EL <- ngBap::bang(Y, K = K, level = .01, verbose = F, restrict = restrict, testType = "empLik"))
  t3 <- system.time(out001EL <- ngBap::bang(Y, K = K, level = .001, verbose = F, restrict = restrict, testType = "empLik"))


  bangExact05EL = calc_shd(out05EL$bEdge, out05EL$dEdge, dat$bidirectEdges, dat$directEdges)
  bangExact01EL = calc_shd(out01EL$bEdge, out01EL$dEdge, dat$bidirectEdges, dat$directEdges)
  bangExact001EL = calc_shd(out001EL$bEdge, out001EL$dEdge, dat$bidirectEdges, dat$directEdges)

  ret <- matrix(
    c(bangExact05EL, t1[3],
      bangExact01EL, t2[3],
      bangExact001EL, t3[3]), nrow = 1)

  colnames(ret) <- paste(rep(c("shd", "time"), times = 3), rep(c("05", "01", "001"), each = 2), sep = "_")

  return(ret)

}



##########################################################
library(parallel)
p <- 15
sim.size <- 1

### param.grid size: 320 ###
param.grid <- expand.grid(n = c(5000, 10000, 25000, 50000), dist = c("gamma"))
param.grid <- rbind(param.grid, param.grid, param.grid, param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid, param.grid, param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)


n <- param.grid[runInd, 1]
dist <- as.character(param.grid[runInd, 2])


cover <- data.frame(p = rep(p, sim.size), n = rep(n, each = sim.size), dist = rep(dist, each = sim.size))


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



cover <- data.frame(p = rep(p, sim.size), n = rep(n, each = sim.size),
                    dist = rep(dist, each = sim.size))

out <- one.run.baps(p = p, n = n, dist = dist, K = K, d = 25, b = 20)


cover <- data.frame(cover, t(out))


write.table(cover, paste("../resultsRev/bapLarge/bapLarge6a_",runInd,".csv", sep = ""), row.names = F, sep = ",")



# ## param.grid size: 288 ###
param.grid <- expand.grid(n = c(5000, 10000, 25000, 50000), dist = c("gamma"))
param.grid <- rbind(param.grid, param.grid, param.grid, param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid, param.grid, param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)

missing <- c()
runInd <- 1
temp <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bapLarge/bapLarge6a_",runInd,".csv", sep = ""),sep = ",")
dat <- c(p = temp[1, 1], n = temp[1,2], unlist(temp[,4]))

for(runInd in 2:nrow(param.grid)){
  if(file.exists(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bapLarge/bapLarge6a_",runInd,".csv", sep = ""))){
    temp <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bapLarge/bapLarge6a_",runInd,".csv", sep = ""),sep = ",")
    dat <- rbind(dat,
                 c(p = temp[1, 1], n = temp[1,2], unlist(temp[,4])))

  } else{
    missing <- c(missing, runInd)
  }
}

colnames(dat) <- c("p", "n", "shd05", "time05",  "shd01", "time01",  "shd001", "time001")


aggregate(cbind(shd05, shd01, shd001) ~ n, FUN = length, data = dat)
shd_med <- aggregate(cbind(shd05, shd01, shd001) ~ n, FUN = median, data = dat)
shd_mean <- aggregate(cbind(shd05, shd01, shd001) ~ n, FUN = mean, data = dat)
shd_exact <- aggregate(cbind(shd05 == 0, shd01 == 0, shd001 == 0) ~ n, FUN = mean, data = dat)
avg_time <- aggregate(cbind(time05, time01, time001) ~ n, FUN = mean, data = dat)

tab <- cbind(shd_med,shd_exact[,-1], round(avg_time[, -1], 1))

library(kableExtra)
collapse_rows(kable(tab, format = "latex", row.names = F, booktabs = F))

kbl(tab,  format = "latex", row.names = F, booktabs = T) %>%
  kable_styling() %>%
  add_header_above(c(" " = 1, "Med. SHD" = 3, "Exact Recov" = 3, "Time (sec)" = 3))

