p <- 6
### param.grid size: 240 ###
param.grid <- expand.grid(n = c(10000, 25000, 50000), dist = c("gamma", "unif", "t", "lognormal"),
                          regime = c("sparse", "medium", "dense"))

param.grid <- rbind(param.grid, param.grid, param.grid, param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)

runInd <- 1
dat <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/mag/mag6a_",runInd,".csv", sep = ""), sep = ",")
for(runInd in 2:nrow(param.grid)){
  dat <- rbind(dat,
               read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/mag/mag6a_",runInd,".csv", sep = ""), sep = ",")
  )
}


p <- 6
### param.grid size: 240 ###
param.grid <- expand.grid(n = c(2500, 5000, 7500), dist = c("gamma", "unif", "t", "lognormal"),
                          regime = c("sparse", "medium", "dense"))
param.grid <- rbind(param.grid, param.grid, param.grid, param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)

runInd <- 1
dat1 <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/magDH/mag6a_",runInd,".csv", sep = ""))
names(dat1)

missing <- c()
for(runInd in 2:nrow(param.grid)){
  if(file.exists(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/magDH/mag6a_",runInd,".csv", sep = ""))){
    temp <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/magDH/mag6a_",runInd,".csv", sep = ""))

    dat1 <- rbind(dat1, temp)
  } else{
    missing <- c(missing, runInd)
  }
}

names(dat) <- names(dat1)

magDat <- rbind(dat1, dat)
names(magDat)


magDat[which(magDat$n > 7500),c(11:22, 30:35)] <- -1


outSHD <- aggregate(cbind(bangExact05EL, bangExact01EL, bangExact001EL,
                       bangExact05DH, bangExact01DH, bangExact001DH,
                       rcdExact05, rcdExact01, rcdExact001) ~  n + dist + regime, data= magDat, FUN = mean)

outSHD_med <- aggregate(cbind(bangExact05EL, bangExact01EL, bangExact001EL,
                          bangExact05DH, bangExact01DH, bangExact001DH,
                          rcdExact05, rcdExact01, rcdExact001) ~  n + dist + regime, data= magDat, FUN = median)


isZero <- function(x){
  mean(x == 0)
}
outExact <- aggregate(cbind(bangExact05EL, bangExact01EL, bangExact001EL,
                            bangExact05DH, bangExact01DH, bangExact001DH,
                            rcdExact05, rcdExact01, rcdExact001) ~  n + dist + regime, data= magDat, FUN = isZero)


outEquiv <- aggregate(cbind(bangMAG05EL, bangMAG01EL, bangMAG001EL,
                            bangMAG05DH, bangMAG01DH, bangMAG001DH,
                            rcdMAG05, rcdMAG01, rcdMAG001,
                            fciMAG05, fciMAG01, fciMAG001,
                            gbsMAG) ~  n + dist + regime, data= magDat, FUN = mean)

outLength <- aggregate(cbind(bangMAG05EL, bangMAG01EL, bangMAG001EL,
                            bangMAG05DH, bangMAG01DH, bangMAG001DH,
                            rcdMAG05, rcdMAG01, rcdMAG001,
                            fciMAG05, fciMAG01, fciMAG001,
                            gbsMAG) ~  n + dist + regime, data= magDat, FUN = length)

elInd <- 4:6
dhInd <- 7:9
rcdInd <- 10:12
fciInd <- 13:15

magSHD <- cbind(outSHD[which(outSHD$regime != "all"),1:3],
                 apply(outSHD[which(outSHD$regime != "all"),elInd], MAR = 1, FUN = min),
                 apply(outSHD[which(outSHD$regime != "all"),dhInd], MAR = 1, FUN = min),
                 apply(outSHD[which(outSHD$regime != "all"),rcdInd], MAR = 1, FUN = min))
names(magSHD) <- c("n", "dist", "regime", "EL", "DH", "RCD")


magSHD_med <- cbind(outSHD_med[which(outSHD_med$regime != "all"),1:3],
                apply(outSHD_med[which(outSHD_med$regime != "all"),elInd], MAR = 1, FUN = min),
                apply(outSHD_med[which(outSHD_med$regime != "all"),dhInd], MAR = 1, FUN = min),
                apply(outSHD_med[which(outSHD_med$regime != "all"),rcdInd], MAR = 1, FUN = min))
names(magSHD_med) <- c("n", "dist", "regime", "EL", "DH", "RCD")


magExact <- cbind(outExact[which(outExact$regime != "all"),1:3],
                   apply(outExact[which(outExact$regime != "all"),elInd], MAR = 1, FUN = max),
                   apply(outExact[which(outExact$regime != "all"),dhInd], MAR = 1, FUN = max),
                   apply(outExact[which(outExact$regime != "all"),rcdInd], MAR = 1, FUN = max))
names(magExact) <- c("n", "dist", "regime", "EL", "DH", "RCD")

magScore <- cbind(outEquiv[which(outEquiv$regime != "all"),1:3],
                  apply(outEquiv[which(outEquiv$regime != "all"),elInd], MAR = 1, FUN = max),
                  apply(outEquiv[which(outEquiv$regime != "all"),dhInd], MAR = 1, FUN = max),
                  apply(outEquiv[which(outEquiv$regime != "all"),rcdInd], MAR = 1, FUN = max),
                  apply(outEquiv[which(outEquiv$regime != "all"),fciInd], MAR = 1, FUN = max),
                  outEquiv[which(outEquiv$regime != "all"),16])
names(magScore) <- c("n", "dist", "regime", "EL", "DH", "RCD", "FCI", "GBS")


setEPS()
postscript("~/Dropbox/Apps/Overleaf/BANG/figures/magsHDNew.eps", width = 8, height = 5)
par(mfrow = c(4,3), mar = c(1, .2, 2, .2), oma = c(4, 3, 0, 0))
for(dis in c("gamma", "lognormal", "unif", "t")){
  for(reg in c("sparse", "medium", "dense")){

    ymax <- max(magSHD[which(magSHD$dist == dis), 4:6]) * 1.05


    if(reg == "sparse"){
      plot(c(1:6), magSHD[which(magSHD$dist == dis & magSHD$regime == reg), "EL"],
           ylim = c(0, ymax), type = "b", col = "red", pch = 19, ylab = "", xlab = "", xaxt = "n")

      lines(c(1:6), magSHD_med[which(magSHD_med$dist == dis & magSHD_med$regime == reg), "EL"],
           ylim = c(0, ymax), type = "b", col = "red", pch = 21, ylab = "", xlab = "", xaxt = "n", lty = 2)
      mtext(dis, line = 2, side = 2)

    } else {
      plot(c(1:6), magSHD[which(magSHD$dist == dis & magSHD$regime == reg), "EL"],
           ylim = c(0, ymax), type = "b", col = "red", pch = 19, ylab = "", xlab = "", xaxt = "n", yaxt = "n")

      lines(c(1:6), magSHD_med[which(magSHD_med$dist == dis & magSHD_med$regime == reg), "EL"],
            ylim = c(0, ymax), type = "b", col = "red", pch = 21, ylab = "", xlab = "", xaxt = "n", lty = 2)
    }
    abline(h = seq(2, 14, by = 2), lty = 3, col = "gray", lwd = .5)

    if(dis == "gamma"){
      mtext(reg, side = 3, line = .2)
    }
    if(dis == "t"){
      axis(side = 1, at = c(1:6), labels = c(25, 50, 75, 100, 250, 500))
    }

    lines(c(1:3), magSHD[which(magSHD$dist == dis & magSHD$regime == reg & magSHD$n < 10000), "DH"],
          col = "blue", type = "b",
          pch = 19)
    lines(c(1:3), magSHD_med[which(magSHD_med$dist == dis & magSHD_med$regime == reg & magSHD$n < 10000), "DH"],
          col = "blue", type = "b",
          pch = 21, lty = 2)

    lines(c(1:3), magSHD[which(magSHD$dist == dis & magSHD$regime == reg & magSHD$n < 10000), "RCD"],
          col = "black", type = "b", pch = 19)

    lines(c(1:3), magSHD_med[which(magSHD_med$dist == dis & magSHD_med$regime == reg & magSHD$n < 10000), "RCD"],
          col = "black", type = "b", pch = 21, lty = 2)
  }
}



par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")


legend("bottomleft", legend =c("BANG EL", "BANG DH", "RCD"),
       col = c("red", "blue", "black"), pch = c(19, 19, 19), cex = 1, xpd = T, horiz = T, inset = c(.03, .01))
legend("bottomright", legend =c("Mean", "Median"),
       col = c("black"), lty = c(1,2), cex = 1, xpd = T, horiz = T, inset = c(.03, .01))
dev.off()



setEPS()
postscript("~/Dropbox/Apps/Overleaf/BANG/figures/magsExactNew.eps", width = 8, height = 5)

par(mfrow = c(4,3), mar = c(1, .2, 2, .2), oma = c(4, 3, 0, 0))

for(dis in c("gamma", "lognormal", "unif", "t")){
  for(reg in c("sparse", "medium", "dense")){

    if(reg == "sparse"){
      plot(c(1:6), magExact[which(magExact$dist == dis & magExact$regime == reg), "EL"],
           ylim = c(0, 1), type = "b", col = "red", pch = 19, ylab = "", xlab = "", xaxt = "n", lwd = 1.5)
      mtext(dis, line = 2, side = 2)

    } else {
      plot(c(1:6), magExact[which(magExact$dist == dis & magExact$regime == reg), "EL"],
           ylim = c(0, 1), type = "b", col = "red", pch = 19, ylab = "", xlab = "", xaxt = "n", yaxt = "n", lwd = 1.5)
    }
    abline(h = seq(2, 14, by = 2), lty = 3, col = "gray", lwd = .5)

    if(dis == "gamma"){
      mtext(reg, side = 3, line = .2)
    }
    if(dis == "t"){
      axis(side = 1, at = c(1:6), labels = c(25, 50, 75, 100, 250, 500))
    }

    lines(c(1:3), magExact[which(magExact$dist == dis & magExact$regime == reg & magExact$n < 10000), "DH"],
          col = "blue", type = "b",
          pch = 19, lwd = 1.5)
    lines(c(1:3), magExact[which(magExact$dist == dis & magExact$regime == reg & magExact$n < 10000), "RCD"],
          col = "black", type = "b", pch = 19, lwd = 1.5)



    # lines(c(1:6), magScore[which(magScore$dist == dis & magScore$regime == reg), "EL"],
    #       col = "red", type = "b",
    #       pch = 21, lty = 2)
    # lines(c(1:3), magScore[which(magScore$dist == dis & magScore$regime == reg & magScore$n < 10000), "DH"],
    #       col = "blue", type = "b",
    #       pch = 21, lty = 2)
    # lines(c(1:3), magScore[which(magScore$dist == dis & magScore$regime == reg & magScore$n < 10000), "RCD"],
    #       col = "black", type = "b", pch = 21, lty = 2)
    #
    # lines(c(1:6), magScore[which(magScore$dist == dis & magScore$regime == reg), "GBS"],
    #       col = "green", type = "b", pch = 21, lty = 2)
    #
    # lines(c(1:6), magScore[which(magScore$dist == dis & magScore$regime == reg), "FCI"],
    #       col = "orange", type = "b", pch = 21, lty = 2)

  }
}

par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")


legend("bottomleft", legend =c("BANG EL", "BANG DH", "RCD", "GBS", "FCI"),
       col = c("red", "blue", "black", "green", "orange"), pch = c(19), cex = 1, xpd = T, horiz = T, inset = c(.03, .01))
legend("bottomright", legend =c("Exact", "Equiv"),
       col = c("black"), pch = c(""), cex = 1, xpd = T, horiz = T, inset = c(.03, .01), lty = c(1,2))
dev.off()



