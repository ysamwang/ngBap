p <- 6
param.grid <- expand.grid(n = c(10000, 25000, 50000), dist = c("gamma", "unif", "t", "lognormal"),
                          regime = c("sparse", "medium", "dense"))

param.grid <- rbind(param.grid, param.grid, param.grid, param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)

runInd <- 1
dat <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bowFree/bap6a_",runInd,".csv", sep = ""), sep = ",")
for(runInd in 2:nrow(param.grid)){
  dat <- rbind(dat,
               read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bowFree/bap6a_",runInd,".csv", sep = ""), sep = ",")
  )
}

p <- 6
param.grid <- expand.grid(n = c(2500, 5000, 7500), dist = c("gamma", "unif", "t", "lognormal"),
                          regime = c("sparse", "medium", "dense"))
param.grid <- rbind(param.grid, param.grid, param.grid, param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)
param.grid <- rbind(param.grid, param.grid)

runInd <- 1
dat1 <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bowFreeDH/bap6_",runInd,".csv", sep = ""))
names(dat1)
missing <- c()
for(runInd in 2:nrow(param.grid)){
  if(file.exists(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bowFreeDH/bap6_",runInd,".csv", sep = ""))){
    temp <- read.csv(paste("~/Dropbox/mixedGraphID/testOutputs/resultsRev/bowFreeDH/bap6_",runInd,".csv", sep = ""))

    dat1 <- rbind(dat1, temp)
  } else{
    missing <- c(missing, runInd)
  }
}
names(dat)[29:31] <- names(dat1)[29:31]

bapDat <- rbind(dat1, dat)

bapDat[which(bapDat$n > 7500),c(13:24, 29:34)] <- -1

outLen <- aggregate(cbind(bangExact05EL, bangExact01EL, bangExact001EL,
                          bangExact05DH, bangExact01DH, bangExact001DH,
                          rcdExact05, rcdExact01, rcdExact001) ~  n + dist + regime, data= bapDat, FUN = length)




outSHD_med <- aggregate(cbind(bangExact05EL, bangExact01EL, bangExact001EL,
                       bangExact05DH, bangExact01DH, bangExact001DH,
                       rcdExact05, rcdExact01, rcdExact001) ~  n + dist + regime, data= bapDat, FUN = median)
outSHD <- aggregate(cbind(bangExact05EL, bangExact01EL, bangExact001EL,
                          bangExact05DH, bangExact01DH, bangExact001DH,
                          rcdExact05, rcdExact01, rcdExact001) ~  n + dist + regime, data= bapDat, FUN = mean)

outSHD_sd <- aggregate(cbind(bangExact05EL, bangExact01EL, bangExact001EL,
                          bangExact05DH, bangExact01DH, bangExact001DH,
                          rcdExact05, rcdExact01, rcdExact001) ~  n + dist + regime, data= bapDat, FUN = sd)



isZero <- function(x){
  mean(x == 0)
}

outExact <- aggregate(cbind(bangExact05EL, bangExact01EL, bangExact001EL,
                            bangExact05DH, bangExact01DH, bangExact001DH,
                            rcdExact05, rcdExact01, rcdExact001) ~  n + dist + regime, data= bapDat, FUN = isZero)

closeToZero <- function(x){
  mean(abs(x) < 1e-10)
}

outEquiv <- aggregate(cbind(bangScore05EL- trueScore, bangScore01EL- trueScore, bangScore001EL- trueScore,
                            bangScore05DH- trueScore, bangScore01DH- trueScore, bangScore001DH- trueScore,
                            rcdScore05 - trueScore, rcdScore01 - trueScore, rcdScore001 - trueScore,
                            gbsScore - trueScore) ~  n + dist + regime, data= bapDat, FUN = closeToZero)

outLength <- aggregate(cbind(bangScore05EL- trueScore, bangScore01EL- trueScore, bangScore001EL- trueScore,
                            bangScore05DH- trueScore, bangScore01DH- trueScore, bangScore001DH- trueScore,
                            rcdScore05 - trueScore, rcdScore01 - trueScore, rcdScore001 - trueScore,
                            gbsScore - trueScore) ~  n + dist + regime, data= bapDat, FUN = length)

names(outEquiv) <- c(names(outExact), "GBS")


elInd <- 4:6
dhInd <- 7:9
rcdInd <- 10:12
# out[which(out$regime== "all"),]
# unifBap <- cbind(out[which(out$regime== "all"),1:3],
#       apply(out[which(out$regime== "all"),elInd], MAR = 1, FUN = min),
#       apply(out[which(out$regime== "all"),dhInd], MAR = 1, FUN = min),
#       apply(out[which(out$regime== "all"),rcdInd], MAR = 1, FUN = min))
# names(unifBap) <- c("n", "dist", "regime", "EL", "DH", "RCD")

bapSHD <- cbind(outSHD[which(outSHD$regime != "all"),1:3],
                 apply(outSHD[which(outSHD$regime != "all"),elInd], MAR = 1, FUN = min),
                 apply(outSHD[which(outSHD$regime != "all"),dhInd], MAR = 1, FUN = min),
                 apply(outSHD[which(outSHD$regime != "all"),rcdInd], MAR = 1, FUN = min))
names(bapSHD) <- c("n", "dist", "regime", "EL", "DH", "RCD")

bapSHD_med <- cbind(outSHD_med[which(outSHD_med$regime != "all"),1:3],
                apply(outSHD_med[which(outSHD_med$regime != "all"),elInd], MAR = 1, FUN = min),
                apply(outSHD_med[which(outSHD_med$regime != "all"),dhInd], MAR = 1, FUN = min),
                apply(outSHD_med[which(outSHD_med$regime != "all"),rcdInd], MAR = 1, FUN = min))
names(bapSHD_med) <- c("n", "dist", "regime", "EL", "DH", "RCD")


bapExact <- cbind(outExact[which(outExact$regime != "all"),1:3],
                   apply(outExact[which(outExact$regime != "all"), elInd], MAR = 1, FUN = max),
                   apply(outExact[which(outExact$regime != "all"), dhInd], MAR = 1, FUN = max),
                   apply(outExact[which(outExact$regime != "all"), rcdInd], MAR = 1, FUN = max))
names(bapExact) <- c("n", "dist", "regime", "EL", "DH", "RCD")


bapScore <- cbind(outEquiv[which(outEquiv$regime != "all"),1:3],
                  apply(outEquiv[which(outEquiv$regime != "all"),elInd], MAR = 1, FUN = max),
                  apply(outEquiv[which(outEquiv$regime != "all"),dhInd], MAR = 1, FUN = max),
                  apply(outEquiv[which(outEquiv$regime != "all"),rcdInd], MAR = 1, FUN = max),
                  outEquiv[which(outEquiv$regime != "all"),13])


names(bapScore) <- c("n", "dist", "regime", "EL", "DH", "RCD", "GBS")

setEPS()
postscript("~/Dropbox/Apps/Overleaf/BANG/figures/bapsHDNew.eps", width = 8, height = 5)
par(mfrow = c(4,3), mar = c(.3, .2, .3, .2), oma = c(4, 3, 1.5, 0))
for(dis in c("gamma", "lognormal", "unif", "t")){
for(reg in c("sparse", "medium", "dense")){


  ymax <- max(bapSHD[which(bapSHD$dist == dis), 4:6],
              bapSHD_med[which(bapSHD_med$dist == dis), 4:6]) * 1.05


  if(reg == "sparse"){
      plot(c(1:6), bapSHD[which(bapSHD$dist == dis & bapSHD$regime == reg), "EL"],
           ylim = c(0, ymax), type = "b", col = "red", pch = 19, ylab = "", xlab = "", xaxt = "n")
      mtext(dis, line = 2, side = 2)

      lines(c(1:6), bapSHD_med[which(bapSHD_med$dist == dis & bapSHD_med$regime == reg), "EL"],
            col = "red", type = "b", lty = 2,
            pch = 1)

    } else {
      plot(c(1:6), bapSHD[which(bapSHD$dist == dis & bapSHD$regime == reg), "EL"],
           ylim = c(0, ymax), type = "b", col = "red", pch = 19, ylab = "", xlab = "", xaxt = "n", yaxt = "n")

      lines(c(1:6), bapSHD_med[which(bapSHD_med$dist == dis & bapSHD_med$regime == reg), "EL"],
            col = "red", type = "b", lty = 2,
            pch = 1)

    }
    abline(h = seq(2, 14, by = 2), lty = 3, col = "gray", lwd = .5)

    if(dis == "gamma"){
      mtext(reg, side = 3, line = .2)
    }

    if(dis == "t"){
      axis(side = 1, at = c(1:6), labels = c(25, 50, 75, 100, 250, 500))
    }

    lines(c(1:3), bapSHD[which(bapSHD$dist == dis & bapSHD$regime == reg & bapSHD$n < 10000), "DH"],
          col = "blue", type = "b",
          pch = 19)

    lines(c(1:3), bapSHD_med[which(bapSHD_med$dist == dis & bapSHD_med$regime == reg & bapSHD_med$n < 10000), "DH"],
          col = "blue", type = "b", lty = 2,
          pch = 1)

    lines(c(1:3), bapSHD[which(bapSHD$dist == dis & bapSHD$regime == reg & bapSHD$n < 10000), "RCD"],
          col = "black", type = "b", pch = 19)


    lines(c(1:3), bapSHD_med[which(bapSHD_med$dist == dis & bapSHD_med$regime == reg& bapSHD_med$n < 10000), "RCD"],
          col = "black", type = "b", lty = 2,
          pch = 1)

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
postscript("~/Dropbox/Apps/Overleaf/BANG/figures/bapsExactNew.eps", width = 8, height = 5)

par(mfrow = c(4,3), mar = c(.3, .2, .3, .2), oma = c(4, 3, 1.5, 0))
for(dis in c("gamma", "lognormal", "unif", "t")){
  for(reg in c("sparse", "medium", "dense")){


    if(reg == "sparse"){
      plot(c(1:6), bapExact[which(bapExact$dist == dis & bapExact$regime == reg), "EL"],
           ylim = c(0, 1), type = "b", col = "red", pch = 19, ylab = "", xlab = "", xaxt = "n", lwd = 1.5)
      mtext(dis, line = 2, side = 2)

    } else {
      plot(c(1:6), bapExact[which(bapExact$dist == dis & bapExact$regime == reg), "EL"],
           ylim = c(0, 1), type = "b", col = "red", pch = 19, ylab = "", xlab = "", xaxt = "n", yaxt = "n", lwd = 1.5)
    }
    abline(h = seq(2, 14, by = 2), lty = 3, col = "gray", lwd = .5)

    if(dis == "gamma"){
      mtext(reg, side = 3, line = .2)
    }

    if(dis == "t"){
      axis(side = 1, at = c(1:6), labels = c(25, 50, 75, 100, 250, 500))
    }

    lines(c(1:3), bapExact[which(bapExact$dist == dis & bapExact$regime == reg & bapExact$n < 10000), "DH"],
          col = "blue", type = "b",
          pch = 19, lwd = 1.5)
    lines(c(1:3), bapExact[which(bapExact$dist == dis & bapExact$regime == reg & bapExact$n < 10000), "RCD"],
          col = "black", type = "b", pch = 19, lwd = 1.5)



    # lines(c(1:6), bapScore[which(bapScore$dist == dis & bapScore$regime == reg), "EL"],
    #       col = "red", type = "b",
    #       pch = 21, lty = 3)
    # lines(c(1:3), bapScore[which(bapScore$dist == dis & bapScore$regime == reg & bapScore$n < 10000), "DH"],
    #       col = "blue", type = "b",
    #       pch = 21, lty = 3)
    # lines(c(1:3), bapScore[which(bapScore$dist == dis & bapScore$regime == reg & bapScore$n < 10000), "RCD"],
    #       col = "black", type = "b", pch = 21, lty = 3)

    lines(c(1:6), bapScore[which(bapScore$dist == dis & bapScore$regime == reg), "GBS"],
          col = "green", type = "b", pch = 21, lty = 3)

  }
}

par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")


legend("bottomleft", legend =c("BANG EL", "BANG DH", "RCD", "GBS"),
       col = c("red", "blue", "black", "green"), pch = c(19, 19, 19), cex = 1, xpd = T, horiz = T, inset = c(.03, .01))
legend("bottomright", legend =c("Exact", "Equiv"),
       col = c("black"), pch = c(""), cex = 1, xpd = T, horiz = T, inset = c(.03, .01), lty = c(1,2))
dev.off()









