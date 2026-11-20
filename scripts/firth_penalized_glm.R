# Grouped or individual binomial mean-bias reduction, evaluated in server process only.
dat <- read.delim(file("stdin"),header=FALSE,colClasses="numeric",check.names=FALSE)
x <- as.matrix(dat[,-c(1L,2L),drop=FALSE])
colnames(x) <- paste0("p",seq_len(ncol(x)))
d <- data.frame(success=dat[[1L]],fail=dat[[2L]]-dat[[1L]],x,check.names=FALSE)
fit <- suppressWarnings(glm(cbind(success,fail) ~ . - 1, data=d,family=binomial(),
                            method=brglm2::brglmFit,type="AS_mean",maxit=1000L,epsilon=1e-9))
if (!isTRUE(fit$converged)) quit(status=2L)
tab <- coef(summary(fit))
options(digits=17)
write.table(tab[,c(1L,2L),drop=FALSE],sep="\t",row.names=FALSE,col.names=FALSE,quote=FALSE)
