library("glmnet")
library("survival")
library(ggplot2)
library(kernelshap)
library(shapviz)

trainFile = "PCAmergetime.txt"    
setwd("E:\\PM\\43SHAPP")     #


rt = read.table(trainFile, header = T, sep = "\t", check.names = F, row.names = 1)


multiCox <- coxph(Surv(futime, fustat) ~ ., data = rt)
multiCox = step(multiCox, direction = "both")


fit = additive_shap(multiCox, rt[, -c(1, 2)])
shp <- shapviz(fit, X_pred = rt[, -c(1, 2)], X = rt[, -c(1, 2)], interactions = T)

important = sort(colMeans(abs(shp$S)), decreasing = T)
showVars = names(important)


pdf(file = "barplot.pdf", width = 6, height = 6)
sv_importance(shp, kind = "bar", show_numbers = TRUE) + theme_bw()
dev.off()


bee_plot <- sv_importance(shp, kind = "bee", show_numbers = TRUE) +
  theme_bw() + scale_color_distiller(palette = "RdBu")  
pdf(file = "bee.pdf", width = 7, height = 6)
print(bee_plot)  # 绘制图形并保存
dev.off()


pdf(file = "waterfall.pdf", width = 7, height = 5)
sv_waterfall(shp, row_id = 4)
dev.off()


pdf(file = "force.pdf", width = 9, height = 5)
sv_force(shp, row_id = 4)
dev.off()


multiCoxSum = summary(multiCox)
outMultiTab = data.frame()
outMultiTab = cbind(
  coef = multiCoxSum$coefficients[, "coef"],
  HR = multiCoxSum$conf.int[, "exp(coef)"],
  HR.95L = multiCoxSum$conf.int[, "lower .95"],
  HR.95H = multiCoxSum$conf.int[, "upper .95"],
  pvalue = multiCoxSum$coefficients[, "Pr(>|z|)"]
)
outMultiTab = cbind(id = row.names(outMultiTab), outMultiTab)
outMultiTab = outMultiTab[, 1:2]
write.table(outMultiTab, file = "multiCox.txt", sep = "\t", row.names = F, quote = F)


cutoff = fit$baseline
trainScore = fit$predictions
modelGene = names(multiCox$coefficients)
outCol = c("futime", "fustat", modelGene)
Risk = as.vector(ifelse(trainScore > cutoff, "high", "low"))
outTab = cbind(rt[, outCol], riskScore = as.vector(trainScore), Risk)
write.table(cbind(id = rownames(outTab), outTab), file = "risk.merge.txt", sep = "\t", quote = F, row.names = F)
