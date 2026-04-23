
library(seqinr)
library(plyr)
library(survival)
library(randomForestSRC)
library(glmnet)
library(plsRcox)
library(superpc)
library(gbm)
library(mixOmics)
library(survcomp)
library(CoxBoost)
library(survivalsvm)
library(BART)
library(snowfall)
library(ComplexHeatmap)
library(RColorBrewer)

# set
setwd("E:\\PM\\16Machine Learning")
source("refer.ML.R")

# read train
Train_data <- read.table("TCGA.uniSigExp.txt", header = T, sep = "\t", check.names=F, row.names=1, stringsAsFactors=F)
colnames(Train_data)[1:2] = c("OS.time", "OS")
#Train_data = Train_data[Train_data$OS.time >= 30,]
Train_expr = Train_data[, 3:ncol(Train_data)]
Train_surv <- Train_data[, c("OS", "OS.time")]
Train_surv$Cohort = "TCGA"

# read GSE14520 
Test_data <- read.table("GSE14520.expTime.txt", header=T, sep="\t", check.names=F, row.names=1, stringsAsFactors = F)
colnames(Test_data)[1:2] = c("OS.time", "OS")
#Test_data = Test_data[Test_data$OS.time >= 30,]
Test_expr = Test_data[, 3:ncol(Test_data)]
Test_surv <- Test_data[, 1:2]
Test_surv$Cohort = "GSE14520"
Test_surv = Test_surv[, c("Cohort", "OS", "OS.time")]

# read GSE76427
Test_data2 <- read.table("GSE76427.expTime.txt", header=T, sep="\t", check.names=F, row.names=1, stringsAsFactors = F)
colnames(Test_data2)[1:2] = c("OS.time", "OS")
#Test_data2 = Test_data2[Test_data2$OS.time >= 30,]
Test_expr2 = Test_data2[, 3:ncol(Test_data2)]
Test_surv2 <- Test_data2[, 1:2]
Test_surv2$Cohort = "GSE76427"
Test_surv2 = Test_surv2[, c("Cohort", "OS", "OS.time")]

# read ICGC
Test_data3 <- read.table("ICGC.expTime.txt", header=T, sep="\t", check.names=F, row.names=1, stringsAsFactors = F)
colnames(Test_data3)[1:2] = c("OS.time", "OS")
#Test_data3 = Test_data3[Test_data3$OS.time >= 30,]
Test_expr3 = Test_data3[, 3:ncol(Test_data3)]
Test_surv3 <- Test_data3[, 1:2]
Test_surv3$Cohort = "ICGC"
Test_surv3 = Test_surv3[, c("Cohort", "OS", "OS.time")]

# gain intersect genes
common_cols_1_2 <- intersect(colnames(Train_expr), colnames(Test_expr))
common_cols_1_2_3 <- intersect(common_cols_1_2, colnames(Test_expr2))
comgene <- intersect(common_cols_1_2_3, colnames(Test_expr3))

Train_expr <- as.matrix(Train_expr[, comgene])
Test_expr <- as.matrix(Test_expr[, comgene])
Test_expr2 <- as.matrix(Test_expr2[, comgene])
Test_expr3 <- as.matrix(Test_expr3[, comgene])  
Train_set = scaleData(data = Train_expr, centerFlags = T, scaleFlags = T) 
Test_set = scaleData(data = Test_expr, centerFlags = T, scaleFlags = T)
Test_set2 = scaleData(data = Test_expr2, centerFlags = T, scaleFlags = T)
Test_set3 = scaleData(data = Test_expr3, centerFlags = T, scaleFlags = T)  

# reading machine learning methods
methodRT <- read.table("refer.methodLists.txt", header = T, sep = "\t", check.names = F)
methods = methodRT$Model
methods <- gsub("-| ", "", methods)

# setseed
set.seed(seed = 123)     # setseed
min.selected.var = 5     # min genes
timeVar = "OS.time"
statusVar = "OS"
Variable = colnames(Train_expr)
preTrain.method = strsplit(methods, "\\+")
preTrain.method = lapply(preTrain.method, function(x) rev(x)[-1])
preTrain.method = unique(unlist(preTrain.method))


# select
preTrain.var <- list()
for (method in preTrain.method) {
  preTrain.var[[method]] = RunML(method = method,           
                                 Train_expr = Train_set,   
                                 Train_surv = Train_surv,  
                                 mode = "Variable",        
                                 classVar = classVar)
}
preTrain.var[["simple"]] <- colnames(Train_expr)


model <- list()           
set.seed(seed = 123)      
for (method in methods) {
  cat(match(method, methods), ":", method, "\n")
  method_name = method
  method <- strsplit(method, "\\+")[[1]]
  
  if (length(method) == 1) method <- c("simple", method)
  
  selected.var = preTrain.var[[method[1]]]
 
  if (length(selected.var) <= min.selected.var) {
    model[[method_name]] <- NULL
  } else {
    model[[method_name]] <- RunML(method = method[2],      
                                  Train_expr = Train_expr[, selected.var],    
                                  Train_surv = Train_surv,     
                                  mode = "Model",              
                                  classVar = classVar)
  }
  
  if (length(ExtractVar(model[[method_name]])) <= min.selected.var) {
    model[[method_name]] <- NULL
  }
}
saveRDS(model, "model.MLmodels.rds")     

# muticox
FinalModel <- c("panML", "multiCox")[2]
if (FinalModel == "multiCox"){
  coxmodel <- lapply(model, function(fit){     
    tmp <- coxph(formula = Surv(Train_surv[[timeVar]], Train_surv[[statusVar]]) ~ .,
                 data = as.data.frame(Train_set[, ExtractVar(fit)]))
    tmp$subFeature <- ExtractVar(fit)
    return(tmp)
  })
}
saveRDS(coxmodel, "model.COXmodel.rds")  

# 根据基因表达量计算样本风险得分
model <- readRDS("model.MLmodels.rds")       
#model <- readRDS("model.COXmodel.rds")      
methodsValid <- names(model)               
RS_list <- list()
for (method in methodsValid) {
  RS_list[[method]] <- CalRiskScore(fit = model[[method]], 
                                    new_data = rbind.data.frame(Train_set, Test_set, Test_set2, Test_set3),  
                                    type = "lp")
}
RS_mat <- as.data.frame(t(do.call(rbind, RS_list)))
allSur = rbind(Train_data[, c("OS.time", "OS")], Test_data[, c("OS.time", "OS")], Test_data2[, c("OS.time", "OS")], Test_data3[, c("OS.time", "OS")])  
allSur$Cohort = c(rep("TCGA", nrow(Train_data)), rep("GSE14520", nrow(Test_data)), rep("GSE76427", nrow(Test_data2)), rep("ICGC", nrow(Test_data3)))  
sameSample = intersect(row.names(allSur), row.names(RS_mat))
riskTab = cbind(allSur[sameSample,], RS_mat[sameSample,])
riskTab = cbind(id = row.names(riskTab), riskTab)
write.table(riskTab, "model.riskMatrix.txt", sep = "\t", row.names = F, quote = F)


fea_list <- list()
for (method in methodsValid) {
  fea_list[[method]] <- ExtractVar(model[[method]])
}
fea_df <- lapply(model, function(fit){ data.frame(ExtractVar(fit)) })
fea_df <- do.call(rbind, fea_df)
fea_df$algorithm <- gsub("(.+)\\.(.+$)", "\\1", rownames(fea_df))
colnames(fea_df)[1] <- "features"
write.table(fea_df, file = "model.genes.txt", sep = "\t", row.names = F, col.names = T, quote = F)


CindexMatrix <- data.frame(Method = character(), TCGA = numeric(), GSE14520 = numeric(), GSE76427 = numeric(), ICGC = numeric(), stringsAsFactors = FALSE)  


for (method in methodsValid) {

  Cindex_TCGA <- RunEval(
    fit = model[[method]],
    Test_expr = Train_set,   
    Test_surv = Train_surv,
    Train_expr = Train_set,
    Train_surv = Train_surv,
    Train_name = "TCGA",
    cohortVar = "Cohort",
    timeVar = timeVar,
    statusVar = statusVar
  )
  
 
  Cindex_GSE14520 <- RunEval(
    fit = model[[method]],
    Test_expr = Test_set,     
    Test_surv = Test_surv,
    Train_expr = Train_set,
    Train_surv = Train_surv,
    Train_name = "TCGA",
    cohortVar = "Cohort",
    timeVar = timeVar,
    statusVar = statusVar
  )
  

  Cindex_GSE76427 <- RunEval(
    fit = model[[method]],
    Test_expr = Test_set2,   
    Test_surv = Test_surv2,
    Train_expr = Train_set,
    Train_surv = Train_surv,
    Train_name = "TCGA",
    cohortVar = "Cohort",
    timeVar = timeVar,
    statusVar = statusVar
  )
  

  Cindex_ICGC <- RunEval(
    fit = model[[method]],
    Test_expr = Test_set3,    
    Test_surv = Test_surv3,
    Train_expr = Train_set,
    Train_surv = Train_surv,
    Train_name = "TCGA",
    cohortVar = "Cohort",
    timeVar = timeVar,
    statusVar = statusVar
  )
  
  
  CindexMatrix <- rbind(CindexMatrix, data.frame(Method = method, TCGA = Cindex_TCGA, GSE14520 = Cindex_GSE14520, GSE76427 = Cindex_GSE76427, ICGC = Cindex_ICGC))
}

CindexMatrix <- CindexMatrix[!duplicated(CindexMatrix$Method, fromLast = TRUE), ]


write.table(CindexMatrix, file = "model.cindexMatrix.txt", sep = "\t", row.names = FALSE, quote = FALSE)

##############################C-index Heatmap##############################

Cindex_mat <- read.table("model.cindexMatrix.txt", header = T, sep = "\t", row.names = 1, check.names = F, stringsAsFactors = F)

avg_Cindex <- sort(apply(Cindex_mat, 1, mean), decreasing = T)
Cindex_mat <- Cindex_mat[names(avg_Cindex), ]
avg_Cindex <- as.numeric(format(avg_Cindex, digits = 3, nsmall = 3))

fea_sel <- fea_list[[rownames(Cindex_mat)[1]]]


CohortCol = c("#1E90FF", "#FF6347", "#3CB371", "#FFD700")  
names(CohortCol) <- colnames(Cindex_mat)


cellwidth = 1; cellheight = 0.5
hm <- SimpleHeatmap(Cindex_mat = Cindex_mat,   
                    avg_Cindex = avg_Cindex,     
                    CohortCol = CohortCol,       
                    barCol = "#4682B4",        #
                    col = c("#4169E1", "#FFFFFF", "#FFA07A"),   
                    cellwidth = cellwidth, cellheight = cellheight,     
                    cluster_columns = F, cluster_rows = F)       

# C-index Heatmap
pdf(file = "model.cindexHeatmap.pdf", width = 9, height = 22)
draw(hm, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()
