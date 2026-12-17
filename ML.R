# Source: 12 / 3种机器学习.R, Figure 5a-c sections. Original fits and plot labels.
# Rscript --vanilla Figure5abc/3种机器学习.R
# The label LASSO denotes the historical glmnet fit (selected alpha = 0.1, elastic net).
# This script does not generate the archived lists used in Figure 5d.
# Run from the Figure5_files folder with the Rscript command below.
base <- if (dir.exists("Figure5abc")) "Figure5abc" else "."
dir.create(file.path(base, "output"), showWarnings=FALSE)
## ================= 系统/路径/R包 =================
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

## ===================== 参数与全局设置区 ===========================
set.seed(42)

root_dir <- file.path(base,"output")
data_file <- "../geneexp.csv"
split_ratio <- 0.7

## xgb 选择：更稳的 xgbTree（推荐先跑通）；想用xgbDART就改成 TRUE

## ============================ 加载必要包 =============================
suppressPackageStartupMessages({
  library(caret)
  library(DALEX)
  library(ggplot2)
  library(randomForest)
  library(kernlab)
  library(pROC)
  library(glmnet)
})

cat("(1/9) 数据读取和预处理 ...\n")

## =========================== 步骤一：数据准备 ==========================
setwd(root_dir)

if(!file.exists(data_file)) stop("输入文件不存在，请检查路径和文件名！")

raw_matrix <- read.csv(data_file, header = TRUE, check.names = FALSE, row.names = 1)
if(is.null(dim(raw_matrix)) || nrow(raw_matrix) == 0) stop("表达矩阵为空，无法继续！")

trans_mat <- t(raw_matrix)  # 样本为行
colnames(trans_mat) <- make.names(colnames(trans_mat), unique = TRUE)

sample_ids  <- rownames(trans_mat)
sample_type <- gsub(".*_(\\w+)$", "\\1", sample_ids)

if(length(unique(sample_type)) < 2) stop("分组不足2类，请检查样本名是否规范 (xx_con/xx_oa/xx_ra)")

main_df <- as.data.frame(trans_mat)
main_df$Label <- as.factor(sample_type)

## 构造二分类标签：con vs disease（oa+ra）
main_df$Label <- factor(ifelse(main_df$Label == "con", "con", "disease"),
                        levels = c("con", "disease"))

## 强制把所有特征列转成 numeric + 清理 NA/Inf
x_cols <- setdiff(colnames(main_df), "Label")
main_df[, x_cols] <- lapply(main_df[, x_cols, drop = FALSE], function(v){
  v <- as.numeric(as.character(v))
  v[is.infinite(v)] <- NA
  v
})

## 删除含NA的样本（也可改成填补；这里选最稳的方式）
keep_all <- complete.cases(main_df[, x_cols, drop = FALSE])
if(sum(!keep_all) > 0) cat(sprintf("[提示] 删除含NA/Inf的样本 %d 个。\n", sum(!keep_all)))
main_df <- main_df[keep_all, , drop = FALSE]

## 去掉近零方差特征（避免某些折里模型崩）
nzv <- nearZeroVar(main_df[, x_cols, drop = FALSE])
if(length(nzv) > 0){
  cat(sprintf("[提示] 移除 near-zero variance 特征 %d 个。\n", length(nzv)))
  main_df <- main_df[, -nzv, drop = FALSE]
}
x_cols <- setdiff(colnames(main_df), "Label")

cat("(2/9) 划分训练集和测试集 ...\n")

## ==================== 步骤二：划分训练/测试集 ===================
set.seed(888)
split_idx <- createDataPartition(main_df$Label, p = split_ratio, list = FALSE)
training_set <- main_df[split_idx, , drop = FALSE]
testing_set  <- main_df[-split_idx, , drop = FALSE]

if(length(intersect(rownames(training_set), rownames(testing_set))) > 0)
  stop("训练集与测试集有重叠，请检查划分逻辑！")

training_set$Label <- factor(training_set$Label, levels = c("con","disease"))
testing_set$Label  <- factor(testing_set$Label,  levels = c("con","disease"))

## 再次确保测试集两类都存在（否则ROC会失败）
if(length(unique(testing_set$Label)) < 2) stop("测试集类别数不足2类，请重新划分或调整split_ratio。")

cat("(3/9) 定义训练参数与交叉验证方案 ...\n")

## ======================= 步骤三：训练参数控制 =====================
fit_ctrl <- trainControl(
  method = "repeatedcv",
  number = 5,
  repeats = 5,
  classProbs = TRUE,
  summaryFunction = twoClassSummary,   # 关键：用ROC
  savePredictions = "final",
  verboseIter = FALSE,
  allowParallel = TRUE
)

step_total <- 3
step_now <- 0

cat("(4/9) 开启模型训练(共3种模型) ...\n")

## ================== 步骤四：训练多模型 ===================
mods <- list()

model_list <- c(
  rf      = "rf",
  svm     = "svmRadial",
  lasso   = "glmnet"
)

## 训练前：只保留特征 + Label，防止无关列混入
training_set <- training_set[, c(x_cols, "Label"), drop = FALSE]
testing_set  <- testing_set[,  c(x_cols, "Label"), drop = FALSE]

for(mn in names(model_list)){
  step_now <- step_now + 1
  cat(sprintf("    (进度 %2d/%2d) 正在训练模型[%s] ...\n", step_now, step_total, toupper(mn)))
  
  mods[[mn]] <- tryCatch({
    
    if(mn == "glm") {
      train(Label ~ ., data = training_set, method = model_list[[mn]],
            family = "binomial", trControl = fit_ctrl, metric = "ROC")
    } else if(mn == "nnet") {
      train(Label ~ ., data = training_set, method = model_list[[mn]],
            trControl = fit_ctrl, metric = "ROC", trace = FALSE)
    } else if(mn == "gbm") {
      train(Label ~ ., data = training_set, method = model_list[[mn]],
            trControl = fit_ctrl, metric = "ROC", verbose = FALSE)
    } else {
      train(Label ~ ., data = training_set, method = model_list[[mn]],
            trControl = fit_ctrl, metric = "ROC")
    }
    
  }, error = function(e){
    cat(sprintf("模型训练失败：%s | %s\n", mn, e$message))
    NULL
  })
  
  if(is.null(mods[[mn]])) {
    cat(sprintf("[跳过] 模型 %s 训练失败，继续其他模型。\n", toupper(mn)))
    next
  }
}
mods <- mods[!sapply(mods, is.null)]
cat("(5/9)  预测及DALEX解释器构建 ...\n")

## ================ 步骤五：解释器定义 & 预测 ==================
positive_class <- "disease"
label_vec <- ifelse(testing_set$Label == positive_class, 1, 0)

my_pred <- function(model_obj, newdata) {
  probs <- as.data.frame(predict(model_obj, newdata = newdata, type = "prob"))
  if(!(positive_class %in% colnames(probs))) {
    stop(sprintf("概率列中找不到正类 '%s'，当前列为：%s",
                 positive_class, paste(colnames(probs), collapse = ",")))
  }
  as.numeric(probs[[positive_class]])
}

## DALEX：data 只传 X（不含Label）
X_test <- testing_set[, x_cols, drop = FALSE]
label_test <- ifelse(testing_set$Label == positive_class, 1, 0)

exp_obj <- list()

for(mn in names(mods)){
  exp_obj[[mn]] <- explain(
    mods[[mn]],
    label = toupper(mn),
    data = X_test,
    y = label_test,
    predict_function = my_pred,
    verbose = FALSE
  )
}

cat("(6/9)  评估各模型性能(计算residual) ...\n")

## ============= 步骤六：性能评估 residual分析 ==================
# ============= 步骤六：性能评估 residual分析 ==================

res_list <- list()
for(mn in names(exp_obj)){
  res_list[[mn]] <- model_performance(exp_obj[[mn]])
}
pdf("residual.pdf", 7, 7, timestamp=FALSE, producer=FALSE, author="")

p1 <- plot(res_list[[1]], res_list[[2]], res_list[[3]])

# 修改已有图层参数
for(i in seq_along(p1$layers)){
  if(inherits(p1$layers[[i]]$geom, "GeomLine")){
    p1$layers[[i]]$aes_params$linewidth <- 1.5
  }
}

p1 <- p1 +
  theme_classic(base_size = 14) +
  theme(
    axis.line = element_line(linewidth = 1.2),
    axis.ticks = element_line(linewidth = 1)
  )

print(p1)
dev.off()
# --------- 收集每个模型的 residual 数据并计算 RMSE ----------
res_df_list <- list()
rmse_df <- data.frame(Model = character(), RMSE = numeric(), stringsAsFactors = FALSE)

for(mn in names(exp_obj)){
  mp <- tryCatch(model_performance(exp_obj[[mn]]), error=function(e) NULL)
  if(is.null(mp)) next
  
  # DALEX 不同版本 residual 列名可能不同，这里做兼容
  rdat <- mp$residuals
  if(is.null(rdat) || nrow(rdat) == 0) next
  
  # 尝试找到 residual 列
  res_col <- NULL
  cand <- c("residuals", "residual", ".residuals", "diff")
  for(cc in cand){
    if(cc %in% colnames(rdat)) { res_col <- cc; break }
  }
  if(is.null(res_col)){
    # 最后兜底：如果有 y 和 y_hat，就自己算 residual = y - y_hat
    if(all(c("y", "y_hat") %in% colnames(rdat))){
      rdat$residuals <- rdat$y - rdat$y_hat
      res_col <- "residuals"
    } else {
      next
    }
  }
  
  tmp <- data.frame(
    Model = toupper(mn),
    residual = as.numeric(rdat[[res_col]])
  )
  tmp <- tmp[is.finite(tmp$residual), , drop=FALSE]
  if(nrow(tmp) == 0) next
  
  res_df_list[[mn]] <- tmp
  
  rmse_val <- sqrt(mean(tmp$residual^2))
  rmse_df <- rbind(rmse_df, data.frame(Model=toupper(mn), RMSE=rmse_val))
}

res_all <- do.call(rbind, res_df_list)
if(is.null(res_all) || nrow(res_all) == 0) stop("未收集到任何 residual 数据，无法作图。")

# 为了图更像论文：按 RMSE 从小到大排序模型（可选）
rmse_df <- rmse_df[order(rmse_df$RMSE), ]
res_all$Model <- factor(res_all$Model, levels = rmse_df$Model)

library(ggplot2)

# ===================== Fig5A：Residual boxplot + RMSE红点 =====================
p_fig5a <- ggplot(res_all, aes(x = Model, y = residual)) +
  geom_boxplot(outlier.size = 0.8, width = 0.65) +
  geom_point(
    data = rmse_df,
    aes(x = Model, y = RMSE),
    color = "red", size = 2.2, inherit.aes = FALSE
  ) +
  labs(x = NULL, y = "Residuals", title = "Residual distribution (Boxplot) with RMSE") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

pdf("residual_boxplot_Fig5A.pdf", width = 7.5, height = 5.5, timestamp=FALSE, producer=FALSE, author="")
print(p_fig5a)
dev.off()

cat("(7/9)  生成ROC曲线 ...\n")

## ============= 步骤七：ROC评估 ==================
X_test <- testing_set[, x_cols, drop=FALSE]
label_test <- ifelse(testing_set$Label == positive_class, 1, 0)
cols <- c(
  "#4C72B0",  # 蓝
  "#DD8452",  # 橙
  "#55A868",  # 绿
  "#C44E52",  # 红
  "#8172B3",  # 紫
  "#937860",  # 棕
  "#DA8BC3",  # 粉
  "#8C8C8C",  # 灰
  "#64B5CD",
  "#B3DE69"
)

pdf(file = "ROC.pdf", width = 7, height = 7, timestamp=FALSE, producer=FALSE, author="")

plotted <- 0
legend_labels <- c()
valid_col_index <- 1

for(i in seq_along(names(mods))){
  mn <- names(mods)[i]
  
  pred_probs <- tryCatch({
    as.data.frame(predict(mods[[mn]], newdata = X_test, type = "prob"))
  }, error = function(e){
    cat(sprintf("模型%s预测失败，跳过：%s\n", mn, e$message))
    NULL
  })
  
  if(is.null(pred_probs)) next
  if(!(positive_class %in% colnames(pred_probs))) {
    cat(sprintf("模型%s缺少正类概率列，跳过。\n", mn))
    next
  }
  score <- as.numeric(pred_probs[[positive_class]])
  if(length(unique(score)) < 2) {
    cat(sprintf("模型%s预测概率只有一种，跳过。\n", mn))
    next
  }
  
  rc <- tryCatch({
    roc(label_test, score, quiet = TRUE)
  }, error = function(e) NULL)
  
  if(is.null(rc) || is.na(rc$auc)) {
    cat(sprintf("模型%s AUC计算失败，跳过。\n", mn))
    next
  }
  
  auc_val <- as.numeric(rc$auc)
  auc_lab <- sprintf("%s: AUC=%.3f", toupper(mn), auc_val)
  legend_labels <- c(legend_labels, auc_lab)
  
  col_use <- cols[valid_col_index]
  
  if(plotted == 0){
    plot(rc, legacy.axes = TRUE, main = "Diagnostic performance of machine learning models", col = col_use, lwd = 2.5, print.auc = FALSE)
    plotted <- 1
  } else {
    plot(rc, legacy.axes = TRUE, col = col_use, lwd = 2.5, add = TRUE, print.auc = FALSE)
    ciobj <- try(ci.se(rc, specificities = seq(0,1,length.out=25)), silent = TRUE)
    if(!inherits(ciobj,"try-error")) plot(ciobj, type="shape", col = adjustcolor(col_use, 0.22), no.roc=TRUE, add=TRUE)
  }
  
  valid_col_index <- valid_col_index + 1
}

if(plotted > 0){
  legend("bottomright", legend = legend_labels, col = cols[seq_len(valid_col_index-1)], lwd = 2.5, bty = "n", cex = 0.9)
} else {
  plot.new(); title(main = "No valid ROC to plot!")
  warning("所有模型ROC无效，未绘制任何ROC。")
}
dev.off()

