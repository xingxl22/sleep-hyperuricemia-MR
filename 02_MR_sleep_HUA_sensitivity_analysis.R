setwd("path/to/GWAS_summary_data")

## import data

dat_short_urate_clean <- readRDS("dat_short_urate_clean.rds")
dat_urate_short_clean <- readRDS("dat_urate_short_clean.rds")

dat_long_urate_clean <- readRDS("dat_long_urate_clean.rds")
dat_urate_long_clean <- readRDS("dat_urate_long_clean.rds")

dat_chro_urate_clean <- readRDS("dat_chro_urate_clean.rds")
dat_urate_chro_clean <- readRDS("dat_urate_chro_clean.rds")

dat_short_bmi_clean <- readRDS("dat_short_bmi_clean.rds")
dat_bmi_short_clean <- readRDS("dat_bmi_short_clean.rds")

dat_short_egfr_clean <- readRDS("dat_short_egfr_clean.rds")
dat_egfr_short_clean <- readRDS("dat_egfr_short_clean.rds")

# ===== MR sensitivity_analysis函数 (revised_version) =====
library(TwoSampleMR)
library(MRPRESSO)

# --------------------------------------------------
# 0. Define sample size information for each trait
#    ⚠️ Please verify the following values with your original GWAS sources
# --------------------------------------------------
trait_info <- list(
  "Short Sleep" = list(
    type = "binary",
    n_case = 106192,
    n_control = 305742,
    n_total = 411934,
    prevalence = 106192 / 411934
  ),
  "Long Sleep" = list(
    type = "binary",
    n_case = 34184,
    n_control = 305742,
    n_total = 339926,
    prevalence = 34184 / 339926
  ),
  "Chronotype" = list(
    type = "continuous",       
    n_total = 449734       
  ),
  "Urate" = list(
    type = "continuous",
    n_total = 110347
  ),
  "BMI" = list(
    type = "continuous",
    n_total = 322154
  ),
  "eGFR" = list(
    type = "continuous",
    n_total = 567460           # ⚠️ 请核实 CKDGen 的样本量
  )
)

# --------------------------------------------------
# 1. Steiger 方向性检验函数 (处理二分类变量)
# --------------------------------------------------
run_steiger_test <- function(dat, exposure_name, outcome_name) {
  
  dat_valid <- subset(dat, mr_keep == TRUE)
  direction_str <- paste(exposure_name, "to", outcome_name)
  
  message(sprintf("正在进行 Steiger 检验: %s", direction_str))
  
  exp_info <- trait_info[[exposure_name]]
  out_info <- trait_info[[outcome_name]]
  
  if (is.null(exp_info) || is.null(out_info)) {
    message("  ❌ 未找到表型信息，请检查 trait_info")
    return(NULL)
  }
  
  tryCatch({
    # --- 填充样本量 ---
    dat_valid$samplesize.exposure <- exp_info$n_total
    dat_valid$samplesize.outcome  <- out_info$n_total
    
    # --- 计算 r.exposure ---
    if (exp_info$type == "binary") {
      dat_valid$r.exposure <- get_r_from_lor(
        lor = dat_valid$beta.exposure,
        af = dat_valid$eaf.exposure,
        ncase = exp_info$n_case,
        ncontrol = exp_info$n_control,
        prevalence = exp_info$prevalence,
        model = "logit"
      )
    } else {
      dat_valid$r.exposure <- get_r_from_pn(
        p = dat_valid$pval.exposure,
        n = dat_valid$samplesize.exposure
      )
    }
    
    # --- 计算 r.outcome ---
    if (out_info$type == "binary") {
      dat_valid$r.outcome <- get_r_from_lor(
        lor = dat_valid$beta.outcome,
        af = dat_valid$eaf.outcome,
        ncase = out_info$n_case,
        ncontrol = out_info$n_control,
        prevalence = out_info$prevalence,
        model = "logit"
      )
    } else {
      dat_valid$r.outcome <- get_r_from_pn(
        p = dat_valid$pval.outcome,
        n = dat_valid$samplesize.outcome
      )
    }
    
    # --- 运行 Steiger 检验 ---
    steiger_res <- directionality_test(dat_valid)
    
    result <- data.frame(
      Direction = direction_str,
      N_SNPs = nrow(dat_valid),
      SNP_r2_exposure = round(steiger_res$snp_r2.exposure, 6),
      SNP_r2_outcome = round(steiger_res$snp_r2.outcome, 6),
      Correct_causal_direction = steiger_res$correct_causal_direction,
      Steiger_P = steiger_res$steiger_pval,
      stringsAsFactors = FALSE
    )
    return(result)
    
  }, error = function(e) {
    message(sprintf("  ⚠️ Steiger 检验失败: %s", e$message))
    return(data.frame(
      Direction = direction_str,
      N_SNPs = nrow(dat_valid),
      SNP_r2_exposure = NA,
      SNP_r2_outcome = NA,
      Correct_causal_direction = NA,
      Steiger_P = NA,
      stringsAsFactors = FALSE
    ))
  })
}

# --------------------------------------------------
# 2. sensitivity_analysis函数 (Cochran's Q + Egger + PRESSO)
#    (此函数不涉及二分类处理，无需修改)
# --------------------------------------------------
run_sensitivity_analyses <- function(dat, exposure_name, outcome_name) {
  
  dat_valid <- subset(dat, mr_keep == TRUE)
  direction_str <- paste(exposure_name, "to", outcome_name)
  n_snp <- nrow(dat_valid)
  
  message(sprintf("正在进行sensitivity_analysis: %s (n=%d SNPs)", direction_str, n_snp))
  
  # --- Cochran's Q ---
  q_pval_ivw <- NA
  q_pval_egger <- NA
  tryCatch({
    het_res <- mr_heterogeneity(dat_valid)
    ivw_row <- het_res[grepl("Inverse variance weighted", het_res$method), ]
    if (nrow(ivw_row) > 0) q_pval_ivw <- ivw_row$Q_pval[1]
    egger_row <- het_res[grepl("MR Egger", het_res$method), ]
    if (nrow(egger_row) > 0) q_pval_egger <- egger_row$Q_pval[1]
  }, error = function(e) {
    message(sprintf("  ⚠️ Cochran's Q 失败: %s", e$message))
  })
  
  # --- MR-Egger Intercept ---
  egger_intercept <- NA
  egger_se <- NA
  egger_intercept_pval <- NA
  tryCatch({
    pleio_res <- mr_pleiotropy_test(dat_valid)
    if (nrow(pleio_res) > 0) {
      egger_intercept <- pleio_res$egger_intercept[1]
      egger_se <- pleio_res$se[1]
      egger_intercept_pval <- pleio_res$pval[1]
    }
  }, error = function(e) {
    message(sprintf("  ⚠️ MR-Egger 截距检验失败: %s", e$message))
  })
  
  # --- MR-PRESSO ---
  presso_global_pval <- NA
  presso_n_outliers <- NA
  tryCatch({
    if (n_snp >= 4) {
      set.seed(1234)
      presso_res <- mr_presso(
        BetaOutcome = "beta.outcome",
        BetaExposure = "beta.exposure",
        SdOutcome = "se.outcome",
        SdExposure = "se.exposure",
        OUTLIERtest = TRUE,
        DISTORTIONtest = TRUE,
        data = dat_valid,
        NbDistribution = 3000,
        SignifThreshold = 0.05
      )
      presso_global_pval <- presso_res$`MR-PRESSO results`$`Global Test`$Pvalue
      
      if (!is.null(presso_res$`MR-PRESSO results`$`Outlier Test`)) {
        outlier_table <- presso_res$`MR-PRESSO results`$`Outlier Test`
        if (is.data.frame(outlier_table)) {
          presso_n_outliers <- sum(outlier_table$Pvalue < 0.05, na.rm = TRUE)
        } else {
          presso_n_outliers <- 0
        }
      } else {
        presso_n_outliers <- 0
      }
    } else {
      message("  ⚠️ SNPs < 4，跳过 MR-PRESSO")
    }
  }, error = function(e) {
    message(sprintf("  ⚠️ MR-PRESSO 失败: %s", e$message))
  })
  
  result <- data.frame(
    Direction = direction_str,
    N_SNPs = n_snp,
    Cochran_Q_P_IVW = q_pval_ivw,
    Cochran_Q_P_Egger = q_pval_egger,
    Egger_Intercept = egger_intercept,
    Egger_Intercept_SE = egger_se,
    Egger_Intercept_P = egger_intercept_pval,
    PRESSO_Global_P = presso_global_pval,
    PRESSO_N_Outliers = presso_n_outliers,
    stringsAsFactors = FALSE
  )
  return(result)
}

# --------------------------------------------------
# 3. 批量运行所有 8 对 MR 分析
# --------------------------------------------------
mr_pairs_info <- list(
  #list(dat = dat_short_urate_clean, exp = "Short Sleep", out = "Urate"),
  #list(dat = dat_urate_short_clean, exp = "Urate",       out = "Short Sleep"),
  list(dat = dat_long_urate_clean,  exp = "Long Sleep",  out = "Urate"),
  list(dat = dat_urate_long_clean,  exp = "Urate",       out = "Long Sleep") 
  #list(dat = dat_chro_urate_clean,  exp = "Chronotype",  out = "Urate"),
  #list(dat = dat_urate_chro_clean,  exp = "Urate",       out = "Chronotype"),
  #list(dat = dat_short_bmi_clean,   exp = "Short Sleep",  out = "BMI"),
  #list(dat = dat_bmi_short_clean,   exp = "BMI",          out = "Short Sleep"),
  #list(dat = dat_short_egfr_clean,  exp = "Short Sleep",  out = "eGFR"),
  #list(dat = dat_egfr_short_clean,  exp = "eGFR",         out = "Short Sleep")
)

steiger_results <- list()
sensitivity_results <- list()

for (i in seq_along(mr_pairs_info)) {
  pair <- mr_pairs_info[[i]]
  steiger_results[[i]] <- run_steiger_test(pair$dat, pair$exp, pair$out)
}

for (i in seq_along(mr_pairs_info)) {
  pair <- mr_pairs_info[[i]]
  sensitivity_results[[i]] <- run_sensitivity_analyses(pair$dat, pair$exp, pair$out)
}

steiger_df <- do.call(rbind, steiger_results)
sensitivity_df <- do.call(rbind, sensitivity_results)

# --------------------------------------------------
# 4. 查看并保存
# --------------------------------------------------
message("\n===== Steiger 方向性检验结果 =====")
print(steiger_df)

message("\n===== sensitivity_analysis结果 =====")
print(sensitivity_df)

write.csv(steiger_df, "Steiger_test_results_long.csv", row.names = FALSE)
write.csv(sensitivity_df, "Sensitivity_analyses_results_long.csv", row.names = FALSE)

message("\n✅ 结果已保存")

## 输出SNP列表
# ===== 输出 Short Sleep 和 Chronotype 工具变量 SNP 列表 =====
library(openxlsx)

# --------------------------------------------------
# 1. 提取 SNP 列表的核心函数
# --------------------------------------------------
extract_iv_snps <- function(dat, exposure_name, outcome_name) {
  
  dat_valid <- subset(dat, mr_keep == TRUE)
  exp_info <- trait_info[[exposure_name]]
  
  message(sprintf("正在提取 %s -> %s 的 IV 列表 (n=%d)",
                  exposure_name, outcome_name, nrow(dat_valid)))
  
  # --- F-statistic (用 (β/SE)²) ---
  f_stat <- (dat_valid$beta.exposure / dat_valid$se.exposure)^2
  
  # --- 组装结果 ---
  result <- data.frame(
    SNP        = dat_valid$SNP,
    #Chr        = dat_valid$chr.exposure,
    #Position   = dat_valid$pos.exposure,
    EA         = dat_valid$effect_allele.exposure,
    OA         = dat_valid$other_allele.exposure,
    EAF        = round(dat_valid$eaf.exposure, 4),
    Beta       = round(dat_valid$beta.exposure, 4),
    SE         = round(dat_valid$se.exposure, 4),
    P_value    = formatC(dat_valid$pval.exposure, format = "e", digits = 2),
    F_statistic = round(f_stat, 2),
    stringsAsFactors = FALSE
  )
  
  return(result)
}

# --------------------------------------------------
# 2. 提取两组 IV
# --------------------------------------------------
iv_short_sleep <- extract_iv_snps(
  dat = dat_short_urate_clean,
  exposure_name = "Short Sleep",
  outcome_name = "Urate"
)

iv_chronotype <- extract_iv_snps(
  dat = dat_chro_urate_clean,
  exposure_name = "Chronotype",
  outcome_name = "Urate"
)

# --------------------------------------------------
# 3. 汇总统计
# --------------------------------------------------
summary_iv <- data.frame(
  Exposure = c("Short Sleep", "Chronotype"),
  N_SNPs = c(nrow(iv_short_sleep), nrow(iv_chronotype)),
  F_min = c(min(iv_short_sleep$F_statistic), min(iv_chronotype$F_statistic)),
  F_max = c(max(iv_short_sleep$F_statistic), max(iv_chronotype$F_statistic)),
  F_median = c(median(iv_short_sleep$F_statistic), median(iv_chronotype$F_statistic))
)

print(summary_iv)

## 提取chr, pos
shortsum_dat <- fread("shortsumstats.txt")
shortsum_dat <- as.data.frame(shortsum_dat)

chronotype_dat <- fread(
  "chronotype_raw_BOLT.output_HRC.only_plus.metrics_maf0.001_hwep1em12_info0.3.txt.gz", 
  header = TRUE, 
  # 再次加上这个参数，防止出现上次的字符型问题
  na.strings = c("NA", "nan", "NaN", "", ".") 
)
chronotype_dat <- as.data.frame(chronotype_dat)

# 从原始 Short Sleep GWAS 提取
loc_short <- shortsum_dat[shortsum_dat$SNP %in% iv_short_sleep$SNP, 
                          c("SNP", "CHR", "BP")]
colnames(loc_short) <- c("SNP", "Chr", "Position")

iv_short_sleep_full <- merge(iv_short_sleep, loc_short, 
                             by = "SNP", all.x = TRUE, sort = FALSE)

# 从原始 Chronotype GWAS 提取（替换为你的实际变量名）
loc_chrono <- chronotype_dat[chronotype_dat$SNP %in% iv_chronotype$SNP,
                          c("SNP", "CHR", "BP")]
colnames(loc_chrono) <- c("SNP", "Chr", "Position")

iv_chronotype_full <- merge(iv_chronotype, loc_chrono,
                            by = "SNP", all.x = TRUE, sort = FALSE)

# 调整列顺序：把 Chr / Position 放到 SNP 后面
reorder_cols <- function(df) {
  cols <- colnames(df)
  new_order <- c("SNP", "Chr", "Position", 
                 setdiff(cols, c("SNP", "Chr", "Position")))
  df[, new_order]
}

iv_short_sleep_full <- reorder_cols(iv_short_sleep_full)
iv_chronotype_full  <- reorder_cols(iv_chronotype_full)

head(iv_short_sleep_full)

# --------------------------------------------------
# 4. 保存到一个 xlsx 文件 (多个 sheet)
# --------------------------------------------------
wb <- createWorkbook()

# Sheet 1: Short Sleep
addWorksheet(wb, "Short Sleep IVs")
writeData(wb, "Short Sleep IVs", iv_short_sleep_full, headerStyle = createStyle(
  textDecoration = "bold", fgFill = "#E8F0FE", border = "Bottom"
))
setColWidths(wb, "Short Sleep IVs", cols = 1:11, widths = "auto")

# Sheet 2: Chronotype
addWorksheet(wb, "Chronotype IVs")
writeData(wb, "Chronotype IVs", iv_chronotype_full, headerStyle = createStyle(
  textDecoration = "bold", fgFill = "#E8F0FE", border = "Bottom"
))
setColWidths(wb, "Chronotype IVs", cols = 1:11, widths = "auto")

# Sheet 3: 汇总
addWorksheet(wb, "Summary")
writeData(wb, "Summary", summary_iv, headerStyle = createStyle(
  textDecoration = "bold", fgFill = "#FFF4E5", border = "Bottom"
))
setColWidths(wb, "Summary", cols = 1:6, widths = "auto")

# 保存
saveWorkbook(wb, "Supplementary_Table_IV_list.xlsx", overwrite = TRUE)

message("✅ IV 列表已保存为 Supplementary_Table_IV_list.xlsx")
