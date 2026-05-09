# 强制安装这几个基础包的二进制版本（避免编译占用）

# 确认安装成功（如果没有报错，继续下一步）

#if (!require("remotes")) install.packages("remotes")

# 重新安装 TwoSampleMR

library(writexl)
library(TwoSampleMR)
library(data.table) # Fast import of large files
library(dplyr)
library(MRPRESSO)
library(ggplot2)
library(patchwork) # Figure combination
library(grid)      # Add main title
#devtools::install_github("WSpiller/RadialMR", force = TRUE)

library(RadialMR) ## Radial MR analysis

## Install GenomicSEM package
library(usethis)
library(devtools)
#install_github("GenomicSEM/GenomicSEM")
require(GenomicSEM)
library(GenomicSEM)

# ===== 1. Import GWAS summary data =====

# ===== 1.1 short sleep duration GWAS =====

setwd("path/to/GWAS_summary_data")
## 1)read data
shortsum_dat <- fread("shortsumstats.txt")
shortsum_dat <- as.data.frame(shortsum_dat)
## 2)check column names
head(shortsum_dat)

# 3) 修改列名为 LDSC 标准格式
# 将带后缀和非标准名称统一替换掉
setnames(shortsum_dat, 
         old = c("ALLELE1", "ALLELE0", "A1FREQ", "BETA_SHORTSLEEP", "SE_SHORTSLEEP", "P_SHORTSLEEP"), 
         new = c("A1",      "A2",      "EAF",    "BETA",            "SE",            "P"))

# 4) 保存为 munge 需要的标准文件
fwrite(shortsum_dat, "shortsleep_full_gwas.txt", sep = "\t", quote = FALSE)

# ===== 1.1b long sleep duration GWAS =====
## 1)read data
longsum_dat <- fread("longsumstats.txt")
longsum_dat <- as.data.frame(longsum_dat)
## 2)check column names
head(longsum_dat)

# 3) 修改列名为 LDSC 标准格式
# 将带后缀和非标准名称统一替换掉
setnames(longsum_dat, 
         old = c("ALLELE1", "ALLELE0", "A1FREQ", "BETA_LONGSLEEP", "SE_LONGSLEEP", "P_LONGSLEEP"), 
         new = c("A1",      "A2",      "EAF",    "BETA",            "SE",            "P"))
head(longsum_dat)
# 4) 保存为 munge 需要的标准文件
fwrite(longsum_dat, "longsleep_full_gwas.txt", sep = "\t", quote = FALSE)

# ===== 1.2 chronotype GWAS =====
# 1)read data 读取数据 (直接读 .gz，无需解压)
# 注意：文件名替换为您实际下载的文件名
chronotype_dat <- fread(
  "chronotype_raw_BOLT.output_HRC.only_plus.metrics_maf0.001_hwep1em12_info0.3.txt.gz", 
  header = TRUE, 
  # 再次加上这个参数，防止出现上次的字符型问题
  na.strings = c("NA", "nan", "NaN", "", ".") 
)
chronotype_dat <- as.data.frame(chronotype_dat)

## 2)check column names
print(class(chronotype_dat))
head(chronotype_dat)

# 3) 修改列名为 LDSC 标准格式
setnames(chronotype_dat, 
         old = c("ALLELE1", "ALLELE0", "A1FREQ",  "P_BOLT_LMM"), 
         new = c("A1",      "A2",      "EAF",      "P"))
head(chronotype_dat) 

# 4) 保存为 munge 需要的标准文件
fwrite(chronotype_dat, "chronotype_full_gwas.txt", sep = "\t", quote = FALSE)

# ===== 1.3 Urate GWAS =====
# 1). 读取 VCF 文件 (自动跳过开头的注释信息，直接读取表头)
uratesum_dat <- fread("D:/work/BTH_cohort/sleep_urate_project/GWAS_summary_data/urate/ieu-a-1055.vcf.gz", skip = "#CHROM")

# 2). 精确拆分最后一列 (根据您提供的 FORMAT: ES:SE:LP:SS:ID)
# uratesum_dat[[ncol(uratesum_dat)]] 代表绝对地抓取最后一列，不会有任何命名冲突
uratesum_dat[, c("ES_val", "SE_val", "LP_val", "SS_val", "ID_format") := tstrsplit(uratesum_dat[[ncol(uratesum_dat)]], ":", type.convert = TRUE)]

# 3). 将 LP (经过负对数转换的 P 值) 还原为正常的 P 值
uratesum_dat[, P_val := 10^(-LP_val)]

# 4). 提取并重命名我们做 LDSC 必需的核心列
# 注意：由于 FORMAT 里没有包含等位基因频率(AF)，这里省略 EAF 列。
# LDSC 的 munge 函数会自动利用我们下载的欧洲人群参考面板进行匹配和质控，不影响最终结果。
uratesum_dat <- uratesum_dat[, .(
  SNP = ID,           # rsid (使用原始VCF第3列的ID)
  CHR = `#CHROM`,     # 染色体号
  BP = POS,           # 物理位置
  A1 = ALT,           # 效应等位基因 (Effect Allele)
  A2 = REF,           # 参考等位基因 (Other Allele)
  BETA = ES_val,      # 效应值
  SE = SE_val,        # 标准误
  P = P_val,          # P值
  N = SS_val          # 样本量
)]

# 5). 清理：去除没有 rsid 的无效行
uratesum_dat <- uratesum_dat[SNP != "." & !is.na(SNP)]
uratesum_dat <- as.data.frame(uratesum_dat)
# 6). 保存为 Munge 函数需要的干净文本格式
fwrite(uratesum_dat, "D:/work/BTH_cohort/sleep_urate_project/GWAS_summary_data/urate/urate_full_gwas.txt", sep = "\t", quote = FALSE)

# ===== 1.4 eGFR GWAS =====
## 1)read data
egfrsum_dat <- fread(
  "20171017_MW_eGFR_overall_EA_nstud42.dbgap.txt.gz", 
  header = TRUE, 
  # 再次加上这个参数，防止出现上次的字符型问题
  na.strings = c("NA", "nan", "NaN", "", ".") 
)
egfrsum_dat <- as.data.frame(egfrsum_dat)

## 2)check column names
head(egfrsum_dat)

#  3) 修改列名为 LDSC 标准格式
# 将带后缀和非标准名称统一替换掉
colnames(egfrsum_dat) <- c("CHR", "BP", "SNP", "A1", "A2", "EAF", "BETA", "SE", "P", "N")
# ATCG大写
egfrsum_dat$A1 <- toupper(egfrsum_dat$A1)
egfrsum_dat$A2 <- toupper(egfrsum_dat$A2)
head(egfrsum_dat)

#  4) 保存为 munge 需要的标准文件
fwrite(egfrsum_dat, "egfr_full_gwas.txt", sep = "\t", quote = FALSE)

# ===== 1.5 BMI GWAS =====
## 1)read data
bmisum_dat <- fread(
  "SNP_gwas_mc_merge_nogc.tbl.uniq.gz", 
  header = TRUE, 
  # 再次加上这个参数，防止出现上次的字符型问题
  na.strings = c("NA", "nan", "NaN", "", ".") 
)
bmisum_dat <- as.data.frame(bmisum_dat)

## 2)check column names
head(bmisum_dat)

#  3) 修改列名为 LDSC 标准格式
colnames(bmisum_dat) <- c("SNP", "A1", "A2", "EAF", "BETA", "SE", "P", "N")

#  4) 保存为 munge 需要的标准文件
fwrite(bmisum_dat, "bmi_full_gwas.txt", sep = "\t", quote = FALSE)

# ===== 1.5 Accelerometer GWAS =====
## 1) read data
accelsum_dat <- fread("accel_GWAS_all_BOLT.output_HRC.only_plus.metrics_maf0.001_hwep1em12_info0.3.txt")
## 2) Accel sleep duration
acceldursum_dat <- accelsum_dat %>%
  select(SNP, CHR, BP, ALLELE1, ALLELE0, 
         ACC_SLEEP_DUR_RAW_SIN_A1FREQ,
         ACC_SLEEP_DUR_RAW_SIN_BETA,
         ACC_SLEEP_DUR_RAW_SIN_SE,
         ACC_SLEEP_DUR_RAW_SIN_P)

acceldursum_dat$EAF <- as.numeric(trimws(acceldursum_dat$ACC_SLEEP_DUR_RAW_SIN_A1FREQ))
acceldursum_dat$BETA <- as.numeric(trimws(acceldursum_dat$ACC_SLEEP_DUR_RAW_SIN_BETA))
acceldursum_dat$SE <- as.numeric(trimws(acceldursum_dat$ACC_SLEEP_DUR_RAW_SIN_SE))
acceldursum_dat$P <- as.numeric(trimws(acceldursum_dat$ACC_SLEEP_DUR_RAW_SIN_P))

acceldursum_dat_filtered <- subset(acceldursum_dat, 
                                   P < 5e-8)
acceldursum_dat_filtered <- as.data.frame(acceldursum_dat_filtered)
acceldursum_dat_filtered <- acceldursum_dat_filtered %>%
  select(-ACC_SLEEP_DUR_RAW_SIN_A1FREQ,
         -ACC_SLEEP_DUR_RAW_SIN_BETA,
         -ACC_SLEEP_DUR_RAW_SIN_SE,
         -ACC_SLEEP_DUR_RAW_SIN_P)

colnames(acceldursum_dat_filtered) <- c("SNP","CHR","BP","A1","A2","EAF","BETA","SE","P")

## 2) Accel sleep midpoint
accelmidsum_dat <- accelsum_dat %>%
  select(SNP, CHR, BP, ALLELE1, ALLELE0, 
         ACC_SLEEP_MIDP_RAW_SIN_A1FREQ,
         ACC_SLEEP_MIDP_RAW_SIN_BETA,
         ACC_SLEEP_MIDP_RAW_SIN_SE,
         ACC_SLEEP_MIDP_RAW_SIN_P)

accelmidsum_dat$EAF <- as.numeric(trimws(accelmidsum_dat$ACC_SLEEP_MIDP_RAW_SIN_A1FREQ))
accelmidsum_dat$BETA <- as.numeric(trimws(accelmidsum_dat$ACC_SLEEP_MIDP_RAW_SIN_BETA))
accelmidsum_dat$SE <- as.numeric(trimws(accelmidsum_dat$ACC_SLEEP_MIDP_RAW_SIN_SE))
accelmidsum_dat$P <- as.numeric(trimws(accelmidsum_dat$ACC_SLEEP_MIDP_RAW_SIN_P))

accelmidsum_dat_filtered <- subset(accelmidsum_dat, 
                                   P < 5e-8)
accelmidsum_dat_filtered <- as.data.frame(accelmidsum_dat_filtered)
accelmidsum_dat_filtered <- accelmidsum_dat_filtered %>%
  select(-ACC_SLEEP_MIDP_RAW_SIN_A1FREQ,
         -ACC_SLEEP_MIDP_RAW_SIN_BETA,
         -ACC_SLEEP_MIDP_RAW_SIN_SE,
         -ACC_SLEEP_MIDP_RAW_SIN_P)

colnames(accelmidsum_dat_filtered) <- c("SNP","CHR","BP","A1","A2","EAF","BETA","SE","P")

saveRDS(acceldursum_dat_filtered, file = "acceldursum_dat_filtered.rds")
saveRDS(accelmidsum_dat_filtered, file = "accelmidsum_dat_filtered.rds")

# ===== 3. MR分析数据准备 =====
# ===== 3.0 准备各个暴露数据集 (clumped) =====
#### (1) Short sleep ####
# 1)提取short sleep GWAS数据
##  select shortsum_dat P< 5e-8 的行
shortsum_dat_filtered <- subset(shortsum_dat, P < 5e-8)
shortsum_dat_filtered <- as.data.frame(shortsum_dat_filtered)
print(paste("number of filtered SNP:", nrow(shortsum_dat_filtered)))
#rm(shortsum_dat)
head(shortsum_dat_filtered)

## 2)格式化数据 (Munging)
exp_dat <- format_data(
  dat = shortsum_dat_filtered,
  type = "exposure",
  snp_col = "SNP",           # 这一列应该是 rs 开头的编号
  beta_col = "BETA",         # 效应值
  se_col = "SE",             # 标准误
  eaf_col = "EAF",           # 效应等位基因频率 (如果没有这列，可删掉此行)
  effect_allele_col = "A1",  # 效应等位基因 (通常是 A/T/C/G)
  other_allele_col = "A2",   # 其他等位基因
  pval_col = "P",            # P值
  
)

# 3)去除连锁不平衡 (Clumping)
short_exp_clumped <- clump_data(exp_dat)

#### (1b) Long sleep ####
# 1)提取long sleep GWAS数据
##  select longsum_dat P< 5e-8 的行
longsum_dat <- fread("longsleep_full_gwas.txt")
longsum_dat <- as.data.frame(longsum_dat)

longsum_dat_filtered <- subset(longsum_dat, P < 5e-8)
longsum_dat_filtered <- as.data.frame(longsum_dat_filtered)
print(paste("number of filtered SNP:", nrow(longsum_dat_filtered)))
#rm(longsum_dat)
head(longsum_dat_filtered)

## 2)格式化数据 (Munging)
exp_dat <- format_data(
  dat = longsum_dat_filtered,
  type = "exposure",
  snp_col = "SNP",           # 这一列应该是 rs 开头的编号
  beta_col = "BETA",         # 效应值
  se_col = "SE",             # 标准误
  eaf_col = "EAF",           # 效应等位基因频率 (如果没有这列，可删掉此行)
  effect_allele_col = "A1",  # 效应等位基因 (通常是 A/T/C/G)
  other_allele_col = "A2",   # 其他等位基因
  pval_col = "P",            # P值
  
)

# 3)去除连锁不平衡 (Clumping)
long_exp_clumped <- clump_data(exp_dat)

#### (2) Urate ####
# 直接从Open GWAS官网提取
urate_exp_dat <- extract_instruments(outcomes = 'ieu-a-1055')

# 进行 Clumping 去除连锁不平衡 (通常默认 r2=0.001, kb=10000)
urate_exp_clumped <- clump_data(urate_exp_dat)

print(paste("成功提取并 Clump 后的尿酸 SNP 数量:", nrow(urate_exp_clumped)))

#### (3) Chronotype ####
# 1)提取chronotype GWAS数据
##  select P< 5e-8 的行
chronotype_dat_filtered <- subset(chronotype_dat, P < 5e-8)
chronotype_dat_filtered <- as.data.frame(chronotype_dat_filtered)
print(paste("number of filtered SNP:", nrow(chronotype_dat_filtered)))
head(chronotype_dat_filtered)

## 2)格式化数据 (Munging)
exp_dat <- format_data(
  dat = chronotype_dat_filtered,
  type = "exposure",
  snp_col = "SNP",           # 这一列应该是 rs 开头的编号
  beta_col = "BETA",         # 效应值
  se_col = "SE",             # 标准误
  eaf_col = "EAF",           # 效应等位基因频率 (如果没有这列，可删掉此行)
  effect_allele_col = "A1",  # 效应等位基因 (通常是 A/T/C/G)
  other_allele_col = "A2",   # 其他等位基因
  pval_col = "P",            # P值
)

# 3)去除连锁不平衡 (Clumping)
chro_exp_clumped <- clump_data(exp_dat)

#### (4) BMI ####
# 1) 提取新的暴露数据 (bmi)
# 直接从Open GWAS官网提取
bmi_exp_dat <- extract_instruments(outcomes = 'ieu-a-835')

# 进行 Clumping 去除连锁不平衡 (通常默认 r2=0.001, kb=10000)
bmi_exp_clumped <- clump_data(bmi_exp_dat)

print(paste("成功提取并 Clump 后的BMI SNP 数量:", nrow(bmi_exp_clumped)))

#### (5) eGFR ####
# 1)提取short sleep GWAS数据
##  select shortsum_dat P< 5e-8 的行
accelmidsum_dat_filtered <- readRDS("acceldursum_dat_filtered.rds")
egfrsum_dat_filtered <- subset(egfrsum_dat, P < 5e-8)
egfrsum_dat_filtered <- as.data.frame(egfrsum_dat_filtered)
print(paste("number of filtered SNP:", nrow(egfrsum_dat_filtered)))

head(egfrsum_dat_filtered)

## 2)格式化数据 (Munging)
exp_dat <- format_data(
  dat = egfrsum_dat_filtered,
  type = "exposure",
  snp_col = "SNP",           # 这一列应该是 rs 开头的编号
  beta_col = "BETA",         # 效应值
  se_col = "SE",             # 标准误
  eaf_col = "EAF",           # 效应等位基因频率 (如果没有这列，可删掉此行)
  effect_allele_col = "A1",  # 效应等位基因 (通常是 A/T/C/G)
  other_allele_col = "A2",   # 其他等位基因
  pval_col = "P",            # P值
  
)

# 3)去除连锁不平衡 (Clumping)
egfr_exp_clumped <- clump_data(exp_dat)

#### (6) Accel sleep duration ####
# 1)提取Accel sleep duration GWAS数据
##  select P< 5e-8 的行
acceldursum_dat_filtered <- readRDS("acceldursum_dat_filtered.rds")

print(paste("number of filtered SNP:", nrow(acceldursum_dat_filtered)))

head(acceldursum_dat_filtered)

## 2)格式化数据 (Munging)
exp_dat <- format_data(
  dat = acceldursum_dat_filtered,
  type = "exposure",
  snp_col = "SNP",           # 这一列应该是 rs 开头的编号
  beta_col = "BETA",         # 效应值
  se_col = "SE",             # 标准误
  eaf_col = "EAF",           # 效应等位基因频率 (如果没有这列，可删掉此行)
  effect_allele_col = "A1",  # 效应等位基因 (通常是 A/T/C/G)
  other_allele_col = "A2",   # 其他等位基因
  pval_col = "P",            # P值
  
)

# 3)去除连锁不平衡 (Clumping)
acceldur_exp_clumped <- clump_data(exp_dat)

#### (7) Accel sleep midpoint ####
# 1)提取Accel sleep midpoint GWAS数据
##  select P< 5e-8 的行
accelmidsum_dat_filtered <- readRDS("accelmidsum_dat_filtered.rds")

print(paste("number of filtered SNP:", nrow(accelmidsum_dat_filtered)))

head(acceldursum_dat_filtered)

## 2)格式化数据 (Munging)
exp_dat <- format_data(
  dat = accelmidsum_dat_filtered,
  type = "exposure",
  snp_col = "SNP",           # 这一列应该是 rs 开头的编号
  beta_col = "BETA",         # 效应值
  se_col = "SE",             # 标准误
  eaf_col = "EAF",           # 效应等位基因频率 (如果没有这列，可删掉此行)
  effect_allele_col = "A1",  # 效应等位基因 (通常是 A/T/C/G)
  other_allele_col = "A2",   # 其他等位基因
  pval_col = "P",            # P值
  
)

# 3)去除连锁不平衡 (Clumping)
accelmid_exp_clumped <- clump_data(exp_dat)

# ===== 3.1 short sleep → urate MR 数据准备 =====
# Prepared exposure data for short sleep after clumping: short_exp_clumped

# 4). 提取结局数据
# proxies = TRUE 是为了防止某些 SNP 在结局里找不到，允许找替身
out_dat <- extract_outcome_data(
  snps = short_exp_clumped$SNP,
  outcomes = 'ieu-a-1055',  ## urate open GWAS ID
  proxies = TRUE 
)

print(paste("number of successfully extracted SNP for UA:", nrow(out_dat)))

# 5). 协调数据 (Harmonise)
dat_short_urate <- harmonise_data(
  exposure_dat = short_exp_clumped,
  outcome_dat = out_dat
)

valid_snp_count <- sum(dat_short_urate$mr_keep)
print(paste("number of SNP after harmonization:", valid_snp_count)) 
# date:2026/3/29, 剩余21个snp
#筛选协调后的21个snp
dat_short_urate <- subset(dat_short_urate, mr_keep == TRUE)
# save
saveRDS(dat_short_urate, file = "D:/work/BTH_cohort/sleep_urate_project/dat_shortsleep_to_urate_harmonised_snps.rds")

# ===== 3.2 urate → short sleep MR 数据准备 =====
# Prepared exposure data for urate after clumping: urate_exp_clumped

# 2) 从本地数据框中提取结局数据 (Short sleep duration)
short_out_dat <- format_data(
  dat = shortsum_dat,                 # 您的完整本地数据框
  type = "outcome",                   # 告诉包这是结局数据
  snps = urate_exp_clumped$SNP,       # 关键：只提取尿酸的那些显著 SNP
  snp_col = "SNP",
  chr_col = "CHR",
  pos_col = "BP",
  effect_allele_col = "A1",      # 通常 ALLELE1 是效应等位基因
  other_allele_col = "A2",       # ALLELE0 是参考等位基因
  eaf_col = "EAF",                 # 效应等位基因频率
  beta_col = "BETA",
  se_col = "SE",
  pval_col = "P"
)

print(paste("在短睡眠数据中成功直接匹配到的 SNP 数量:", nrow(short_out_dat)))

# 3) 协调数据 (Harmonise)
dat_urate_short <- harmonise_data(
  exposure_dat = urate_exp_clumped, 
  outcome_dat = short_out_dat
)

# 剔除无法对齐的 SNP
## 协调后余25个snp
dat_urate_short <- subset(dat_urate_short, mr_keep == TRUE)
print(paste("Harmonise 后最终用于反向 MR 的 SNP 数量:", nrow(dat_urate_short)))

# save
saveRDS(dat_urate_short, file = "D:/work/BTH_cohort/sleep_urate_project/dat_urate_to_shortsleep_harmonised_snps.rds")

# ===== 3.1b long sleep → urate MR 数据准备 =====
# Prepared exposure data for long sleep after clumping: long_exp_clumped

# 4). 提取结局数据
# proxies = TRUE 是为了防止某些 SNP 在结局里找不到，允许找替身
out_dat <- extract_outcome_data(
  snps = long_exp_clumped$SNP,
  outcomes = 'ieu-a-1055',  ## urate open GWAS ID
  proxies = TRUE 
)

print(paste("number of successfully extracted SNP for UA:", nrow(out_dat)))

# 5). 协调数据 (Harmonise)
dat_long_urate <- harmonise_data(
  exposure_dat = long_exp_clumped,
  outcome_dat = out_dat
)

valid_snp_count <- sum(dat_long_urate$mr_keep)
print(paste("number of SNP after harmonization:", valid_snp_count)) 
# date:2026/5/9, 剩余4个snp
#筛选协调后的21个snp
dat_long_urate <- subset(dat_long_urate, mr_keep == TRUE)
# save
saveRDS(dat_long_urate, file = "D:/work/BTH_cohort/sleep_urate_project/dat_longsleep_to_urate_harmonised_snps.rds")

# ===== 3.2b urate → long sleep MR 数据准备 =====
# Prepared exposure data for urate after clumping: urate_exp_clumped

# 2) 从本地数据框中提取结局数据 (Long sleep duration)
long_out_dat <- format_data(
  dat = longsum_dat,                 # 您的完整本地数据框
  type = "outcome",                   # 告诉包这是结局数据
  snps = urate_exp_clumped$SNP,       # 关键：只提取尿酸的那些显著 SNP
  snp_col = "SNP",
  chr_col = "CHR",
  pos_col = "BP",
  effect_allele_col = "A1",      # 通常 ALLELE1 是效应等位基因
  other_allele_col = "A2",       # ALLELE0 是参考等位基因
  eaf_col = "EAF",                 # 效应等位基因频率
  beta_col = "BETA",
  se_col = "SE",
  pval_col = "P"
)

print(paste("在长睡眠数据中成功直接匹配到的 SNP 数量:", nrow(long_out_dat)))

# 3) 协调数据 (Harmonise)
dat_urate_long <- harmonise_data(
  exposure_dat = urate_exp_clumped, 
  outcome_dat = long_out_dat
)

# 剔除无法对齐的 SNP
## 协调后余25个snp
dat_urate_long <- subset(dat_urate_long, mr_keep == TRUE)
print(paste("Harmonise 后最终用于反向 MR 的 SNP 数量:", nrow(dat_urate_long)))

# save
saveRDS(dat_urate_long, file = "D:/work/BTH_cohort/sleep_urate_project/dat_urate_to_longsleep_harmonised_snps.rds")

# ===== 3.3 chronotype → urate MR 数据准备 =====
# Prepared exposure data for chronotype after clumping: chro_exp_clumped

# 4). 提取结局数据
# proxies = TRUE 是为了防止某些 SNP 在结局里找不到，允许找替身
out_dat <- extract_outcome_data(
  snps = chro_exp_clumped$SNP,
  outcomes = 'ieu-a-1055',  ## urate open GWAS ID
  proxies = TRUE 
)

print(paste("number of successfully extracted SNP for UA:", nrow(out_dat)))

# 5). 协调数据 (Harmonise)
dat_chro_urate <- harmonise_data(
  exposure_dat = chro_exp_clumped,
  outcome_dat = out_dat
)

valid_snp_count <- sum(dat_chro_urate$mr_keep)
print(paste("number of SNP after harmonization:", valid_snp_count)) 
# date:2026/4/5, 剩余108个snp
#筛选协调后的108个snp
dat_chro_urate <- subset(dat_chro_urate, mr_keep == TRUE)
# save
saveRDS(dat_chro_urate, file = "D:/work/BTH_cohort/sleep_urate_project/dat_chronotype_to_urate_harmonised_snps.rds")

# ===== 3.4 urate → chronotype MR 数据准备 =====

# 2) 从本地数据框中提取结局数据 (chronotype)
chro_out_dat <- format_data(
  dat = chronotype_dat,                 # 您的完整本地数据框
  type = "outcome",                   # 告诉包这是结局数据
  snps = urate_exp_clumped$SNP,       # 关键：只提取尿酸的那些显著 SNP
  snp_col = "SNP",
  chr_col = "CHR",
  pos_col = "BP",
  effect_allele_col = "A1",      # 通常 ALLELE1 是效应等位基因
  other_allele_col = "A2",       # ALLELE0 是参考等位基因
  eaf_col = "EAF",                 # 效应等位基因频率
  beta_col = "BETA",
  se_col = "SE",
  pval_col = "P"
)

print(paste("在chronotype数据中成功直接匹配到的 SNP 数量:", nrow(chro_out_dat)))

# 3) 协调数据 (Harmonise)
dat_urate_chro <- harmonise_data(
  exposure_dat = urate_exp_clumped, 
  outcome_dat = chro_out_dat
)

# 剔除无法对齐的 SNP
## 协调后余25个snp
dat_urate_chro <- subset(dat_urate_chro, mr_keep == TRUE)
print(paste("Harmonise 后最终用于反向 MR 的 SNP 数量:", nrow(dat_urate_chro)))

# save
saveRDS(dat_urate_chro, file = "D:/work/BTH_cohort/sleep_urate_project/dat_urate_to_chronotype_harmonised_snps.rds")

# ===== 3.5 short sleep → bmi MR 数据准备 =====
# Prepared exposure data for short sleep after clumping: short_exp_clumped

# 4). 提取结局数据
# proxies = TRUE 是为了防止某些 SNP 在结局里找不到，允许找替身
out_dat <- extract_outcome_data(
  snps = short_exp_clumped$SNP,
  outcomes = 'ieu-a-835',  ## bmi open GWAS ID
  proxies = TRUE 
)

print(paste("number of successfully extracted SNP for BMI:", nrow(out_dat)))

# 5). 协调数据 (Harmonise)
dat_short_bmi <- harmonise_data(
  exposure_dat = short_exp_clumped,
  outcome_dat = out_dat
)

valid_snp_count <- sum(dat_short_bmi$mr_keep)
print(paste("number of SNP after harmonization:", valid_snp_count)) 
# date:2026/4/14, 剩余22个snp
#筛选协调后的22个snp
dat_short_bmi <- subset(dat_short_bmi, mr_keep == TRUE)
# save
saveRDS(dat_short_bmi, file = "D:/work/BTH_cohort/sleep_urate_project/dat_shortsleep_to_bmi_harmonised_snps.rds")

# ===== 3.6 bmi → short sleep MR 数据准备 =====
# Prepared exposure data for bmi after clumping: bmi_exp_clumped

# 2) 从本地数据框中提取结局数据 (Short sleep duration)
short_out_dat <- format_data(
  dat = shortsum_dat,                 # 您的完整本地数据框
  type = "outcome",                   # 告诉包这是结局数据
  snps = bmi_exp_clumped$SNP,       # 关键：只提取BMI的那些显著 SNP
  snp_col = "SNP",
  chr_col = "CHR",
  pos_col = "BP",
  effect_allele_col = "A1",      # 通常 ALLELE1 是效应等位基因
  other_allele_col = "A2",       # ALLELE0 是参考等位基因
  eaf_col = "EAF",                 # 效应等位基因频率
  beta_col = "BETA",
  se_col = "SE",
  pval_col = "P"
)

print(paste("在短睡眠数据中成功直接匹配到的 SNP 数量:", nrow(short_out_dat)))

# 3) 协调数据 (Harmonise)
dat_bmi_short <- harmonise_data(
  exposure_dat = bmi_exp_clumped, 
  outcome_dat = short_out_dat
)

# 剔除无法对齐的 SNP
## 协调后余68个snp
dat_bmi_short <- subset(dat_bmi_short, mr_keep == TRUE)
print(paste("Harmonise 后最终用于反向 MR 的 SNP 数量:", nrow(dat_bmi_short)))

# save
saveRDS(dat_bmi_short, file = "D:/work/BTH_cohort/sleep_urate_project/dat_bmi_to_shortsleep_harmonised_snps.rds")

# ===== 3.7 short sleep → eGFR MR 数据准备 =====
# Prepared exposure data for short sleep after clumping: short_exp_clumped

# 2) 从本地数据框中提取结局数据 (eGFR)
egfr_out_dat <- format_data(
  dat = egfrsum_dat,                 # 您的完整本地数据框
  type = "outcome",                   # 告诉包这是结局数据
  snps = short_exp_clumped$SNP,       # 关键：只提取short sleep的那些显著 SNP
  snp_col = "SNP",
  chr_col = "CHR",
  pos_col = "BP",
  effect_allele_col = "A1",      # 通常 ALLELE1 是效应等位基因
  other_allele_col = "A2",       # ALLELE0 是参考等位基因
  eaf_col = "EAF",                 # 效应等位基因频率
  beta_col = "BETA",
  se_col = "SE",
  pval_col = "P"
)

print(paste("在eGFR数据中成功直接匹配到的 SNP 数量:", nrow(egfr_out_dat)))

# 3) 协调数据 (Harmonise)
dat_short_egfr <- harmonise_data(
  exposure_dat = short_exp_clumped, 
  outcome_dat = egfr_out_dat
)

# 剔除无法对齐的 SNP
## 协调后余24个snp
dat_short_egfr <- subset(dat_short_egfr, mr_keep == TRUE)
print(paste("Harmonise 后最终用于反向 MR 的 SNP 数量:", nrow(dat_short_egfr)))

# save
saveRDS(dat_short_egfr, file = "D:/work/BTH_cohort/sleep_urate_project/dat_shortsleep_to_egfr_harmonised_snps.rds")

# ===== 3.8 eGFR → short sleep MR 数据准备 =====
# Prepared exposure data for bmi after clumping: bmi_exp_clumped

# 2) 从本地数据框中提取结局数据 (Short sleep duration)
short_out_dat <- format_data(
  dat = shortsum_dat,                 # 您的完整本地数据框
  type = "outcome",                   # 告诉包这是结局数据
  snps = egfr_exp_clumped$SNP,       # 关键：只提取eGFR的那些显著 SNP
  snp_col = "SNP",
  chr_col = "CHR",
  pos_col = "BP",
  effect_allele_col = "A1",      # 通常 ALLELE1 是效应等位基因
  other_allele_col = "A2",       # ALLELE0 是参考等位基因
  eaf_col = "EAF",                 # 效应等位基因频率
  beta_col = "BETA",
  se_col = "SE",
  pval_col = "P"
)

print(paste("在短睡眠数据中成功直接匹配到的 SNP 数量:", nrow(short_out_dat)))

# 3) 协调数据 (Harmonise)
dat_egfr_short <- harmonise_data(
  exposure_dat = egfr_exp_clumped, 
  outcome_dat = short_out_dat
)

# 剔除无法对齐的 SNP
## 协调后余197个snp
dat_egfr_short <- subset(dat_egfr_short, mr_keep == TRUE)
print(paste("Harmonise 后最终用于反向 MR 的 SNP 数量:", nrow(dat_egfr_short)))

# save
saveRDS(dat_egfr_short, file = "D:/work/BTH_cohort/sleep_urate_project/dat_egfr_to_shortsleep_harmonised_snps.rds")

# ===== 3.9 Accel sleep duration → urate MR 数据准备 =====
# Prepared exposure data for short sleep after clumping: acceldur_exp_clumped

# 4). 提取结局数据
# proxies = TRUE 是为了防止某些 SNP 在结局里找不到，允许找替身
out_dat <- extract_outcome_data(
  snps = acceldur_exp_clumped$SNP,
  outcomes = 'ieu-a-1055',  ## urate open GWAS ID
  proxies = TRUE 
)

print(paste("number of successfully extracted SNP for UA:", nrow(out_dat)))

# 5). 协调数据 (Harmonise)
dat_acceldur_urate <- harmonise_data(
  exposure_dat = acceldur_exp_clumped,
  outcome_dat = out_dat
)

valid_snp_count <- sum(dat_acceldur_urate$mr_keep)
print(paste("number of SNP after harmonization:", valid_snp_count)) 
# date:2026/5/8, 剩余6个snp
#筛选协调后的6个snp
dat_acceldur_urate <- subset(dat_acceldur_urate, mr_keep == TRUE)
# save
saveRDS(dat_acceldur_urate, file = "D:/work/BTH_cohort/sleep_urate_project/dat_acceldur_to_urate_harmonised_snps.rds")

# ===== 3.10 Accel sleep midpoint → urate MR 数据准备 =====
# Prepared exposure data for short sleep after clumping: accelmid_exp_clumped
# 4). 提取结局数据
# proxies = TRUE 是为了防止某些 SNP 在结局里找不到，允许找替身
out_dat <- extract_outcome_data(
  snps = accelmid_exp_clumped$SNP,
  outcomes = 'ieu-a-1055',  ## urate open GWAS ID
  proxies = TRUE 
)

print(paste("number of successfully extracted SNP for UA:", nrow(out_dat)))

# 5). 协调数据 (Harmonise)
dat_acceldur_urate <- harmonise_data(
  exposure_dat = acceldur_exp_clumped,
  outcome_dat = out_dat
)

valid_snp_count <- sum(dat_acceldur_urate$mr_keep)
print(paste("number of SNP after harmonization:", valid_snp_count)) 
# date:2026/5/8, 剩余6个snp
#筛选协调后的6个snp
dat_acceldur_urate <- subset(dat_acceldur_urate, mr_keep == TRUE)
# save
saveRDS(dat_acceldur_urate, file = "D:/work/BTH_cohort/sleep_urate_project/dat_acceldur_to_urate_harmonised_snps.rds")

# 4). 提取结局数据
# proxies = TRUE 是为了防止某些 SNP 在结局里找不到，允许找替身
out_dat <- extract_outcome_data(
  snps = acceldur_exp_clumped$SNP,
  outcomes = 'ieu-a-1055',  ## urate open GWAS ID
  proxies = TRUE 
)

print(paste("number of successfully extracted SNP for UA:", nrow(out_dat)))

# 5). 协调数据 (Harmonise)
dat_acceldur_urate <- harmonise_data(
  exposure_dat = acceldur_exp_clumped,
  outcome_dat = out_dat
)

valid_snp_count <- sum(dat_acceldur_urate$mr_keep)
print(paste("number of SNP after harmonization:", valid_snp_count)) 
# date:2026/5/8, 剩余6个snp
#筛选协调后的6个snp
dat_acceldur_urate <- subset(dat_acceldur_urate, mr_keep == TRUE)
# save
saveRDS(dat_acceldur_urate, file = "D:/work/BTH_cohort/sleep_urate_project/dat_acceldur_to_urate_harmonised_snps.rds")

# ===== 3. Radial MR: 剔除outliers =====
#### 3.1 Radial MR
# 定义核心函数: run_radial_summary
run_radial_summary <- function(dat, exposure_name, outcome_name) {
  
  message(sprintf(">>> 正在运行 Radial MR: %s TO %s <<<", exposure_name, outcome_name))
  
  # 1. 强制仅保留有效 SNP (修复幽灵自由度)
  dat_valid <- subset(dat, mr_keep == TRUE)
  initial_n <- nrow(dat_valid)
  
  # 2. 格式化数据
  radial_dat <- format_radial(
    BXG = dat_valid$beta.exposure,
    BYG = dat_valid$beta.outcome,
    seBXG = dat_valid$se.exposure,
    seBYG = dat_valid$se.outcome,
    RSID = dat_valid$SNP
  )
  
  # 3. 运行 Radial IVW 核心算法
  radial_res <- ivw_radial(radial_dat, alpha = 0.05, weights = 1)
  
  # 4. 提取并计算全局异质性 (Global Q & P)
  global_q <- NA
  global_p <- NA
  if ("qstatistic" %in% names(radial_res)) {
    global_q <- as.numeric(radial_res$qstatistic[1])
    global_p <- pchisq(global_q, df = initial_n - 1, lower.tail = FALSE)
  }
  
  # 5. 智能提取离群点及其特异性 Q 和 P
  outliers <- radial_res$outliers
  has_outliers <- "No"
  outlier_details <- "None"
  retained_n <- initial_n
  
  if (!is.null(outliers) && is.data.frame(outliers) && nrow(outliers) > 0) {
    has_outliers <- "Yes"
    retained_n <- initial_n - nrow(outliers)
    
    # 遍历每个离群点，将 SNP、Q值、P值 组装成优雅的字符串
    detail_list <- sapply(1:nrow(outliers), function(i) {
      snp_name <- outliers$SNP[i]
      
      # 稳健提取 Q 和 P (防报错设计)
      q_val <- if("Q_statistic" %in% names(outliers)) round(outliers$Q_statistic[i], 2) else "NA"
      p_val <- if("p.value" %in% names(outliers)) signif(outliers$p.value[i], 3) else "NA"
      
      # 组装成: rs13107325 (Q=10.04, P=0.00153)
      sprintf("%s (Q=%s, P=%s)", snp_name, q_val, p_val)
    })
    
    # 将多个离群点用分号连接
    outlier_details <- paste(detail_list, collapse = "; ")
  }
  
  # 6. 整理为极致干净的 Data Frame 输出
  res_df <- data.frame(
    Direction = paste(exposure_name, "to", outcome_name),
    Initial_SNPs = initial_n,
    Global_Q = round(global_q, 2),
    Global_P = signif(global_p, 3),
    Has_Outliers = has_outliers,
    Outliers_Detail = outlier_details, # 🌟 包含具体 SNP, Q, P 的详细列
    Retained_SNPs = retained_n,
    stringsAsFactors = FALSE
  )
  
  return(res_df)
}

# 批量执行代码

# 导入已处理好的harmonised数据集，无需重复运行“3. MR分析数据准备”
dat_short_urate <- readRDS("dat_shortsleep_to_urate_harmonised_snps.rds")
dat_urate_short <- readRDS("dat_urate_to_shortsleep_harmonised_snps.rds")
dat_chro_urate <- readRDS("dat_chronotype_to_urate_harmonised_snps.rds")
dat_urate_chro <- readRDS("dat_urate_to_chronotype_harmonised_snps.rds")
dat_short_bmi <- readRDS("dat_shortsleep_to_bmi_harmonised_snps.rds")
dat_bmi_short <- readRDS("dat_bmi_to_shortsleep_harmonised_snps.rds")
dat_short_egfr <- readRDS("dat_shortsleep_to_egfr_harmonised_snps.rds")
dat_egfr_short <- readRDS("dat_egfr_to_shortsleep_harmonised_snps.rds")
## long sleep-urate
dat_long_urate <- readRDS("dat_longsleep_to_urate_harmonised_snps.rds")
dat_urate_long <- readRDS("dat_urate_to_longsleep_harmonised_snps.rds")

## Accel sleep duration to urate
dat_acceldur_urate <- readRDS("dat_acceldur_to_urate_harmonised_snps.rds")

res_1 <- run_radial_summary(dat_short_urate, "Short Sleep", "Urate")
res_2 <- run_radial_summary(dat_urate_short, "Urate", "Short Sleep")
res_3 <- run_radial_summary(dat_chro_urate, "Chronotype", "Urate")
res_4 <- run_radial_summary(dat_urate_chro, "Urate", "Chronotype")

res_5 <- run_radial_summary(dat_short_bmi, "Short Sleep", "BMI")
res_6 <- run_radial_summary(dat_bmi_short, "BMI", "Short Sleep")
res_7 <- run_radial_summary(dat_short_egfr, "Short Sleep", "eGFR")
res_8 <- run_radial_summary(dat_egfr_short, "eGFR", "Short Sleep")

## long sleep to urate MR only includes 4 snps, not possible for Radial MR
#res_1b <- run_radial_summary(dat_long_urate, "Long Sleep", "Urate")
res_2b <- run_radial_summary(dat_urate_long, "Urate", "Long Sleep")

res_9 <- run_radial_summary(dat_acceldur_urate, "Acceldur", "Urate")

final_radial_table <- rbind(res_1, res_2, res_3, res_4,
                            res_5, res_6, res_7, res_8)

print(final_radial_table)
write.csv(final_radial_table, "D:/work/BTH_cohort/sleep_urate_project/results/Supplementary_Table_Radial_Details_0409.csv", row.names = FALSE)

#### 3.2 剔除 outlier snp

# 定义核心函数: auto_remove_outliers
auto_remove_outliers <- function(dat, radial_res_row) {
  
  # 1. 提取包含离群点详细信息的字符串
  outlier_str <- radial_res_row$Outliers_Detail
  
  # 2. 智能判断：如果没有离群点，或由于 SNP 太少未运行 Radial MR，直接放行
  if (is.na(outlier_str) || outlier_str == "None" || outlier_str == "Not applicable (n<5)" || outlier_str == "") {
    message("✅ 未检测到需要剔除的离群点，维持原数据集不变。")
    return(dat)
  }
  
  # 3. 核心解析：强大的正则表达式
  # 步骤 A: 如果有多个 SNP，按分号进行分割
  snp_parts <- unlist(strsplit(outlier_str, ";\\s*"))
  
  # 步骤 B: 删掉每个字符串里空格及 "(" 之后的所有内容，只留下纯 rs 号
  # 正则表达式 "\\s*\\(Q=.*" 的意思是：匹配 0个或多个空格，接着匹配 "(Q="，接着匹配后面所有字符，然后替换为空
  outliers_to_remove <- gsub("\\s*\\(Q=.*", "", snp_parts)
  
  # 4. 打印剔除信息，方便您在控制台二次核对
  message(sprintf("⚠️ 自动识别到 %d 个离群点准备剔除: %s", 
                  length(outliers_to_remove), 
                  paste(outliers_to_remove, collapse = ", ")))
  
  # 5. 执行数据剔除 (并确保基础的 mr_keep == TRUE 质控)
  dat_valid <- subset(dat, mr_keep == TRUE)
  initial_n <- nrow(dat_valid)
  
  dat_clean <- dat_valid[!(dat_valid$SNP %in% outliers_to_remove), ]
  final_n <- nrow(dat_clean)
  
  message(sprintf("✅ 剔除完成！有效 SNP 数量从 %d 降至 %d", initial_n, final_n))
  
  return(dat_clean)
}

# 执行剔除
dat_short_urate_clean <- auto_remove_outliers(dat_short_urate, res_1)
dat_urate_short_clean <- auto_remove_outliers(dat_urate_short, res_2)
dat_chro_urate_clean <- auto_remove_outliers(dat_chro_urate, res_3)
dat_urate_chro_clean <- auto_remove_outliers(dat_urate_chro, res_4)

dat_short_bmi_clean <- auto_remove_outliers(dat_short_bmi, res_5)
dat_bmi_short_clean <- auto_remove_outliers(dat_bmi_short, res_6)
dat_short_egfr_clean <- auto_remove_outliers(dat_short_egfr, res_7)
dat_egfr_short_clean <- auto_remove_outliers(dat_egfr_short, res_8)

dat_long_urate_clean <- dat_long_urate ## skip Radial MR
dat_urate_long_clean <- auto_remove_outliers(dat_urate_long, res_2b)

dat_acceldur_urate_clean <- auto_remove_outliers(dat_acceldur_urate, res_9)

# save
saveRDS(dat_short_urate_clean, file = "D:/work/BTH_cohort/sleep_urate_project/dat_short_urate_clean.rds")
saveRDS(dat_urate_short_clean, file = "D:/work/BTH_cohort/sleep_urate_project/dat_urate_short_clean.rds")
saveRDS(dat_chro_urate_clean, file = "D:/work/BTH_cohort/sleep_urate_project/dat_chro_urate_clean.rds")
saveRDS(dat_urate_chro_clean, file = "D:/work/BTH_cohort/sleep_urate_project/dat_urate_chro_clean.rds")

saveRDS(dat_short_bmi_clean, file = "D:/work/BTH_cohort/sleep_urate_project/dat_short_bmi_clean.rds")
saveRDS(dat_bmi_short_clean, file = "D:/work/BTH_cohort/sleep_urate_project/dat_bmi_short_clean.rds")
saveRDS(dat_short_egfr_clean, file = "D:/work/BTH_cohort/sleep_urate_project/dat_short_egfr_clean.rds")
saveRDS(dat_egfr_short_clean, file = "D:/work/BTH_cohort/sleep_urate_project/dat_egfr_short_clean.rds")

saveRDS(dat_long_urate_clean, file = "D:/work/BTH_cohort/sleep_urate_project/dat_long_urate_clean.rds")
saveRDS(dat_urate_long_clean, file = "D:/work/BTH_cohort/sleep_urate_project/dat_urate_long_clean.rds")

saveRDS(dat_acceldur_urate_clean, file = "D:/work/BTH_cohort/sleep_urate_project/dat_acceldur_urate_clean.rds")

# ===== 4. Formal MR analysis =====

# 定义核心函数: run_final_mr_pipeline
run_final_mr_pipeline <- function(dat, exposure_name, outcome_name, outlier_list = NULL, plot_output_dir = "MR_plots") {
  
  # 创建图片保存目录
  if (!dir.exists(plot_output_dir)) {
    dir.create(plot_output_dir)
  }
  
  direction_str <- paste(exposure_name, "to", outcome_name)
  file_safe_name <- gsub(" ", "_", direction_str)
  
  message(sprintf("\n>>> 🚀 开始最终 MR 分析 Pipeline: %s <<<", direction_str))
  
  # 1. 核心数据质控与离群点剔除
  # 1.1 应用基础质控 (Harmonise 成功的 SNPs)
  dat_valid <- subset(dat, mr_keep == TRUE)
  initial_n <- nrow(dat_valid)
  
  # 1.2 处理离群点输入
  outliers_to_remove <- NULL
  if (is.null(outlier_list) || outlier_list == "None" || outlier_list == "NA") {
    outliers_to_remove <- NULL
  } else if (is.character(outlier_list)) {
    # 兼容两种输入：用分号拼接的字符串，或者向量
    if (length(outlier_list) == 1 && grepl(";", outlier_list)) {
      outliers_to_remove <- unlist(strsplit(gsub("\\s+", "", outlier_list), ";"))
    } else {
      outliers_to_remove <- outlier_list
    }
  }
  
  # 1.3 执行离群点剔除
  if (!is.null(outliers_to_remove)) {
    message(paste("正在剔除 Radial MR 发现的离群点:", length(outliers_to_remove), "个"))
    # 使用 %in% 进行安全过滤
    dat_final <- dat_valid[!(dat_valid$SNP %in% outliers_to_remove), ]
  } else {
    message("未检测到有效离群点，直接进行基础分析。")
    dat_final <- dat_valid
  }
  
  final_n <- nrow(dat_final)
  message(sprintf("质控与排雷完成。初始 SNPs: %d, 最终 SNPs: %d", initial_n, final_n))
  
  # 安全检查
  if (final_n < 2) {
    message("❌ 错误：最终 SNPs 数量小于 2，无法进行标准 MR 分析和作图。")
    return(NULL)
  }
  
  # 2. 运行标准 MR 分析 (包含多种方法)
  message("正在运行标准 MR 分析...")
  set.seed(1234)
  mr_res <- mr(dat_final)
  
  # 整理为 Publication-Ready 的 Data Frame
  res_df <- data.frame(
    Direction = direction_str,
    Initial_SNPs_n = initial_n,
    Radial_Outliers_Removed = if(is.null(outliers_to_remove)) 0 else length(outliers_to_remove),
    Method = mr_res$method,
    nsnp = mr_res$nsnp,
    Beta = mr_res$b,
    SE = mr_res$se,
    P_value = mr_res$pval,
    stringsAsFactors = FALSE
  )
  
  # 3. 自动化可视化集成
  message("正在生成可视化图表...")
  
  # 针对 Long Sleep (SNP 极少) 的作图安全处理
  can_do_loo <- final_n >= 3
  
  # 3.1 散点图 (Scatter Plot)
  scatter_data <- mr_scatter_plot(mr_res, dat_final)
  p1 <- scatter_data[[1]] + 
    labs(title = "Scatter Plot") +
    # 🌟 动态注入 exposure 和 outcome
    xlab(sprintf("SNP effect on %s", exposure_name)) + 
    ylab(sprintf("SNP effect on %s", outcome_name)) +
    theme(legend.position = "bottom", 
          legend.title = element_blank(),
          plot.title = element_text(hjust = 0.5))
  
  # 3.2 留一图 (Leave-one-out Plot)
  p2 <- NULL
  if (can_do_loo) {
    loo_res <- mr_leaveoneout(dat_final)
    loo_plot_data <- mr_leaveoneout_plot(loo_res)
    p2 <- loo_plot_data[[1]] + 
      labs(title = "Leave-one-out Plot") +
      # 🌟 动态注入并使用 \n 换行保持美观
      xlab(sprintf("MR effect size for\n%s on %s", exposure_name, outcome_name)) + # 注意这里补上了 + 号
      theme(plot.title = element_text(hjust = 0.5),
            axis.title.x = element_text(size = 12))
  } else {
    # 如果 SNP 数量太少，生成警告空图
    p2 <- ggplot() + 
      annotate("text", x = 4, y = 4, 
               label = sprintf("SNPs < 3 (%d)\nL-O-O not applicable", final_n), 
               size = 5) + 
      labs(title = "Leave-one-out Plot") + 
      xlab(sprintf("MR effect size for\n%s on %s", exposure_name, outcome_name)) + # 注意这里补上了 + 号
      theme(plot.title = element_text(hjust = 0.5))
  }
  
  # 3.3 漏斗图 (Funnel Plot)
  singlesnp_res <- mr_singlesnp(dat_final)
  funnel_plot_data <- mr_funnel_plot(singlesnp_res)
  p3 <- funnel_plot_data[[1]] + 
    labs(title = "Funnel Plot") +
    # 🌟 动态注入 (β_IV) 保留您的专业标记
    xlab(sprintf("MR effect size for\n%s on %s (β_IV)", exposure_name, outcome_name)) + 
    ylab("Precision (1/SE_IV)") +
    theme(legend.position = "bottom", 
          legend.direction = "vertical",
          legend.title = element_blank(),
          plot.title = element_text(hjust = 0.5))
  
  # 4. 极致合并与输出 (使用 patchwork)
  message("正在合并图片并保存...")
  
  # 将三张图横向合并 (p1 | p2 | p3)，设置比例 (例如散点图宽一点 1.2:1:1)
  # 加一个主标题注释
  combined_plot <- (p1 + p2 + p3) + 
    plot_layout(widths = c(1.2, 1, 1)) +
    plot_annotation(
      title = paste("MR Analysis for", direction_str),
      subtitle = sprintf("Based on %d SNPs", final_n),
      theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
                    plot.subtitle = element_text(size = 12, hjust = 0.5))
    )
  
  # 保存高分辨率图片 (PDF/PNG 均可，推荐 PDF 供发表)
  output_file <- file.path(plot_output_dir, paste0(file_safe_name, "_combined.pdf"))
  ggsave(output_file, combined_plot, width = 12, height = 6, units = "in", device = "pdf")
  
  message(sprintf("✅ Pipeline 完成！分析结果已生成，图片保存至: %s", output_file))
  
  # 返回结果 Data Frame，供收集汇总
  return(res_df)
}

# 将纯净的数据集送入最终分析和作图 Pipeline 
# (注意：因为此时的数据已经绝对干净，所以不需要再指定 outlier_list)
final_res_1 <- run_final_mr_pipeline(
  dat = dat_short_urate_clean, 
  exposure_name = "Short Sleep", 
  outcome_name = "Urate",
  outlier_list = NULL,           # 数据已清洗，这里设为 NULL 即可
  plot_output_dir = "MR_plots"
)

final_res_2 <- run_final_mr_pipeline(
  dat = dat_urate_short_clean, 
  exposure_name = "Urate", 
  outcome_name = "Short Sleep",
  outlier_list = NULL,           # 数据已清洗，这里设为 NULL 即可
  plot_output_dir = "MR_plots"
)

final_res_3 <- run_final_mr_pipeline(
  dat = dat_chro_urate_clean,
  exposure_name = "Chronotype", 
  outcome_name = "Urate",
  outlier_list = NULL,           # 数据已清洗，这里设为 NULL 即可
  plot_output_dir = "MR_plots"
)

final_res_4 <- run_final_mr_pipeline(
  dat = dat_urate_chro_clean, 
  exposure_name = "Urate", 
  outcome_name = "Chronotype",
  outlier_list = NULL,           # 数据已清洗，这里设为 NULL 即可
  plot_output_dir = "MR_plots"
)

final_res_5 <- run_final_mr_pipeline(
  dat = dat_short_bmi_clean, 
  exposure_name = "Short Sleep", 
  outcome_name = "BMI",
  outlier_list = NULL,           # 数据已清洗，这里设为 NULL 即可
  plot_output_dir = "MR_plots"
)

final_res_6 <- run_final_mr_pipeline(
  dat = dat_bmi_short_clean, 
  exposure_name = "BMI", 
  outcome_name = "Short Sleep",
  outlier_list = NULL,           # 数据已清洗，这里设为 NULL 即可
  plot_output_dir = "MR_plots"
)

final_res_7 <- run_final_mr_pipeline(
  dat = dat_short_egfr_clean,
  exposure_name = "Short Sleep", 
  outcome_name = "eGFR",
  outlier_list = NULL,           # 数据已清洗，这里设为 NULL 即可
  plot_output_dir = "MR_plots"
)

final_res_8 <- run_final_mr_pipeline(
  dat = dat_egfr_short_clean, 
  exposure_name = "eGFR", 
  outcome_name = "Short Sleep",
  outlier_list = NULL,           # 数据已清洗，这里设为 NULL 即可
  plot_output_dir = "MR_plots"
)

final_res_9 <- run_final_mr_pipeline(
  dat = dat_acceldur_urate_clean, 
  exposure_name = "Accel sleep duration", 
  outcome_name = "Urate",
  outlier_list = NULL,           # 数据已清洗，这里设为 NULL 即可
  plot_output_dir = "MR_plots"
)

final_res_1b <- run_final_mr_pipeline(
  dat = dat_long_urate_clean, 
  exposure_name = "Long Sleep", 
  outcome_name = "Urate",
  outlier_list = NULL,           # 数据已清洗，这里设为 NULL 即可
  plot_output_dir = "MR_plots"
)

final_res_2b <- run_final_mr_pipeline(
  dat = dat_urate_long_clean, 
  exposure_name = "Urate", 
  outcome_name = "Long Sleep",
  outlier_list = NULL,           # 数据已清洗，这里设为 NULL 即可
  plot_output_dir = "MR_plots"
)

write.csv(final_res_9, "D:/work/BTH_cohort/sleep_urate_project/results/acceldur_urate_mr.csv", row.names = FALSE)

#### Leave-many-out analysis for chronotype to urate
dat_chro_urate_clean <- readRDS("dat_chro_urate_clean.rds")

snp_exc <- c("rs3808477","rs1064213","rs72720396",
             "rs34619169","rs3100052","rs3168135")

dat_chro_urate_clean_lma <- dat_chro_urate_clean %>%
  filter(!SNP %in% snp_exc)

final_res_3_lma <- run_final_mr_pipeline(
  dat = dat_chro_urate_clean_lma,
  exposure_name = "Chronotype", 
  outcome_name = "Urate",
  outlier_list = NULL,           # 数据已清洗，这里设为 NULL 即可
  plot_output_dir = "MR_plots"
)

# ===== 附件图：散点图、漏斗图、Leave-one-out 图 =====
library(TwoSampleMR)
library(ggplot2)
library(patchwork)

# 0. 定义 8 对 MR 分析的数据和标签
mr_pairs <- list(
  list(dat = dat_short_urate_clean, exp = "Short Sleep", out = "Urate"),
  list(dat = dat_urate_short_clean, exp = "Urate",       out = "Short Sleep"),
  list(dat = dat_chro_urate_clean,  exp = "Chronotype",  out = "Urate"),
  list(dat = dat_urate_chro_clean,  exp = "Urate",       out = "Chronotype"),
  list(dat = dat_short_bmi_clean,   exp = "Short Sleep", out = "BMI"),
  list(dat = dat_bmi_short_clean,   exp = "BMI",         out = "Short Sleep"),
  list(dat = dat_short_egfr_clean,  exp = "Short Sleep", out = "eGFR"),
  list(dat = dat_egfr_short_clean,  exp = "eGFR",        out = "Short Sleep")
)

# 创建输出目录
if (!dir.exists("Supplementary_Figures")) dir.create("Supplementary_Figures")

# 1. 批量生成各类图形对象
scatter_list <- list()
funnel_list  <- list()
loo_list     <- list()
loo_nsnps    <- c()

for (i in seq_along(mr_pairs)) {
  pair <- mr_pairs[[i]]
  dat_i <- subset(pair$dat, mr_keep == TRUE)
  direction <- paste(pair$exp, "→", pair$out)
  n_snp <- nrow(dat_i)
  
  message(sprintf("正在处理 [%d/8]: %s (n=%d SNPs)", i, direction, n_snp))
  
  # MR 结果
  set.seed(1234)
  mr_res <- mr(dat_i)
  singlesnp_res <- mr_singlesnp(dat_i)
  
  # --- 散点图 ---
  p_scatter <- mr_scatter_plot(mr_res, dat_i)[[1]] +
    xlab(paste("SNP effect on", pair$exp)) +
    ylab(paste("SNP effect on", pair$out)) +
    ggtitle(direction) +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 8),
      axis.text = element_text(size = 7),
      legend.position = "none"   # 合并图中隐藏单个图例
    )
  scatter_list[[i]] <- p_scatter
  
  # --- 漏斗图 ---
  p_funnel <- mr_funnel_plot(singlesnp_res)[[1]] +
    xlab(paste("Effect of", pair$exp, "on", pair$out)) +
    ylab("Precision (1/SE)") +
    ggtitle(direction) +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 8),
      axis.text = element_text(size = 7),
      legend.position = "none"
    )
  funnel_list[[i]] <- p_funnel
  
  # --- Leave-one-out 图 ---
  if (n_snp >= 3) {
    loo_res <- mr_leaveoneout(dat_i)
    p_loo <- mr_leaveoneout_plot(loo_res)[[1]] +
      xlab(paste("Effect of", pair$exp, "on", pair$out)) +
      ggtitle(direction) +
      theme(
        plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
        axis.title.x = element_text(size = 10),
        axis.text.y = element_text(size = 7)   # SNP 名称字体
      )
  } else {
    p_loo <- ggplot() +
      annotate("text", x = 0.5, y = 0.5,
               label = paste0(direction, "\nSNPs < 3, not applicable"),
               size = 5, hjust = 0.5) +
      ggtitle(direction) +
      theme_void() +
      theme(plot.title = element_text(size = 11, face = "bold", hjust = 0.5))
  }
  loo_list[[i]] <- p_loo
  loo_nsnps[i] <- n_snp
}

# 2. 从任意一个散点图/漏斗图中提取公共图例
# 重新生成一个带图例的散点图用于提取
mr_res_tmp <- mr(subset(mr_pairs[[1]]$dat, mr_keep == TRUE))
p_legend_src <- mr_scatter_plot(mr_res_tmp, subset(mr_pairs[[1]]$dat, mr_keep == TRUE))[[1]] +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 9))
shared_legend_scatter <- cowplot::get_legend(p_legend_src)

singlesnp_tmp <- mr_singlesnp(subset(mr_pairs[[1]]$dat, mr_keep == TRUE))
p_funnel_legend_src <- mr_funnel_plot(singlesnp_tmp)[[1]] +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 9))
shared_legend_funnel <- cowplot::get_legend(p_funnel_legend_src)

# 3. Supplementary Figure 1: 散点图 (2×4)
message("正在合并散点图...")

p_scatter_grid <- (
  scatter_list[[1]] + scatter_list[[2]] + scatter_list[[3]] + scatter_list[[4]] +
    scatter_list[[5]] + scatter_list[[6]] + scatter_list[[7]] + scatter_list[[8]]
) + plot_layout(ncol = 4, nrow = 2)

# 加公共图例
p_scatter_final <- p_scatter_grid / wrap_elements(shared_legend_scatter) +
  plot_layout(heights = c(1, 0.06)) +
  plot_annotation(
    title = "Supplementary Figure 1. Scatter plots for bidirectional MR analyses",
    theme = theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5))
  )

ggsave("Supplementary_Figures/SFig1_scatter_plots.pdf",
       p_scatter_final, width = 16, height = 9, dpi = 300)
message("✅ 散点图已保存")

# 4. Supplementary Figure 2: 漏斗图 (2×4)
message("正在合并漏斗图...")

p_funnel_grid <- (
  funnel_list[[1]] + funnel_list[[2]] + funnel_list[[3]] + funnel_list[[4]] +
    funnel_list[[5]] + funnel_list[[6]] + funnel_list[[7]] + funnel_list[[8]]
) + plot_layout(ncol = 4, nrow = 2)

p_funnel_final <- p_funnel_grid / wrap_elements(shared_legend_funnel) +
  plot_layout(heights = c(1, 0.06)) +
  plot_annotation(
    title = "Supplementary Figure 2. Funnel plots for bidirectional MR analyses",
    theme = theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5))
  )

ggsave("Supplementary_Figures/SFig2_funnel_plots.pdf",
       p_funnel_final, width = 16, height = 9, dpi = 300)
message("✅ 漏斗图已保存")

# 5. Supplementary Figure 3: Leave-one-out 图
message("正在保存 Leave-one-out 图...")

# --- A: SS↔Urate 两张横排一页 ---
p_loo_pair <- loo_list[[1]] + loo_list[[2]] +
  plot_layout(ncol = 2) +
  plot_annotation(
    title = "Supplementary Figure 3. Leave−one−out plots for bidirectional MR analyses",
    theme = theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5))
  )

ggsave("Supplementary_Figures/SFig3a_LOO_ShortSleep_Urate.pdf",
       p_loo_pair, width = 14, height = 8, dpi = 300)
message("✅ SS↔Urate LOO 已保存")

# --- B: 其余 6 个，每个单独一页，动态高度 ---
for (idx in c(3, 4, 5, 6, 7, 8)) {
  pair <- mr_pairs[[idx]]
  direction <- paste0(pair$exp, "_to_", pair$out)
  n_snp <- loo_nsnps[idx]
  
  fig_h <- max(6, n_snp * 0.25)
  fig_w <- max(7, n_snp * 0.08 + 5)  # 宽度也微调
  
  ggsave(
    filename = paste0("Supplementary_Figures/SFig3_LOO_", gsub(" ", "_", direction), ".pdf"),
    plot = loo_list[[idx]],
    width = fig_w,
    height = fig_h,
    dpi = 300
  )
  message(sprintf("  保存: %s (n=%d, %.1f × %.1f in)", direction, n_snp, fig_w, fig_h))
}

message("✅ 全部 Leave-one-out 图已保存")

#### 整理保存结果 ####
## Short sleep暴露, Urate 结局(连续变量)
final_res_1_CI <- final_res_1 %>%
  mutate(
    # 计算 beta的 95% 置信区间
    CI_lower = Beta - 1.96 * SE,
    CI_upper = Beta + 1.96 * SE,
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", Beta, CI_lower, CI_upper)
  )

## chronotype暴露, Urate 结局(连续变量)
final_res_3_CI <- final_res_3 %>%
  mutate(
    # 计算 beta的 95% 置信区间
    CI_lower = Beta - 1.96 * SE,
    CI_upper = Beta + 1.96 * SE,
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", Beta, CI_lower, CI_upper)
  )

## Urate暴露, Short sleep结局 (0-1变量)：计算OR
# per 10 mg/dL increment of urate level
scale_factor <- 10
final_res_2_OR <- final_res_2 %>%
  mutate(
    # 计算 OR 及其 95% 置信区间
    Beta_10 = Beta * scale_factor,
    SE_10 = SE * scale_factor,
    OR = exp(Beta_10),
    CI_lower = exp(Beta_10 - 1.96 * SE_10),
    CI_upper = exp(Beta_10 + 1.96 * SE_10),
    
    # 进阶排版：直接生成可以直接放进论文表格的格式 (如 "1.25 (1.10-1.42)")
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", OR, CI_lower, CI_upper)
  )

# 查看转化后的完美数据
print(final_res_2_OR)

## Urate暴露, Chronotype结局 (连续变量)
# per 10 mg/dL increment of urate level
scale_factor <- 10
final_res_4_CI <- final_res_4 %>%
  mutate(
    # 计算 OR 及其 95% 置信区间
    Beta_10 = Beta * scale_factor,
    SE_10 = SE * scale_factor,
    CI_lower = Beta_10 - 1.96 * SE_10,
    CI_upper = Beta_10 + 1.96 * SE_10,
    
    # 进阶排版：直接生成可以直接放进论文表格的格式 (如 "1.25 (1.10-1.42)")
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", Beta_10, CI_lower, CI_upper)
  )

# 查看转化后的完美数据
print(final_res_4_CI)

## Short sleep暴露, BMI 结局(连续变量)
final_res_5_CI <- final_res_5 %>%
  mutate(
    # 计算 beta的 95% 置信区间
    CI_lower = Beta - 1.96 * SE,
    CI_upper = Beta + 1.96 * SE,
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", Beta, CI_lower, CI_upper)
  )
print(final_res_5_CI)

## BMI暴露, Short sleep结局 (0-1变量)：计算OR
# per 1 kg/m2 increment of BMI
final_res_6_OR <- final_res_6 %>%
  mutate(
    # 计算 OR 及其 95% 置信区间
    OR = exp(Beta),
    CI_lower = exp(Beta - 1.96 * SE),
    CI_upper = exp(Beta + 1.96 * SE),
    
    # 进阶排版：直接生成可以直接放进论文表格的格式 (如 "1.25 (1.10-1.42)")
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", OR, CI_lower, CI_upper)
  )

# 查看转化后的完美数据
print(final_res_6_OR)

## Short sleep暴露, eGFR 结局(连续变量)
final_res_7_CI <- final_res_7 %>%
  mutate(
    # 计算 beta的 95% 置信区间
    CI_lower = Beta - 1.96 * SE,
    CI_upper = Beta + 1.96 * SE,
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", Beta, CI_lower, CI_upper)
  )
print(final_res_7_CI)

## eGFR暴露, Short sleep结局 (0-1变量)：计算OR
# per 1 unit increment of eGFR
final_res_8_OR <- final_res_8 %>%
  mutate(
    # 计算 OR 及其 95% 置信区间
    OR = exp(Beta),
    CI_lower = exp(Beta - 1.96 * SE),
    CI_upper = exp(Beta + 1.96 * SE),
    
    # 进阶排版：直接生成可以直接放进论文表格的格式 (如 "1.25 (1.10-1.42)")
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", OR, CI_lower, CI_upper)
  )

# 查看转化后的完美数据
print(final_res_8_OR)

## Shortlong sleep暴露, Urate 结局(连续变量)
final_res_1b_CI <- final_res_1b %>%
  mutate(
    # 计算 beta的 95% 置信区间
    CI_lower = Beta - 1.96 * SE,
    CI_upper = Beta + 1.96 * SE,
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", Beta, CI_lower, CI_upper)
  )

## Urate暴露, Long sleep结局 (0-1变量)：计算OR
# per 10 mg/dL increment of urate level
scale_factor <- 10
final_res_2b_OR <- final_res_2b %>%
  mutate(
    # 计算 OR 及其 95% 置信区间
    Beta_10 = Beta * scale_factor,
    SE_10 = SE * scale_factor,
    OR = exp(Beta_10),
    CI_lower = exp(Beta_10 - 1.96 * SE_10),
    CI_upper = exp(Beta_10 + 1.96 * SE_10),
    
    # 进阶排版：直接生成可以直接放进论文表格的格式 (如 "1.25 (1.10-1.42)")
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", OR, CI_lower, CI_upper)
  )

## Accel sleep duration暴露, Urate 结局(连续变量)
final_res_9_CI <- final_res_9 %>%
  mutate(
    # 计算 beta的 95% 置信区间
    CI_lower = Beta - 1.96 * SE,
    CI_upper = Beta + 1.96 * SE,
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", Beta, CI_lower, CI_upper)
  )

#### leave-many-out analysis: chronotype to urate
final_res_3_lma_CI <- final_res_3_lma %>%
  mutate(
    # 计算 beta的 95% 置信区间
    CI_lower = Beta - 1.96 * SE,
    CI_upper = Beta + 1.96 * SE,
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", Beta, CI_lower, CI_upper)
  )

write.csv(final_res_3_lma_CI, "Chronotype_to_Urate_MR_Results_LMO.csv", row.names = FALSE)

write.csv(final_res_1_CI, "ShortSleep_to_Urate_MR_Results.csv", row.names = FALSE)
write.csv(final_res_2_OR, "Urate_to_ShortSleep_MR_Results.csv", row.names = FALSE)
write.csv(final_res_3_CI, "Chronotype_to_Urate_MR_Results.csv", row.names = FALSE)
write.csv(final_res_4_CI, "Urate_to_Chronotype_MR_Results.csv", row.names = FALSE)

write.csv(final_res_5_CI, "ShortSleep_to_BMI_MR_Results.csv", row.names = FALSE)
write.csv(final_res_6_OR, "BMI_to_ShortSleep_MR_Results.csv", row.names = FALSE)
write.csv(final_res_7_CI, "ShortSleep_to_eGFR_MR_Results.csv", row.names = FALSE)
write.csv(final_res_8_OR, "eGFR_to_ShortSleep_MR_Results.csv", row.names = FALSE)
write.csv(final_res_9_CI, "AccelDur_to_Urate_MR_Results.csv", row.names = FALSE)

write.csv(final_res_1b_CI, "LongSleep_to_Urate_MR_Results.csv", row.names = FALSE)
write.csv(final_res_2b_OR, "Urate_to_LongSleep_MR_Results.csv", row.names = FALSE)

# ===== 4. CAUSE MR analysis =====
#devtools::install_github("jean997/cause")

library(cause)
library(dplyr)
library(ieugwasr)

# 定义核心函数: run_cause_pipeline
run_cause_pipeline <- function(exp_dat, out_dat, exp_name, out_name, pval_thresh = 1e-5, r2_thresh = 0.01) {
  
  message(sprintf("\n>>> 🚀 开始 CAUSE MR 分析: %s to %s <<<", exp_name, out_name))
  
  # Step 1: 数据合并与等位基因对齐
  message(">>> Step 1: 正在合并全基因组数据并对齐等位基因...")
  cause_dat <- gwas_merge(
    X1 = exp_dat, X2 = out_dat,
    snp_name_cols = c("SNP", "SNP"),
    beta_hat_cols = c("BETA", "BETA"),
    se_cols       = c("SE", "SE"),
    A1_cols       = c("A1", "A1"),
    A2_cols       = c("A2", "A2"),
    pval_cols     = c("P", "P")
  )
  
  # Step 2: 估算背景多效性参数
  message(">>> Step 2: 正在计算讨厌参数 (Nuisance Parameters)...")
  set.seed(100)
  # 增加安全机制：防止输入的 GWAS SNP 总数不足 100 万时抽样报错
  sample_size <- min(1000000, nrow(cause_dat))
  varlist <- sample(cause_dat$snp, size = sample_size, replace = FALSE)
  params <- est_cause_params(cause_dat, variants = varlist)
  
  # Step 3: 本地预过滤与 LD Pruning
  message(sprintf(">>> Step 3: 正在进行本地预过滤与 LD Pruning (P < %s)...", pval_thresh))
  cause_dat_clump <- cause_dat %>%
    rename(rsid = snp, pval = p1) %>%
    filter(pval < pval_thresh) %>%
    ieugwasr::ld_clump(
      dat = .,
      clump_r2 = r2_thresh,
      clump_p = pval_thresh,
      plink_bin = genetics.binaRies::get_plink_binary(), 
      pop = "EUR"
    )
  
  # 提取纯净的 SNP 列表赋值给 top_vars
  top_vars <- cause_dat_clump$rsid
  snps_n <- length(top_vars)
  message(sprintf("✅ 提取到 %d 个 LD 独立的顶端 SNPs 用于 CAUSE 核心推断。", snps_n))
  
  if(snps_n < 5) {
    warning("⚠️ 警告: 有效的独立 SNPs 数量极少，模型可能无法稳定收敛。")
  }
  
  # Step 4: 运行 CAUSE 核心模型
  message(">>> Step 4: 正在拟合 CAUSE 核心模型...")
  res <- cause(X = cause_dat, variants = top_vars, param_ests = params)
  
  # Step 5: 提取结果并保存为 Data Frame
  message(">>> Step 5: 正在提取检验统计量与后验分布...")
  
  # 提取 summary 对象
  sum_res <- summary(res, ci_size = 0.95)
  
  # 提取 P 值 (直接从 elpd 中提取基于正态分布的 P 值，这是最底层的硬核提取方式)
  # 索引 3 是 sharing 与 causal 模型的比较结果
  p_val <- pnorm(res$elpd$z[3]) 
  
  # 提取 Causal 模型中的 gamma (因果效应) 及其 95% CrI
  # sum_res$quants[[2]] 对应因果模型的后验分布矩阵
  gamma_median <- sum_res$quants[[2]][1, "gamma"] 
  gamma_lower  <- sum_res$quants[[2]][2, "gamma"] 
  gamma_upper  <- sum_res$quants[[2]][3, "gamma"]
  
  # 组装出版级 Data Frame
  res_df <- data.frame(
    Direction = paste(exp_name, "to", out_name),
    Method = "CAUSE",
    No_of_SNPs = snps_n,
    Estimate_Gamma = round(gamma_median, 4),
    CrI_95_Lower = round(gamma_lower, 4),
    CrI_95_Upper = round(gamma_upper, 4),
    P_value = signif(p_val, 3),
    stringsAsFactors = FALSE
  )
  
  message("✅ 分析完美结束！")
  
  # 🌟 进阶设计：返回一个包含 "表格" 和 "原始模型对象" 的列表
  # 这样既能收集表格数据，又能保留原始对象用来画 plot(res)
  return(list(
    Table = res_df,
    Raw_Model = res
  ))
}

## 导入GWAS summary data
shortsum_dat <- fread("shortsleep_full_gwas.txt")
shortsum_dat <- as.data.frame(shortsum_dat)

bmisum_dat <- fread("bmi_full_gwas.txt")
bmisum_dat <- as.data.frame(bmisum_dat)

egfrsum_dat <- fread("egfr_full_gwas.txt")
egfrsum_dat <- as.data.frame(egfrsum_dat)

uratesum_dat <- fread("urate_full_gwas.txt")
uratesum_dat <- as.data.frame(uratesum_dat)
# 调用函数
## (1) short sleep to urate
cause_res_forward <- run_cause_pipeline(
  exp_dat = shortsum_dat, 
  out_dat = uratesum_dat, 
  exp_name = "Short Sleep", 
  out_name = "Urate"
)

# 查看提取好的数据框 (直接可以 rbind 到您的总表里)
print(cause_res_forward$Table)

# 打印图像检查
plot(cause_res_forward$Raw_Model)

##(2) urate to short sleep
cause_res_reverse <- run_cause_pipeline(
  exp_dat = uratesum_dat, 
  out_dat = shortsum_dat, 
  exp_name = "Urate", 
  out_name = "Short Sleep",
)

# 查看提取好的数据框 (直接可以 rbind 到您的总表里)
print(cause_res_reverse$Table)

# 打印图像检查
plot(cause_res_reverse$Raw_Model)

## (1b) long sleep to urate
cause_res_forward_long <- run_cause_pipeline(
  exp_dat = longsum_dat, 
  out_dat = uratesum_dat, 
  exp_name = "Long Sleep", 
  out_name = "Urate"
)

##(2) urate to long sleep
cause_res_reverse_long <- run_cause_pipeline(
  exp_dat = uratesum_dat, 
  out_dat = longsum_dat, 
  exp_name = "Urate", 
  out_name = "Long Sleep",
)

## (3) chronotype to urate
cause_res_forward_chro <- run_cause_pipeline(
  exp_dat = chronotype_dat, 
  out_dat = uratesum_dat, 
  exp_name = "Chronotype", 
  out_name = "Urate"
)

# 查看提取好的数据框 (直接可以 rbind 到您的总表里)
print(cause_res_forward_chro$Table)

# 打印图像检查
plot(cause_res_forward_chro$Raw_Model)

## (4) urate to chronotype
cause_res_reverse_chro <- run_cause_pipeline(
  exp_dat = uratesum_dat, 
  out_dat = chronotype_dat, 
  exp_name = "Urate", 
  out_name = "Chronotype"
)

# 查看提取好的数据框 (直接可以 rbind 到您的总表里)
print(cause_res_reverse_chro$Table)

# 打印图像检查
plot(cause_res_reverse_chro$Raw_Model)

## (5) Short sleep to BMI
cause_res_short_bmi <- run_cause_pipeline(
  exp_dat = shortsum_dat, 
  out_dat = bmisum_dat, 
  exp_name = "Short Sleep", 
  out_name = "BMI"
)

# 查看提取好的数据框 (直接可以 rbind 到您的总表里)
print(cause_res_short_bmi$Table)

# 打印图像检查
plot(cause_res_short_bmi$Raw_Model)

## (6) BMI to Short sleep
cause_res_bmi_short <- run_cause_pipeline(
  exp_dat = bmisum_dat, 
  out_dat = shortsum_dat, 
  exp_name = "BMI", 
  out_name = "Short Sleep"
)

# 查看提取好的数据框 (直接可以 rbind 到您的总表里)
print(cause_res_bmi_short$Table)

# 打印图像检查
plot(cause_res_bmi_short$Raw_Model)

## (7) Short sleep to eGFR
cause_res_short_egfr <- run_cause_pipeline(
  exp_dat = shortsum_dat, 
  out_dat = egfrsum_dat, 
  exp_name = "Short Sleep", 
  out_name = "eGFR"
)

# 查看提取好的数据框 (直接可以 rbind 到您的总表里)
print(cause_res_short_egfr$Table)

# 打印图像检查
plot(cause_res_short_egfr$Raw_Model)

## (8) eGFR to Short sleep
cause_res_egfr_short <- run_cause_pipeline(
  exp_dat = egfrsum_dat, 
  out_dat = shortsum_dat, 
  exp_name = "eGFR", 
  out_name = "Short Sleep"
)

# 查看提取好的数据框 (直接可以 rbind 到您的总表里)
print(cause_res_egfr_short$Table)

# 打印图像检查
plot(cause_res_egfr_short$Raw_Model)

t_short_for <- cause_res_forward$Table
t_short_rev <- cause_res_reverse$Table

t_long_for <- cause_res_forward_long$Table
t_long_rev <- cause_res_reverse_long$Table

t_chro_for <- cause_res_forward_chro$Table
t_chro_rev <- cause_res_reverse_chro$Table

t_short_bmi <- cause_res_short_bmi$Table
t_bmi_short <- cause_res_bmi_short$Table

t_short_egfr <- cause_res_short_egfr$Table
t_egfr_short <- cause_res_egfr_short$Table

table_CAUSE_MR <- rbind(t_short_for, t_short_rev, t_chro_for, t_chro_rev)
table_CAUSE_MR_cov <- rbind(t_short_bmi, t_bmi_short, t_short_egfr, t_egfr_short)

table_CAUSE_MR_long <- rbind(t_long_for,t_long_rev)

write.csv(table_CAUSE_MR, "D:/work/BTH_cohort/sleep_urate_project/results/table_CAUSE_MR.csv", row.names = FALSE)
write.csv(table_CAUSE_MR_cov, "D:/work/BTH_cohort/sleep_urate_project/results/table_CAUSE_MR_COV.csv", row.names = FALSE)
write.csv(table_CAUSE_MR_long, "D:/work/BTH_cohort/sleep_urate_project/results/table_CAUSE_MR_Long.csv", row.names = FALSE)

# ===== 5. Forest Plot =====
## 准备数据
## 导入常规MR分析结果
final_res_1_CI <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/ShortSleep_to_Urate_MR_Results.csv")
final_res_2_OR <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/Urate_to_ShortSleep_MR_Results.csv")
final_res_3_CI <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/Chronotype_to_Urate_MR_Results.csv")
final_res_4_CI <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/Urate_to_Chronotype_MR_Results.csv")

final_res_5_CI <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/ShortSleep_to_BMI_MR_Results.csv")
final_res_6_OR <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/BMI_to_ShortSleep_MR_Results.csv")
final_res_7_CI <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/ShortSleep_to_eGFR_MR_Results.csv")
final_res_8_OR <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/eGFR_to_ShortSleep_MR_Results.csv")

final_res_1b_CI <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/LongSleep_to_Urate_MR_Results.csv")
final_res_2b_OR <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/Urate_to_LongSleep_MR_Results.csv")

## 导入CAUSE 结果
table_CAUSE_MR <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/table_CAUSE_MR.csv")
table_CAUSE_MR_cov <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/table_CAUSE_MR_COV.csv")

table_CAUSE_MR <- bind_rows(table_CAUSE_MR, table_CAUSE_MR_cov)
# 查看数据的前几行，确认是否成功导入
head(table_CAUSE_MR)

# ===== 5.1 Short sleep to urate =====
## 传统方法结果
df_fp_short_urate_a <- final_res_1_CI %>%
  select(Direction, Method, nsnp, Beta, CI_lower, CI_upper, CI_formatted, P_value)

## CAUSE 结果
df_fp_short_urate_b <- table_CAUSE_MR %>%
  filter(Direction == "Short Sleep to Urate") %>%
  # 重命名列名以对齐之前的 MR 数据集
  rename(
    nsnp = No_of_SNPs,
    Beta = Estimate_Gamma,
    CI_lower = CrI_95_Lower,
    CI_upper = CrI_95_Upper
  ) %>%
  # 构建用于森林图显示的文本列
  mutate(
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", Beta, CI_lower, CI_upper)
  ) %>%
  # 保留核心对齐列
  select(Direction, Method, nsnp, Beta, CI_lower, CI_upper, CI_formatted, P_value)

# 纵向合并
df_fp_short_urate <- bind_rows(df_fp_short_urate_a, df_fp_short_urate_b) %>%
  filter(Method != "Simple mode") %>%
  mutate(
    P_show = case_when(
      P_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", P_value)
    )
  )

print(df_fp_short_urate)

# ===== 5.2 urate to Short sleep =====
df_fp_urate_short_a <- final_res_2_OR %>%
  select(Direction, Method, nsnp, OR, CI_lower, CI_upper, CI_formatted, P_value)

scale_factor <- 10
df_fp_urate_short_b <- table_CAUSE_MR %>%
  filter(Direction == "Urate to Short Sleep") %>%
  # 重命名列名以对齐之前的 MR 数据集
  rename(
    nsnp = No_of_SNPs,
  ) %>%
  # 构建用于森林图显示的文本列
  mutate(
    # per 10 mg/dL increase
    OR = exp(Estimate_Gamma * scale_factor),
    CI_lower = exp(CrI_95_Lower * scale_factor),
    CI_upper = exp(CrI_95_Upper * scale_factor),
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", OR, CI_lower, CI_upper)
  ) %>%
  # 保留核心对齐列
  select(Direction, Method, nsnp, OR, CI_lower, CI_upper, CI_formatted, P_value)

# 纵向合并
df_fp_urate_short <- bind_rows(df_fp_urate_short_a, df_fp_urate_short_b) %>%
  filter(Method != "Simple mode") %>%
  mutate(
    P_show = case_when(
      P_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", P_value)
    )
  )

print(df_fp_urate_short)

# ===== 5.3 chronotype to urate =====
## 传统方法结果
df_fp_chro_urate_a <- final_res_3_CI %>%
  select(Direction, Method, nsnp, Beta, CI_lower, CI_upper, CI_formatted, P_value)

## CAUSE 结果
df_fp_chro_urate_b <- table_CAUSE_MR %>%
  filter(Direction == "Chronotype to Urate") %>%
  # 重命名列名以对齐之前的 MR 数据集
  rename(
    nsnp = No_of_SNPs,
    Beta = Estimate_Gamma,
    CI_lower = CrI_95_Lower,
    CI_upper = CrI_95_Upper
  ) %>%
  # 构建用于森林图显示的文本列
  mutate(
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", Beta, CI_lower, CI_upper)
  ) %>%
  # 保留核心对齐列
  select(Direction, Method, nsnp, Beta, CI_lower, CI_upper, CI_formatted, P_value)

# 纵向合并
df_fp_chro_urate <- bind_rows(df_fp_chro_urate_a, df_fp_chro_urate_b) %>%
  filter(Method != "Simple mode") %>%
  mutate(
    P_show = case_when(
      P_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", P_value)
    )
  )

print(df_fp_chro_urate)

# ===== 5.4 urate to chronotype =====
df_fp_urate_chro_a <- final_res_4_CI %>%
  select(Direction, Method, nsnp, Beta, CI_lower, CI_upper, CI_formatted, P_value)

df_fp_urate_chro_b <- table_CAUSE_MR %>%
  filter(Direction == "Urate to Chronotype") %>%
  mutate(
    # per 10 mg/dL increase
    Beta_10 = Estimate_Gamma * scale_factor,
    CI_lower = CrI_95_Lower * scale_factor,
    CI_upper = CrI_95_Upper * scale_factor,
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", Beta_10, CI_lower, CI_upper)
  ) %>%
  # 保留核心对齐列
  select(Direction, Method, No_of_SNPs, Beta_10, CI_lower, CI_upper, CI_formatted, P_value)%>%
  # 重命名列名以对齐之前的 MR 数据集
  rename(
    nsnp = No_of_SNPs,
    Beta = Beta_10
  )

# 纵向合并
df_fp_urate_chro <- bind_rows(df_fp_urate_chro_a, df_fp_urate_chro_b) %>%
  filter(Method != "Simple mode") %>%
  mutate(
    P_show = case_when(
      P_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", P_value)
    )
  )

print(df_fp_urate_chro)

# ===== 5.5 Short sleep to BMI =====
## 传统方法结果
df_fp_short_bmi_a <- final_res_5_CI %>%
  select(Direction, Method, nsnp, Beta, CI_lower, CI_upper, CI_formatted, P_value)

## CAUSE 结果
df_fp_short_bmi_b <- table_CAUSE_MR %>%
  filter(Direction == "Short Sleep to BMI") %>%
  # 重命名列名以对齐之前的 MR 数据集
  rename(
    nsnp = No_of_SNPs,
    Beta = Estimate_Gamma,
    CI_lower = CrI_95_Lower,
    CI_upper = CrI_95_Upper
  ) %>%
  # 构建用于森林图显示的文本列
  mutate(
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", Beta, CI_lower, CI_upper)
  ) %>%
  # 保留核心对齐列
  select(Direction, Method, nsnp, Beta, CI_lower, CI_upper, CI_formatted, P_value)

# 纵向合并
df_fp_short_bmi <- bind_rows(df_fp_short_bmi_a, df_fp_short_bmi_b) %>%
  filter(Method != "Simple mode") %>%
  mutate(
    P_show = case_when(
      P_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", P_value)
    )
  )

print(df_fp_short_bmi)

# ===== 5.6 BMI to Short sleep =====
df_fp_bmi_short_a <- final_res_6_OR %>%
  select(Direction, Method, nsnp, OR, CI_lower, CI_upper, CI_formatted, P_value)

df_fp_bmi_short_b <- table_CAUSE_MR %>%
  filter(Direction == "BMI to Short Sleep") %>%
  # 重命名列名以对齐之前的 MR 数据集
  rename(
    nsnp = No_of_SNPs,
  ) %>%
  # 构建用于森林图显示的文本列
  mutate(
    # per 1 kg/m2 increase
    OR = exp(Estimate_Gamma),
    CI_lower = exp(CrI_95_Lower),
    CI_upper = exp(CrI_95_Upper),
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", OR, CI_lower, CI_upper)
  ) %>%
  # 保留核心对齐列
  select(Direction, Method, nsnp, OR, CI_lower, CI_upper, CI_formatted, P_value)

# 纵向合并
df_fp_bmi_short <- bind_rows(df_fp_bmi_short_a, df_fp_bmi_short_b) %>%
  filter(Method != "Simple mode") %>%
  mutate(
    P_show = case_when(
      P_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", P_value)
    )
  )

print(df_fp_bmi_short)

# ===== 5.7 Short sleep to eGFR =====
## 传统方法结果
df_fp_short_egfr_a <- final_res_7_CI %>%
  select(Direction, Method, nsnp, Beta, CI_lower, CI_upper, CI_formatted, P_value)

## CAUSE 结果
df_fp_short_egfr_b <- table_CAUSE_MR %>%
  filter(Direction == "Short Sleep to eGFR") %>%
  # 重命名列名以对齐之前的 MR 数据集
  rename(
    nsnp = No_of_SNPs,
    Beta = Estimate_Gamma,
    CI_lower = CrI_95_Lower,
    CI_upper = CrI_95_Upper
  ) %>%
  # 构建用于森林图显示的文本列
  mutate(
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", Beta, CI_lower, CI_upper)
  ) %>%
  # 保留核心对齐列
  select(Direction, Method, nsnp, Beta, CI_lower, CI_upper, CI_formatted, P_value)

# 纵向合并
df_fp_short_egfr <- bind_rows(df_fp_short_egfr_a, df_fp_short_egfr_b) %>%
  filter(Method != "Simple mode") %>%
  mutate(
    P_show = case_when(
      P_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", P_value)
    )
  )

print(df_fp_short_egfr)

# ===== 5.8 eGFR to Short sleep =====
df_fp_egfr_short_a <- final_res_8_OR %>%
  select(Direction, Method, nsnp, OR, CI_lower, CI_upper, CI_formatted, P_value)

df_fp_egfr_short_b <- table_CAUSE_MR %>%
  filter(Direction == "eGFR to Short Sleep") %>%
  # 重命名列名以对齐之前的 MR 数据集
  rename(
    nsnp = No_of_SNPs,
  ) %>%
  # 构建用于森林图显示的文本列
  mutate(
    # per 1 unit increase
    OR = exp(Estimate_Gamma),
    CI_lower = exp(CrI_95_Lower),
    CI_upper = exp(CrI_95_Upper),
    CI_formatted = sprintf("%.2f (%.2f, %.2f)", OR, CI_lower, CI_upper)
  ) %>%
  # 保留核心对齐列
  select(Direction, Method, nsnp, OR, CI_lower, CI_upper, CI_formatted, P_value)

# 纵向合并
df_fp_egfr_short <- bind_rows(df_fp_egfr_short_a, df_fp_egfr_short_b) %>%
  filter(Method != "Simple mode") %>%
  mutate(
    P_show = case_when(
      P_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", P_value)
    )
  )

print(df_fp_egfr_short)

## 绘制森林图
library(grDevices)
# 定义森林图函数
# params: 
#   dat: 数据集
#   plot_title: 图片标题 (默认空)
#   x_label: 横坐标标签 (默认 Beta)
#   x_ticks: 刻度截断点向量 (如 c(-0.5, 0, 0.5, 1))
#   clip_range: 刻度范围
#   zero_line: 无效线位置 (Beta设0, OR设1)
# 修改后的函数，增加了 clip 参数
library(forestplot)
library(dplyr)
library(grid)
header_nsnp <- expression(italic(N)[SNP])

draw_mr_forest <- function(dat, 
                           plot_title = "", 
                           x_label = NULL,      
                           x_ticks = NULL, 
                           clip_range = NULL,   
                           zero_line = NULL,
                           show_method = TRUE) {  
  
  # --- 1. 智能化识别 Beta 还是 OR ---
  is_or <- "OR" %in% colnames(dat)
  
  if (is_or) {
    final_mean <- dat$OR
    final_label <- ifelse(is.null(x_label), "Effect Size (OR)", x_label)
    final_zero  <- ifelse(is.null(zero_line), 1, zero_line)
    col_header  <- "OR (95% CI)"
    final_clip  <- if(is.null(clip_range)) c(0.1, 5) else clip_range
  } else {
    final_mean <- dat$Beta
    final_label <- ifelse(is.null(x_label), "Effect Size (Beta)", x_label)
    final_zero  <- ifelse(is.null(zero_line), 0, zero_line)
    col_header  <- "Beta (95% CI)"
    final_clip  <- if(is.null(clip_range)) c(-2, 2) else clip_range
  }
  
  # --- 2. 预处理数据 ---
  dat_plot <- dat %>%
    mutate(
      P_show = case_when(
        P_value < 0.001 ~ "<0.001",
        TRUE ~ sprintf("%.3f", P_value)
      )
    )
  
  # --- 3. 构建文本矩阵 (revised_version：确保数学表达式正确解析) ---
  
  # 🌟 关键修改：直接定义 NSNP 的表达式
  header_nsnp <- expression(italic(N)[SNP])
  
  # 构建每一列
  col_method <- c("MR Method", dat_plot$Method)
  
  # 重点：这里需要把列表合并，确保第一行是 expression
  col_nsnp   <- list(header_nsnp) 
  for(i in 1:nrow(dat_plot)) col_nsnp[[i+1]] <- as.character(dat_plot$nsnp[i])
  
  col_est    <- c(col_header, dat_plot$CI_formatted)
  col_p      <- c("P value", dat_plot$P_show)
  
  # 重新组合 tabletext
  if (show_method) {
    tabletext <- list(col_method, col_nsnp, col_est, col_p)
  } else {
    tabletext <- list(col_nsnp, col_est, col_p)
  }
  
  # --- 4. 提取数值向量 ---
  plot_mean  <- c(NA, final_mean)
  plot_lower <- c(NA, dat_plot$CI_lower)
  plot_upper <- c(NA, dat_plot$CI_upper)
  
  # --- 5. 绘图核心 (实现修改 1, 3, 4) ---
  forestplot(
    labeltext = tabletext,
    mean = plot_mean,
    lower = plot_lower,
    upper = plot_upper,
    title = plot_title,
    xticks = x_ticks,
    clip = final_clip,
    is.summary = c(TRUE, rep(FALSE, nrow(dat_plot))),
    zero = final_zero,
    
    # 图形参数调整
    boxsize = 0.15,             # 略微缩小方块
    lineheight = unit(6, "mm"), # 🌟 修改 1: 缩小行高（间接缩小字体感官）
    colgap = unit(3, "mm"),     # 🌟 修改 3: 缩小列间距 (原为6mm)
    graphwidth = unit(40, "mm"),# 🌟 修改 4: 给森林图那一列留够足够的空间 (可根据需要调整数值)
    
    shapes_gp = fpShapesGp(
      zero = gpar(lty = 2, lwd = 1.2, col = "gray50"),
      box = gpar(fill = "#1874CD", col = "#1874CD"),
      lines = gpar(lwd = 1.2, col = "#1874CD")
    ),
    
    # 🌟 修改 1: 整体缩小字体
    txt_gp = fpTxtGp(
      label = gpar(cex = 0.6),   # 表格文字大小 (原默认为1.0左右)
      ticks = gpar(cex = 0.5),   # 坐标轴刻度大小
      xlab  = gpar(cex = 0.6),   # 坐标轴标签大小
      title = gpar(cex = 0.8, fontface = "bold") # 标题大小
    ),
    xlab = final_label
  )
}

# (1) short sleep to urate
fp_short_urate <-
draw_mr_forest(df_fp_short_urate, 
               plot_title = "Short Sleep to Urate Levels",
               x_ticks = c(-2, -1, 0, 1, 2, 3),
               clip_range = c(-2, 3),
               show_method = TRUE)

fp_short_urate

# (2) urate to short sleep
fp_urate_short <-
  draw_mr_forest(df_fp_urate_short, 
                 plot_title = "Urate Levels to Short Sleep",
                 x_ticks = c(0.95, 1, 1.05, 1.10, 1.15),
                 clip_range = c(0.95, 1.15),
                 show_method = FALSE)

fp_urate_short

# (3) chronotype to urate
fp_chro_urate <-
  draw_mr_forest(df_fp_chro_urate, 
                 plot_title = "Chronotype to Urate Levels",
                 x_ticks = c(-0.3, -0.15, 0, 0.15, 0.3),
                 clip_range = c(-0.3, 0.3),,
                 show_method = TRUE)

fp_chro_urate

# (4) urate to chronotype
fp_urate_chro <-
  draw_mr_forest(df_fp_urate_chro, 
                 plot_title = "Urate Levels* to Chronotype",
                 x_ticks = c(-0.3, -0.15, 0, 0.15, 0.3),
                 clip_range = c(-0.3, 0.3),
                 show_method = FALSE)

fp_urate_chro

## 合并
# 加载必要的包
library(grid)
library(gridExtra)
library(cowplot)
library(ggplotify) # 用于将 grid 图形转换为 ggplot 对象以便合并

# 1. 强制捕捉 (Grab) 已经画好的图形
# 我们通过重新执行绘图指令并立即抓取其输出来创建真正的 grob 对象
message(">>> 正在捕捉 p1...")
p1_grob <- grid.grabExpr(print(fp_short_urate))

message(">>> 正在捕捉 p2...")
p2_grob <- grid.grabExpr(print(fp_urate_short))

message(">>> 正在捕捉 p3...")
p3_grob <- grid.grabExpr(print(fp_chro_urate))

message(">>> 正在捕捉 p4...")
p4_grob <- grid.grabExpr(print(fp_urate_chro))

# 2. 将抓取到的对象转换为 ggplot 格式以便合并
# 此时 as.ggplot 就能识别这些抓取到的底层 grid 对象了
p1_final <- as.ggplot(p1_grob)
p2_final <- as.ggplot(p2_grob)
p3_final <- as.ggplot(p3_grob)
p4_final <- as.ggplot(p4_grob)

# 3. 完美合并
p1_2 <- plot_grid(
  p1_final, p2_final, 
  ncol = 2, 
  labels = "A", 
  label_size = 14, 
  label_fontface = "bold",
  rel_widths = c(1, 0.75)  # 保持之前的宽度比例优化
)

p3_4 <- plot_grid(
  p3_final, p4_final, 
  ncol = 2, 
  labels = "B", 
  label_size = 14, 
  label_fontface = "bold",
  rel_widths = c(1, 0.75)  # 保持之前的宽度比例优化
)

p_1234 <- plot_grid(
  p1_2, p3_4,
  ncol = 1
)
# 查看结果
print(p_1234)

ggsave(
  filename = "Figure_SVMR.pdf",
  plot = p_1234,
  width = 9,           # 宽度 (英寸)
  height = 4.5,           # 高度 (英寸)，根据您的行数，6-7英寸通常比较合适
  units = "in",
  device = cairo_pdf,   # 🌟 必须使用 cairo_pdf 确保字体嵌入 (EJE 强制要求)
  limitsize = FALSE
)

#### Bidirectional MR between short sleep and BMI/eGFR
# (5) short sleep to BMI
fp_short_bmi <-
  draw_mr_forest(df_fp_short_bmi, 
                 plot_title = "Short Sleep to BMI",
                 x_ticks = c(-1, 0, 1, 2),
                 clip_range = c(-1, 2),
                 show_method = TRUE)

fp_short_bmi

# (6) BMI to short sleep
fp_bmi_short <-
  draw_mr_forest(df_fp_bmi_short, 
                 plot_title = "BMI to Short Sleep",
                 x_ticks = c(0.95, 1, 1.05),
                 clip_range = c(0.95, 1.05),
                 show_method = FALSE)

fp_bmi_short

# (7) short sleep to eGFR
fp_short_egfr <-
  draw_mr_forest(df_fp_short_egfr, 
                 plot_title = "Short Sleep to eGFR",
                 x_ticks = c(-0.2, -0.1, 0, 0.1),
                 clip_range = c(-0.2, 0.1),
                 show_method = TRUE)

fp_short_egfr

# (8) eGFR to short sleep
fp_egfr_short <-
  draw_mr_forest(df_fp_egfr_short, 
                 plot_title = "eGFR to Short Sleep",
                 x_ticks = c(0.9, 1, 1.1, 1.2, 1.3, 1.4),
                 clip_range = c(0.9, 1.4),
                 show_method = FALSE)

fp_egfr_short

## 合并
# 1. 强制捕捉 (Grab) 已经画好的图形
# 我们通过重新执行绘图指令并立即抓取其输出来创建真正的 grob 对象
message(">>> 正在捕捉 p5...")
p5_grob <- grid.grabExpr(print(fp_short_bmi))

message(">>> 正在捕捉 p6...")
p6_grob <- grid.grabExpr(print(fp_bmi_short))

message(">>> 正在捕捉 p7...")
p7_grob <- grid.grabExpr(print(fp_short_egfr))

message(">>> 正在捕捉 p8...")
p8_grob <- grid.grabExpr(print(fp_egfr_short))

# 2. 将抓取到的对象转换为 ggplot 格式以便合并
# 此时 as.ggplot 就能识别这些抓取到的底层 grid 对象了
p5_final <- as.ggplot(p5_grob)
p6_final <- as.ggplot(p6_grob)
p7_final <- as.ggplot(p7_grob)
p8_final <- as.ggplot(p8_grob)

# 3. 完美合并
p5_6 <- plot_grid(
  p5_final, p6_final, 
  ncol = 2, 
  labels = "A", 
  label_size = 14, 
  label_fontface = "bold",
  rel_widths = c(1, 0.75)  # 保持之前的宽度比例优化
)

p7_8 <- plot_grid(
  p7_final, p8_final, 
  ncol = 2, 
  labels = "B", 
  label_size = 14, 
  label_fontface = "bold",
  rel_widths = c(1, 0.75)  # 保持之前的宽度比例优化
)

p_5678 <- plot_grid(
  p5_6, p7_8,
  ncol = 1
)
# 查看结果
print(p_5678)

ggsave(
  filename = "Figure_SVMR_COV.pdf",
  plot = p_5678,
  width = 9,           # 宽度 (英寸)
  height = 4.5,           # 高度 (英寸)，根据您的行数，6-7英寸通常比较合适
  units = "in",
  device = cairo_pdf,   # 🌟 必须使用 cairo_pdf 确保字体嵌入 (EJE 强制要求)
  limitsize = FALSE
)

# ===== 5. MVMR =====

library(TwoSampleMR)
library(ieugwasr)
library(dplyr)

# ===== 5.1 MVMR: short sleep + BMI =====

message(">>> 🚀 启动多变量孟德尔随机化 (MVMR) Pipeline <<<")

# Step 1: 提取各自的显著 SNPs 并构建“总池子”
# 1.1 提取本地短睡眠显著 SNPs (P < 5e-8)
ss_sig <- shortsum_dat %>% filter(P < 5e-8)

# 1.2 从云端提取 BMI 显著 SNPs (P < 5e-8)
message("正在从 OpenGWAS 下载 BMI (ieu-a-835) 的显著 SNPs...")
bmi_sig <- extract_instruments(outcomes = "ieu-a-835", p1 = 5e-8, clump = FALSE)

# 1.3 合并并获取最小 P 值 (用于 Clumping)
pool_snps <- data.frame(
  rsid = c(ss_sig$SNP, bmi_sig$SNP),
  pval = c(ss_sig$P, bmi_sig$pval.exposure)
) %>% 
  group_by(rsid) %>% 
  summarise(pval = min(pval)) %>% # 如果 SNP 同时存在于两者，保留 P 值最小的记录
  ungroup()

# 1.4 进行极其严格的联合 LD Clumping (r2 < 0.001)
message("正在对合并后的 SNP 池进行 LD Clumping...")
clumped_snps <- ieugwasr::ld_clump(
  dat = pool_snps,
  clump_r2 = 0.001,
  clump_p = 1, # 已经过滤过 5e-8，这里设为 1
  pop = "EUR",
  plink_bin = genetics.binaRies::get_plink_binary()
)
final_ivs <- clumped_snps$rsid
message(sprintf("✅ 联合 Clumping 完成！共保留了 %d 个独立的工具变量用于 MVMR。", length(final_ivs)))

# Step 2: 用这批 final_ivs 重新提取两个暴露的完整数据
message(">>> Step 2: 正在构建多变量暴露矩阵 (Exposure Matrix)...")

# 2.1 从本地提取短睡眠的暴露数据
exp1_ss <- format_data(
  dat = shortsum_dat %>% filter(SNP %in% final_ivs),
  type = "exposure",
  snp_col = "SNP", beta_col = "BETA", se_col = "SE",
  effect_allele_col = "A1", other_allele_col = "A2",
  eaf_col = "EAF", pval_col = "P"
)
exp1_ss$id.exposure <- "Short Sleep"
exp1_ss$exposure <- "Short Sleep"

# 2.2 从云端提取 BMI 的暴露数据
# 注意：这里必须用 extract_outcome_data 来提取特定 SNPs，然后再转换格式
message("正在从 OpenGWAS 提取 BMI 在这批 SNPs 中的全部效应值...")
exp2_bmi <- extract_outcome_data(snps = final_ivs, outcomes = "ieu-a-835")
exp2_bmi <- convert_outcome_to_exposure(exp2_bmi)
exp2_bmi$id.exposure <- "BMI"
exp2_bmi$exposure <- "BMI"
# 2.3 合并暴露数据 (合并前最好找一下公共交集 SNPs，以防某些点在 BMI 数据库查不到)
shared_snps <- intersect(exp1_ss$SNP, exp2_bmi$SNP)

# ===== 修复：在合并前手动对齐 BMI 的等位基因到 Short Sleep =====

# 对每个 shared SNP，以 Short Sleep 的 effect allele 为准
exp2_bmi_aligned <- exp2_bmi %>% filter(SNP %in% shared_snps)
exp1_ss_ref     <- exp1_ss %>% filter(SNP %in% shared_snps)

for (i in seq_len(nrow(exp2_bmi_aligned))) {
  snp_i <- exp2_bmi_aligned$SNP[i]
  ref_row <- exp1_ss_ref %>% filter(SNP == snp_i)
  
  if (nrow(ref_row) == 1) {
    # 情况：BMI 的 effect allele 等于 Short Sleep 的 other allele → 需要翻转
    if (exp2_bmi_aligned$effect_allele.exposure[i] == ref_row$other_allele.exposure &
        exp2_bmi_aligned$other_allele.exposure[i] == ref_row$effect_allele.exposure) {
      
      # 翻转 beta
      exp2_bmi_aligned$beta.exposure[i] <- -exp2_bmi_aligned$beta.exposure[i]
      # 翻转 EAF
      exp2_bmi_aligned$eaf.exposure[i]  <- 1 - exp2_bmi_aligned$eaf.exposure[i]
      # 交换 alleles
      tmp <- exp2_bmi_aligned$effect_allele.exposure[i]
      exp2_bmi_aligned$effect_allele.exposure[i] <- exp2_bmi_aligned$other_allele.exposure[i]
      exp2_bmi_aligned$other_allele.exposure[i]  <- tmp
    }
  }
}

# 用对齐后的数据重新合并
common_cols <- intersect(names(exp1_ss), names(exp2_bmi_aligned))
mv_exposure_dat <- rbind(
  exp1_ss %>% filter(SNP %in% shared_snps) %>% select(all_of(common_cols)),
  exp2_bmi_aligned %>% select(all_of(common_cols))
)

# Step 3: 从 OpenGWAS 直接提取Urate GWAS 并协调 (Harmonise)
message(">>> Step 3: 正在提取结局数据并进行严格协调 (Harmonisation)...")

urate_gwas_id <- "ieu-a-1055" 

# 直接从云端提取这批共有 SNPs 在尿酸中的数据 (自带 EAF)
out_urate <- extract_outcome_data(
  snps = shared_snps, 
  outcomes = urate_gwas_id
)

# 执行多变量特有的 Harmonise
# 因为此时两边都有 EAF，Harmonise 过程将极其完美，几乎不会误杀 SNPs
mv_dat <- mv_harmonise_data(mv_exposure_dat, out_urate)

## save harmonise dataset
saveRDS(mv_dat, file = "D:/work/BTH_cohort/sleep_urate_project/GWAS_summary_data/dat_mv_ShortSleep_BMI_to_urate_harmonised_snps.rds")

# 计算F统计量
library(MVMR)

## 确定exposure1、exposure2的顺序
colnames(mv_dat$exposure_beta)
exp_names <- colnames(mv_dat$exposure_beta)
message(sprintf("exposure1 = %s, exposure2 = %s", exp_names[1], exp_names[2]))
## 计算条件 F 统计量
mvmr_input <- format_mvmr(
  BXGs  = mv_dat$exposure_beta,
  BYG   = mv_dat$outcome_beta,
  seBXGs = mv_dat$exposure_se,
  seBYG  = mv_dat$outcome_se,
)
# 条件 F 统计量
cond_F <- strength_mvmr(r_input = mvmr_input, gencov = 0)
print(cond_F)

# 将 F 值按暴露顺序匹配到结果表
f_values <- as.numeric(cond_F[1, ])  # 第一行是 F 统计量
f_df <- data.frame(
  Exposure = exp_names,
  Conditional_F = f_values
)

# Step 4: 运行最终的 MVMR 模型
message(">>> Step 4: 正在进行 MVMR 核心推断...")

mvmr_res <- mv_multiple(mv_dat)

# 打印极简且震撼的最终结果
print(mvmr_res$result)
message("✅ MVMR 分析顺利完成！")

# 1. 提取并清理数据框
mvmr_final_df <- as.data.frame(mvmr_res$result)

# 2. 增加 95% 置信区间并规范化列名
mvmr_final_df <- mvmr_final_df %>%
  mutate(
    CI_lower = b - 1.96 * se,
    CI_upper = b + 1.96 * se,
    # 如果想保留好看的小数位数，可以顺手 round 一下
    Beta_formatted = sprintf("%.3f", b),
    CI_formatted = sprintf("(%.3f, %.3f)", CI_lower, CI_upper),
    P_formatted = signif(pval, 3)
  ) %>%
  select(
    Exposure = exposure, 
    Outcome = outcome, 
    No_of_SNPs = nsnp, 
    Beta = b, 
    SE = se, 
    CI_lower, 
    CI_upper, 
    P_value = pval
  )

# 整合F统计量
mvmr_final_df <- left_join(mvmr_final_df, f_df, by="Exposure")
print(mvmr_final_df)

# 3. 导出为 CSV 文件 (将保存在您的当前工作目录)
write.csv(mvmr_final_df, "D:/work/BTH_cohort/sleep_urate_project/results/MVMR_Results_ShortSleep_BMI_Urate.csv", row.names = FALSE)
message("✅ MVMR 结果已成功保存为 CSV 文件！")

# ===== 5.2 MVMR: short sleep + eGFR =====

# Step 1: 提取各自的显著 SNPs 并构建“总池子”
# 1.1 提取本地短睡眠显著 SNPs (P < 5e-8)
ss_sig <- shortsum_dat %>% filter(P < 5e-8)

# 1.2 从本地提取eGFR 显著 SNPs (P < 5e-8)
## 1)read data
## 已在第一步导入

#  5) 提取eGFR 显著 SNPs (P < 5e-8)
egfr_sig <- egfrsum_dat %>% filter(P < 5e-8)

# 1.3 合并并获取最小 P 值 (用于 Clumping)
pool_snps <- data.frame(
  rsid = c(ss_sig$SNP, egfr_sig$SNP),
  pval = c(ss_sig$P, egfr_sig$P)
) %>% 
  group_by(rsid) %>% 
  summarise(pval = min(pval)) %>% # 如果 SNP 同时存在于两者，保留 P 值最小的记录
  ungroup()

# 1.4 进行极其严格的联合 LD Clumping (r2 < 0.001)
message("正在对合并后的 SNP 池进行 LD Clumping...")
clumped_snps <- ieugwasr::ld_clump(
  dat = pool_snps,
  clump_r2 = 0.001,
  clump_p = 1, # 已经过滤过 5e-8，这里设为 1
  pop = "EUR",
  plink_bin = genetics.binaRies::get_plink_binary()
)
final_ivs <- clumped_snps$rsid
message(sprintf("✅ 联合 Clumping 完成！共保留了 %d 个独立的工具变量用于 MVMR。", length(final_ivs)))

# Step 2: 用这批 final_ivs 重新提取两个暴露的完整数据
message(">>> Step 2: 正在构建多变量暴露矩阵 (Exposure Matrix)...")

# 2.1 从本地提取短睡眠的暴露数据
exp1_ss <- format_data(
  dat = shortsum_dat %>% filter(SNP %in% final_ivs),
  type = "exposure",
  snp_col = "SNP", beta_col = "BETA", se_col = "SE",
  effect_allele_col = "A1", other_allele_col = "A2",
  eaf_col = "EAF", pval_col = "P"
)
exp1_ss$id.exposure <- "Short Sleep"
exp1_ss$exposure <- "Short Sleep"

# 2.2 从本地提取 eGFR 的暴露数据
exp2_egfr <- format_data(
  dat = egfrsum_dat %>% filter(SNP %in% final_ivs),
  type = "exposure",
  snp_col = "SNP", beta_col = "BETA", se_col = "SE",
  effect_allele_col = "A1", other_allele_col = "A2",
  eaf_col = "EAF", pval_col = "P"
)
exp2_egfr$id.exposure <- "eGFR"
exp2_egfr$exposure <- "eGFR"

# 2.3 合并暴露数据 (合并前最好找一下公共交集 SNPs，以防某些点在 BMI 数据库查不到)
shared_snps <- intersect(exp1_ss$SNP, exp2_egfr$SNP)

# ===== 修复：在合并前手动对齐 BMI 的等位基因到 Short Sleep =====

# 对每个 shared SNP，以 Short Sleep 的 effect allele 为准
exp2_egfr_aligned <- exp2_egfr %>% filter(SNP %in% shared_snps)
exp1_ss_ref     <- exp1_ss %>% filter(SNP %in% shared_snps)

for (i in seq_len(nrow(exp2_egfr_aligned))) {
  snp_i <- exp2_egfr_aligned$SNP[i]
  ref_row <- exp1_ss_ref %>% filter(SNP == snp_i)
  
  if (nrow(ref_row) == 1) {
    # 情况：egfr 的 effect allele 等于 Short Sleep 的 other allele → 需要翻转
    if (exp2_egfr_aligned$effect_allele.exposure[i] == ref_row$other_allele.exposure &
        exp2_egfr_aligned$other_allele.exposure[i] == ref_row$effect_allele.exposure) {
      
      # 翻转 beta
      exp2_egfr_aligned$beta.exposure[i] <- -exp2_egfr_aligned$beta.exposure[i]
      # 翻转 EAF
      exp2_egfr_aligned$eaf.exposure[i]  <- 1 - exp2_egfr_aligned$eaf.exposure[i]
      # 交换 alleles
      tmp <- exp2_egfr_aligned$effect_allele.exposure[i]
      exp2_egfr_aligned$effect_allele.exposure[i] <- exp2_egfr_aligned$other_allele.exposure[i]
      exp2_egfr_aligned$other_allele.exposure[i]  <- tmp
    }
  }
}

# 用对齐后的数据重新合并
common_cols <- intersect(names(exp1_ss), names(exp2_egfr_aligned))
mv_exposure_dat <- rbind(
  exp1_ss %>% filter(SNP %in% shared_snps) %>% select(all_of(common_cols)),
  exp2_egfr_aligned %>% select(all_of(common_cols))
)

# Step 3: 从 OpenGWAS 直接提取Urate GWAS 并协调 (Harmonise)
message(">>> Step 3: 正在提取结局数据并进行严格协调 (Harmonisation)...")

urate_gwas_id <- "ieu-a-1055" 

# 直接从云端提取这批共有 SNPs 在尿酸中的数据 (自带 EAF)
out_urate <- extract_outcome_data(
  snps = shared_snps, 
  outcomes = urate_gwas_id,
  proxies = TRUE
)

# 执行多变量特有的 Harmonise
# 因为此时两边都有 EAF，Harmonise 过程将极其完美，几乎不会误杀 SNPs
mv_dat <- mv_harmonise_data(mv_exposure_dat, out_urate)

## save harmonise dataset
saveRDS(mv_dat, file = "D:/work/BTH_cohort/sleep_urate_project/GWAS_summary_data/dat_mv_ShortSleep_eGFR_to_urate_harmonised_snps.rds")

# 计算F统计量
library(MVMR)

## 确定exposure1、exposure2的顺序
colnames(mv_dat$exposure_beta)
exp_names <- colnames(mv_dat$exposure_beta)
message(sprintf("exposure1 = %s, exposure2 = %s", exp_names[1], exp_names[2]))
## 计算条件 F 统计量
mvmr_input <- format_mvmr(
  BXGs  = mv_dat$exposure_beta,
  BYG   = mv_dat$outcome_beta,
  seBXGs = mv_dat$exposure_se,
  seBYG  = mv_dat$outcome_se
)
# 条件 F 统计量
cond_F <- strength_mvmr(r_input = mvmr_input, gencov = 0)
print(cond_F)

# 将 F 值按暴露顺序匹配到结果表
f_values <- as.numeric(cond_F[1, ])  # 第一行是 F 统计量
f_df <- data.frame(
  Exposure = exp_names,
  Conditional_F = f_values
)

# Step 4: 运行最终的 MVMR 模型
message(">>> Step 4: 正在进行 MVMR 核心推断...")

mvmr_res_ss_egfr <- mv_multiple(mv_dat)

# 打印极简且震撼的最终结果
print(mvmr_res_ss_egfr$result)
message("✅ MVMR 分析顺利完成！")

# 1. 提取并清理数据框
mvmr_final_df <- as.data.frame(mvmr_res_ss_egfr$result)

# 2. 增加 95% 置信区间并规范化列名
mvmr_final_df <- mvmr_final_df %>%
  mutate(
    CI_lower = b - 1.96 * se,
    CI_upper = b + 1.96 * se,
    # 如果想保留好看的小数位数，可以顺手 round 一下
    Beta_formatted = sprintf("%.3f", b),
    CI_formatted = sprintf("(%.3f, %.3f)", CI_lower, CI_upper),
    P_formatted = signif(pval, 3)
  ) %>%
  select(
    Exposure = exposure, 
    Outcome = outcome, 
    No_of_SNPs = nsnp, 
    Beta = b, 
    SE = se, 
    CI_lower, 
    CI_upper, 
    P_value = pval
  )

# 整合F统计量
mvmr_final_df <- left_join(mvmr_final_df, f_df, by="Exposure")
print(mvmr_final_df)

# 查看最终漂亮的表格
print(mvmr_final_df)

# 3. 导出为 CSV 文件 (将保存在您的当前工作目录)
write.csv(mvmr_final_df, "D:/work/BTH_cohort/sleep_urate_project/results/MVMR_Results_ShortSleep_egfr_Urate.csv", row.names = FALSE)
message("✅ MVMR 结果已成功保存为 CSV 文件！")

# ===== 5.3 MVMR森林图 =====

table_MVMR_ShortSleep_BMI_Urate <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/MVMR_Results_ShortSleep_BMI_Urate.csv")
table_MVMR_ShortSleep_eGFR_Urate <- read.csv("D:/work/BTH_cohort/sleep_urate_project/results/MVMR_Results_ShortSleep_egfr_Urate.csv")

table_MVMR_ShortSleep_BMI_Urate$model <- "Model 1: Short Sleep + BMI"
table_MVMR_ShortSleep_eGFR_Urate$model <- "Model 2: Short Sleep + eGFR"

table_MVMR <- bind_rows(table_MVMR_ShortSleep_BMI_Urate,
                        table_MVMR_ShortSleep_eGFR_Urate)

library(dplyr)
library(forestplot)
library(grid)

# 1. 数据清洗与完美排序
plot_dat <- table_MVMR %>%
  mutate(
    # 提取干净的 Model 名称 (去掉后面的变量名)
    Model_clean = case_when(
      grepl("Model 1", model) ~ "Model 1",
      grepl("Model 2", model) ~ "Model 2",
      TRUE ~ model
    ),
    
    # 清理结局名称 (去掉 || 后面的 id)
    Outcome_clean = "Urate",
    
    # 将 P 值强制转换为科学计数法 (保留2位小数，如 1.59e-15)
    P_sci = formatC(P_value, format = "e", digits = 2),
    
    # 构建完美的 Beta (95% CI) 字符串
    Beta_CI = sprintf("%.2f (%.2f, %.2f)", Beta, CI_lower, CI_upper),
    # 修改 1：将 Conditional F 保留一位小数
    Cond_F_fmt = sprintf("%.1f", Conditional_F)
  ) %>%
  # 🌟 核心：自定义排序逻辑 
  # 确保 Short Sleep 永远在每一组的第 1 位，其他的在第 2 位
  mutate(
    Exposure_order = ifelse(Exposure == "Short Sleep", 1, 2)
  ) %>%
  # 先按 Model 排序，再按内部 Exposure 顺序排序
  arrange(Model_clean, Exposure_order)

# 2. 优化表格显示 (隐藏重复的 Model 名称，提升高级感)
# 这样处理后，Model 列只会显示一次 "Model 1" 和 "Model 2"
plot_dat$Model_show <- plot_dat$Model_clean
plot_dat$Model_show[c(2, 4)] <- "" 

# 3. 构建包含数学表达式的 Text Matrix
# 🌟 构建带斜体和下标的 NSNP 表达式
header_nsnp <- expression(italic(N)[SNP])

# 准备各列数据
col_model <- c("Model", plot_dat$Model_show)
col_exp   <- c("Exposure", plot_dat$Exposure)
col_out   <- c("Outcome", plot_dat$Outcome_clean)

# 由于包含 expression，该列必须被定义为 list
col_nsnp <- vector("list", nrow(plot_dat) + 1)
col_nsnp[[1]] <- header_nsnp
for(i in 1:nrow(plot_dat)) col_nsnp[[i+1]] <- as.character(plot_dat$No_of_SNPs[i])

col_f <- c("Conditional\nF-statistic", plot_dat$Cond_F_fmt)
col_beta  <- c("Beta (95% CI)", plot_dat$Beta_CI)
col_p     <- c("P value", plot_dat$P_sci)

# 组合为最终的表格矩阵
tabletext <- list(col_model, col_exp, col_out, col_nsnp, col_f, col_beta, col_p)

# 4. 提取绘图需要的数值向量
plot_mean  <- c(NA, plot_dat$Beta)
plot_lower <- c(NA, plot_dat$CI_lower)
plot_upper <- c(NA, plot_dat$CI_upper)

# 5. 绘制 MVMR 森林图
p_mvmr <-
forestplot(
  labeltext = tabletext,
  mean = plot_mean,
  lower = plot_lower,
  upper = plot_upper,
  ## title
  title = "Direct Causal Effects on Urate Levels: A MVMR Approach",
  xticks = c(-2, -1, 0, 1, 2),
  
  # 设置第一行为加粗表头
  is.summary = c(TRUE, rep(FALSE, nrow(plot_dat))),
  
  # 🌟 MVMR 的直接结果是 Beta，所以无效线设为 0
  zero = 0,
  
  # 截断范围 (根据您的数据，eGFR 的下限到了 -1.94，这里设为 -2 到 2 非常完美)
  clip = c(-2, 2),
  
  # 视觉美化参数
  boxsize = 0.15,
  lineheight = unit(10, "mm"),
  colgap = unit(4, "mm"),
  graphwidth = unit(65, "mm"), # 给右侧森林图预留充足空间
  
  # 图形元素细节定制
  shapes_gp = fpShapesGp(
    zero = gpar(lty = 2, lwd = 1.2, col = "gray50"),
    box = gpar(fill = "#1874CD", col = "#1874CD"),
    lines = gpar(lwd = 1.5, col = "#1874CD")
  ),
  
  # 字体细节定制
  txt_gp = fpTxtGp(
    label = gpar(cex = 0.9),
    ticks = gpar(cex = 0.8),
    xlab  = gpar(cex = 0.9),
    title = gpar(cex = 1.1, fontface = "bold") # 控制标题样式
  ),
  
  xlab = "Effect Size (Beta)"
)

p_mvmr
# ===== 2. LDSC analysis =====
# 1). 下载欧洲人群的 LD Score 预计算文件 (已下载到本地)
# 位于工作目录下名为 eur_w_ld_chr 的文件夹

# 2). 定义核心函数: run_ldsc_pair
library(GenomicSEM)

# 定义核心函数: run_ldsc_pair
run_ldsc_pair <- function(t1_name, t1_file, t1_n, 
                          t2_name, t2_file, t2_n, 
                          hm3_ref = "eur_w_ld_chr/w_hm3.snplist", 
                          ld_dir = "eur_w_ld_chr/",
                          overwrite = FALSE) { # 🌟 新增强制覆盖参数
  
  message(sprintf("\n>>> 🚀 开始运行 LDSC 分析: %s vs %s <<<", t1_name, t2_name))
  
  # 1. 设定 Munge 输出文件名
  t1_out <- paste0(t1_name, ".sumstats.gz")
  t2_out <- paste0(t2_name, ".sumstats.gz")
  
  # 2. 安全智能 Munge
  # 逻辑：如果要求强制覆盖 (overwrite == TRUE) 或者 文件根本不存在，则执行 Munge
  if (overwrite || !file.exists(t1_out)) {
    message(paste("正在进行 Munge 处理 (强制覆盖或无缓存):", t1_name))
    munge(files = t1_file, hm3 = hm3_ref, trait.names = t1_name, N = t1_n, info.filter = 0.9)
  } else {
    message(paste("检测到缓存且未开启强制覆盖，跳过 Munge:", t1_name))
  }
  
  if (overwrite || !file.exists(t2_out)) {
    message(paste("正在进行 Munge 处理 (强制覆盖或无缓存):", t2_name))
    munge(files = t2_file, hm3 = hm3_ref, trait.names = t2_name, N = t2_n, info.filter = 0.9)
  } else {
    message(paste("检测到缓存且未开启强制覆盖，跳过 Munge:", t2_name))
  }
  
  # 3. 运行 LDSC
  traits <- c(t1_out, t2_out)
  message("正在计算遗传协方差矩阵...")
  
  invisible(capture.output(
    ldsc_res <- ldsc(traits = traits, sample.prev = c(NA, NA), population.prev = c(NA, NA), ld = ld_dir, wld = ld_dir)
  ))
  
  # 4. 提取与数学推导 (Delta Method)
  h2_1 <- ldsc_res$S[1, 1]
  cov  <- ldsc_res$S[2, 1]
  h2_2 <- ldsc_res$S[2, 2]
  
  se_h2_1 <- sqrt(ldsc_res$V[1, 1]) 
  p_h2_1  <- 2 * pnorm(abs(h2_1 / se_h2_1), lower.tail = FALSE)
  
  se_h2_2 <- sqrt(ldsc_res$V[3, 3]) 
  p_h2_2  <- 2 * pnorm(abs(h2_2 / se_h2_2), lower.tail = FALSE)
  
  rg <- cov / sqrt(h2_1 * h2_2)
  
  d1 <- -0.5 * rg / h2_1
  d2 <- rg / cov
  d3 <- -0.5 * rg / h2_2
  D  <- matrix(c(d1, d2, d3), ncol = 1)
  
  var_rg <- t(D) %*% ldsc_res$V %*% D
  se_rg  <- sqrt(var_rg[1, 1])
  
  p_rg <- 2 * pnorm(abs(rg / se_rg), lower.tail = FALSE)
  
  # 5. 整理为极致干净的 Data Frame
  res_df <- data.frame(
    Exposure = t2_name,
    Outcome = t1_name,
    Outcome_h2 = sprintf("%.4f ± %.4f", h2_1, se_h2_1),
    Outcome_h2_P = signif(p_h2_1, 3),
    Exposure_h2 = sprintf("%.4f ± %.4f", h2_2, se_h2_2),
    Exposure_h2_P = signif(p_h2_2, 3),
    Genetic_Correlation_rg = sprintf("%.4f ± %.4f", rg, se_rg),
    rg_P = signif(p_rg, 3),
    stringsAsFactors = FALSE
  )
  
  message("✅ 计算完成！")
  return(res_df)
}
#  LDSC 结果

# 1) 短睡眠 vs 尿酸
ldsc_res_short_urate <- run_ldsc_pair(
  t1_name = "Urate",      t1_file = "urate_full_gwas.txt",      t1_n = NA,
  t2_name = "ShortSleep", t2_file = "shortsleep_full_gwas.txt", t2_n = 411934,
  overwrite = FALSE
)

# 2) 短睡眠 vs BMI 
ldsc_res_short_bmi <- run_ldsc_pair(
  t1_name = "BMI",      t1_file = "bmi_full_gwas.txt",      t1_n = NA,
  t2_name = "ShortSleep", t2_file = "shortsleep_full_gwas.txt", t2_n = 411934,
  overwrite = FALSE
)

# 3) 短睡眠 vs eGFR 
ldsc_res_short_egfr <- run_ldsc_pair(
  t1_name = "eGFR",      t1_file = "egfr_full_gwas.txt",      t1_n = NA,
  t2_name = "ShortSleep", t2_file = "shortsleep_full_gwas.txt", t2_n = 411934,
  overwrite = FALSE
)

# 4) BMI vs urate 
ldsc_res_bmi_urate <- run_ldsc_pair(
  t1_name = "Urate",      t1_file = "urate_full_gwas.txt",      t1_n = NA,
  t2_name = "BMI", t2_file = "bmi_full_gwas.txt", t2_n = NA,
  overwrite = FALSE
)

# 5) BMI vs eGFR 
ldsc_res_bmi_egfr <- run_ldsc_pair(
  t1_name = "eGFR",      t1_file = "egfr_full_gwas.txt",      t1_n = NA,
  t2_name = "BMI", t2_file = "bmi_full_gwas.txt", t2_n = NA,
  overwrite = FALSE
)

# 6) Urate vs eGFR 
ldsc_res_urate_egfr <- run_ldsc_pair(
  t1_name = "eGFR",      t1_file = "egfr_full_gwas.txt",      t1_n = NA,
  t2_name = "Urate", t2_file = "urate_full_gwas.txt", t2_n = NA,
  overwrite = FALSE
)

# 7) chronotype vs short sleep
ldsc_res_chronotype_short <- run_ldsc_pair(
  t1_name = "Chronotype",      t1_file = "chronotype_full_gwas.txt",      t1_n = 449734,
  t2_name = "ShortSleep", t2_file = "shortsleep_full_gwas.txt", t2_n = 411934,
  overwrite = FALSE
)

# 8) chronotype vs bmi
ldsc_res_chronotype_bmi <- run_ldsc_pair(
  t1_name = "Chronotype",      t1_file = "chronotype_full_gwas.txt",      t1_n = 449734,
  t2_name = "BMI", t2_file = "bmi_full_gwas.txt", t2_n = NA,
  overwrite = FALSE
)

# 9) chronotype vs egfr
ldsc_res_chronotype_egfr <- run_ldsc_pair(
  t1_name = "Chronotype",      t1_file = "chronotype_full_gwas.txt",      t1_n = 449734,
  t2_name = "eGFR", t2_file = "egfr_full_gwas.txt", t2_n = NA,
  overwrite = FALSE
)

# 10) chronotype vs urate
ldsc_res_chronotype_urate <- run_ldsc_pair(
  t1_name = "Chronotype",      t1_file = "chronotype_full_gwas.txt",      t1_n = 449734,
  t2_name = "Urate", t2_file = "urate_full_gwas.txt", t2_n = NA,
  overwrite = FALSE
)

# 整合并导出为 CSV 格式
final_ldsc_table <- rbind(ldsc_res_short_urate,
                          ldsc_res_short_bmi,
                          ldsc_res_short_egfr,
                          ldsc_res_chronotype_short,
                          ldsc_res_chronotype_bmi,
                          ldsc_res_chronotype_egfr,
                          ldsc_res_chronotype_urate,
                          ldsc_res_bmi_urate,
                          ldsc_res_bmi_egfr,
                          ldsc_res_urate_egfr)

# 查看合并后的超级表格
print(final_ldsc_table)

# 将结果直接保存到工作目录，您可以用 Excel 打开完美排版
write.csv(final_ldsc_table, "D:/work/BTH_cohort/sleep_urate_project/results/Table_1_LDSC_Results_0428.csv", row.names = FALSE)

# ===== LDSC 遗传相关热图 (revised_version) =====
library(ggplot2)
library(dplyr)
library(cowplot)

# 1. 数据准备
traits <- c("Short Sleep", "Chronotype", "BMI", "eGFR", "Urate")

# Lower triangle data
rg_df <- data.frame(
  Trait1 = c("BMI",        "eGFR",       "eGFR",      "Urate",     "Urate",      "Urate",
             "Chronotype", "BMI",        "eGFR",       "Urate"),
  Trait2 = c("Short Sleep","Short Sleep", "BMI",       "Short Sleep","BMI",        "eGFR",
             "Short Sleep","Chronotype", "Chronotype", "Chronotype"),
  rg     = c(0.1421,        0.0238,       -0.0394,      0.0805,      0.3311,      -0.2484,
             0.0859,        0.0362,        0.0326,       0.0279),
  se     = c(0.0266,        0.0254,        0.0206,      0.0335,      0.0350,       0.0448,
             0.0247,        0.0227,        0.0190,       0.0291),
  p      = c(8.76e-8,       3.48e-1,       5.56e-2,     1.61e-2,     3.16e-21,     2.91e-8,
             4.97e-04,      1.10e-01,      8.59e-02,     3.38e-01),
  is_diag = FALSE,
  stringsAsFactors = FALSE
)

# Add diagonal entries
diag_df <- data.frame(
  Trait1  = traits,
  Trait2  = traits,
  rg      = NA,
  se      = NA,
  p       = NA,
  is_diag = TRUE,
  stringsAsFactors = FALSE
)

rg_df <- rbind(rg_df, diag_df)

# 设置 factor 顺序
rg_df$Trait1 <- factor(rg_df$Trait1, levels = traits)
rg_df$Trait2 <- factor(rg_df$Trait2, levels = traits)

# 2. 格式化标签
# 显著性星号
rg_df$stars <- ifelse(is.na(rg_df$p), "",
                      ifelse(rg_df$p < 0.001, "***",
                             ifelse(rg_df$p < 0.01,  "**",
                                    ifelse(rg_df$p < 0.05,  "*", ""))))

# P 值科学计数法
format_p <- function(p) {
  if (is.na(p)) return("")
  if (p >= 0.01) {
    return(paste0("P=", formatC(p, format = "f", digits = 3)))
  } else {
    exp_val <- floor(log10(p))
    mantissa <- p / 10^exp_val
    return(paste0("P=", formatC(mantissa, format = "f", digits = 1), "e", exp_val))
  }
}
rg_df$p_label <- sapply(rg_df$p, format_p)

# rg 标签（带星号）
rg_df$rg_label <- ifelse(rg_df$is_diag, "1",
                         paste0(formatC(rg_df$rg, format = "f", digits = 3), rg_df$stars))

# SE 标签
rg_df$se_label <- ifelse(rg_df$is_diag, "",
                         paste0("(", formatC(rg_df$se, format = "f", digits = 3), ")"))

# 文字颜色
rg_df$text_color <- ifelse(rg_df$is_diag, "#999999",
                           ifelse(abs(rg_df$rg) > 0.22, "white", "grey10"))
rg_df$sub_color  <- ifelse(rg_df$is_diag, "#999999",
                           ifelse(abs(rg_df$rg) > 0.22, "white", "grey30"))

# 3. 绘制热图（含对角线）
# 分离对角线和非对角线数据
df_off  <- rg_df %>% filter(!is_diag)
df_diag <- rg_df %>% filter(is_diag)

p_heatmap <- ggplot() +
  # 对角线格子：灰色填充
  geom_tile(data = df_diag, aes(x = Trait2, y = Trait1),
            fill = "#E8E8E8", color = "white", linewidth = 1.2) +
  # 对角线文字
  geom_text(data = df_diag, aes(x = Trait2, y = Trait1, label = "1"),
            size = 3, color = "#999999", family = "sans") +
  # 下三角格子：按 rg 值填色
  geom_tile(data = df_off, aes(x = Trait2, y = Trait1, fill = rg),
            color = "white", linewidth = 1.2) +
  # rg 值 + 星号
  geom_text(data = df_off, aes(x = Trait2, y = Trait1, label = rg_label),
            size = 3, fontface = "bold", color = df_off$text_color,
            vjust = -0.6, family = "sans") +
  # SE
  geom_text(data = df_off, aes(x = Trait2, y = Trait1, label = se_label),
            size = 2.5, color = df_off$sub_color,
            vjust = 0.8, family = "sans") +
  # P 值
  geom_text(data = df_off, aes(x = Trait2, y = Trait1, label = p_label),
            size = 2, color = df_off$sub_color, fontface = "italic",
            vjust = 3, family = "sans") +
  # 配色
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-0.4, 0.4),
    name = expression(italic(r)[g]),
    breaks = seq(-0.4, 0.4, 0.2),
    guide = guide_colorbar(
      barwidth = 1.2, barheight = 10,
      title.position = "top",
      title.hjust = 0.5,
      frame.colour = "grey60",
      ticks.colour = "grey60"
    )
  ) +
  # 确保所有4个变量都显示
  scale_x_discrete(drop = FALSE, position = "bottom") +
  scale_y_discrete(drop = FALSE) +
  labs(
    title = "Genetic Correlation Matrix (LDSC)",
    x = NULL, 
    y = NULL) +
  coord_fixed() +
  theme_minimal(base_size = 13) +
  theme(
    text = element_text(family = "sans"),
    title = element_text(size = 12, face = "bold", color = "black",
                         angle = 0, hjust = 0.5),
    axis.text.x = element_text(size = 10, color = "black",
                               angle = 30, hjust = 1),
    axis.text.y = element_text(size = 10, color = "black"),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 10, family = "sans"),
    legend.title = element_text(size = 12, face = "bold", family = "sans"),
    plot.margin = margin(0, 5, 10, 0)
  )

p_heatmap

# 4. 绘制遗传度柱状图

# ===== 遗传度柱状图 =====

# 数据
h2_df <- data.frame(
  Trait = c("Short Sleep", "eGFR", "Urate", "Chronotype","BMI"),
  h2    = c(0.0501, 0.0769, 0.0999, 0.1105, 0.1257),
  se    = c(0.0022, 0.0052, 0.0099, 0.0036, 0.0052)
)

# 按 h2 排序
h2_df$Trait <- factor(h2_df$Trait, levels = h2_df$Trait)

# 蓝色渐变（从浅到深）
blue_colors <- c("#EFF3FF","#BDD7E7", "#6BAED6", "#3182BD", "#08519C")

p_h2 <-
ggplot(h2_df, aes(x = Trait, y = h2, fill = Trait)) +
  geom_col(width = 0.5, color = "white", linewidth = 0.3) +
  geom_errorbar(aes(ymin = h2 - se, ymax = h2 + se),
                width = 0.1, linewidth = 0.6, color = "#B2182B") +
  # h2 数值标注在误差线上方
  geom_text(aes(label = sprintf("%.2f%%", h2 * 100), y = h2 + se + 0.008),
            size = 3.8, fontface = "bold", family = "sans", color = "grey20") +
  scale_fill_manual(values = blue_colors) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.12))
  ) +
  labs(x = NULL, y = expression(bold("SNP-based Heritability (" * italic(h)^2 * ")"))) +
  theme_classic(base_size = 13, base_family = "sans") +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 10, color = "black", angle = 30, hjust = 1),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title.y = element_text(size = 12, face = "bold", margin = margin(r = 10)),
    axis.line = element_line(color = "grey40", linewidth = 0.4),
    axis.ticks = element_line(color = "grey40", linewidth = 0.4),
    plot.margin = margin(0, 15, 50, 10)
  )

p_h2

p_heatmap

# 5. 组合：遗传度柱状图 + 热图
p_combined <- plot_grid(
  p_h2,
  p_heatmap,
  ncol = 2,
  rel_widths = c(1, 1.1),
  labels = c("B", "C"),
  label_size = 15, 
  label_fontface = "bold",
  align = "h",
  axis = "tb"
)
p_combined

## 与MVMR森林图组合
# 1. 强制捕捉底层 Grid 图形对象 (Grobs)
message(">>> 正在捕捉上半部分：MVMR 森林图...")
# 对于 forestplot，我们使用 print() 来触发渲染并捕捉
g1 <- grid.grabExpr(print(p_mvmr))

# 2. 转换为通用 ggplot 层 (增加稳定性)
p_top <- as.ggplot(g1)
p_top

# 3. 纵向合并并添加标签 "A" 和 "B"
p_mvmr_ldsc <- plot_grid(
  p_top, p_combined, 
  ncol = 1,                 # 🌟 ncol = 1 表示强制排成 1 列 (即纵向/上下合并)
  labels = c("A", ""),     # 添加左上角标签
  label_size = 15, 
  label_fontface = "bold",
  
  # 🌟 核心审美调整：相对高度 (rel_heights)
  # MVMR 森林图通常比较扁平，而热图比较方正。
  # 设置 c(1, 1.5) 意味着给下方的热图分配 1.5 倍于上方森林图的高度空间。
  rel_heights = c(1.05, 1.5),  
  
  align = 'v',              # 尝试垂直对齐 (虽然两个图的底层结构不同，cowplot 会尽力对齐)
  axis = 'l'                # 以左侧为基准对齐
)

# 查看最终排版效果
print(p_mvmr_ldsc)

# 4. 导出为符合 SCI 要求的超清 PDF
# 由于是上下拼接，图片的高度需要设置得比单张图大得多
ggsave(
  filename = "D:/work/BTH_cohort/sleep_urate_project/results/Figure_MVMR_and_LDSC_Combined_0428.pdf",
  plot = p_mvmr_ldsc,
  width = 10,          # 宽度保持约 12 英寸 (适配大部分双栏期刊的全宽)
  height = 8,         # 🌟 高度必须拉长，比如 12 到 15 英寸，防止热图被压扁
  units = "in",
  device = cairo_pdf,  # 确保斜体、下标等特殊数学符号完美嵌入
  limitsize = FALSE
)

message("✅ 完美组合图已成功导出！")
