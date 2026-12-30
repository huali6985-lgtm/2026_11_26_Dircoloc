
##一、Dircoloc函数test
#1.构建函数
dircoloc_abf <- function(
    beta1, se1,
    beta2, se2,
    snp = seq_along(beta1),
    prior_sd1 = 0.2,
    prior_sd2 = 0.2,
    p1 = 1e-4,
    p2 = 1e-4,
    p12 = 1e-5
) {

    # 检查输入
    m <- length(beta1)

    stopifnot(
        m > 0,
        length(se1) == m,
        length(beta2) == m,
        length(se2) == m,
        length(snp) == m,
        !anyDuplicated(snp),
        all(is.finite(c(beta1, beta2, se1, se2))),
        all(se1 > 0),
        all(se2 > 0),
        prior_sd1 > 0,
        prior_sd2 > 0,
        p1 > 0, p2 > 0, p12 > 0
    )

    # Log-sum-exp，避免数值溢出
    lse <- function(x) {
        a <- max(x)
        if (is.infinite(a)) return(a)
        a + log(sum(exp(x - a)))
    }

    # Step 1. Z-score和先验方差
    z1 <- beta1 / se1
    z2 <- beta2 / se2

    W1 <- prior_sd1^2
    W2 <- prior_sd2^2

    r1 <- W1 / (W1 + se1^2)
    r2 <- W2 / (W2 + se2^2)

    # Step 2. Wakefield log ABF
    lbf1 <- 0.5 * (log1p(-r1) + r1 * z1^2)
    lbf2 <- 0.5 * (log1p(-r2) + r2 * z2^2)

    lbf_shared <- lbf1 + lbf2

    # Step 3. 后验效应方向概率
    t1 <- sqrt(r1) * z1
    t2 <- sqrt(r2) * z2

    pos1 <- pnorm(t1)
    neg1 <- pnorm(-t1)

    pos2 <- pnorm(t2)
    neg2 <- pnorm(-t2)

    qD <- pos1 * neg2 + neg1 * pos2
    qC <- pos1 * pos2 + neg1 * neg2

    # Step 4. 传统coloc假设的证据
    logL0 <- 0
    logL1 <- log(p1) + lse(lbf1)
    logL2 <- log(p2) + lse(lbf2)

    # H3：不同因果变异
    # 用前缀和后缀计算排除自身的 log-sum-exp
    # 避免直接相减导致的精度损失
    prefix <- rep(-Inf, m + 1)
    suffix <- rep(-Inf, m + 1)

    for (i in seq_len(m)) {
        prefix[i + 1] <- lse(
            c(prefix[i], lbf2[i])
        )
    }

    for (i in rev(seq_len(m))) {
        suffix[i] <- lse(
            c(suffix[i + 1], lbf2[i])
        )
    }

    exclude_self <- vapply(
        seq_len(m),
        function(i) {
            lse(c(prefix[i], suffix[i + 1]))
        },
        numeric(1)
    )

    logL3 <- log(p1) + log(p2) +
        lse(lbf1 + exclude_self)

    # Step 5. 将H4拆分为同向和反向
    logL4C <- log(p12) +
        lse(lbf_shared + log(qC))

    logL4D <- log(p12) +
        lse(lbf_shared + log(qD))

    # Step 6. 后验概率归一化
    logL <- c(
        H0  = logL0,
        H1  = logL1,
        H2  = logL2,
        H3  = logL3,
        H4C = logL4C,
        H4D = logL4D
    )

    pp <- exp(logL - lse(logL))

    # Step 7. 候选共享SNP后验权重
    weight <- exp(
        lbf_shared - lse(lbf_shared)
    )

    PP4 <- unname(pp["H4C"] + pp["H4D"])

    QD <- sum(weight * qD)
    QC <- sum(weight * qC)

    # Step 8. 方向分类
    direction <- if (pp["H4D"] >= 0.90) {
        "Discordant"
    } else if (pp["H4C"] >= 0.90) {
        "Concordant"
    } else if (PP4 >= 0.80) {
        "Direction uncertain"
    } else {
        "Insufficient sharing evidence"
    }

    list(
        summary = c(
            pp,
            PP.H4 = PP4,
            Q.Concordant = QC,
            Q.Discordant = QD
        ),

        direction = direction,

        snp_results = data.frame(
            SNP = snp,
            beta1 = beta1,
            beta2 = beta2,
            Z1 = z1,
            Z2 = z2,
            SNP.PP.H4 = weight,
            Q.Concordant = qC,
            Q.Discordant = qD,
            PP.H4C.SNP = PP4 * weight * qC,
            PP.H4D.SNP = PP4 * weight * qD
        )
    )
}
#2.运行函数
res <- dircoloc_abf(
  beta1 = c(0.110, 0.104, 0.040),
  se1   = c(0.020, 0.020, 0.020),
  beta2 = c(-0.156, -0.150, -0.051),
  se2   = c(0.030, 0.030, 0.030),
  snp   = c("SNP1", "SNP2", "SNP3")
)
#3.查看结果
res$summary
res$direction
res$snp_results






##二、Dircoloc的R包开发、安装与使用
# 1. 安装 DirColoc
install.packages(
  "/media/DS1/zhangjh/2026_11_26_Dircoloc/code/DirColoc_0.1.0.tar.gz",
  repos = NULL,
  type = "source"
)

#更新R包后重新安装
# 1. 从搜索路径中卸载 DirColoc
if ("package:DirColoc" %in% search()) {
  detach(
    "package:DirColoc",
    unload = TRUE
  )
}

# 2. 彻底卸载旧版命名空间
if ("DirColoc" %in% loadedNamespaces()) {
  unloadNamespace("DirColoc")
}

# 3. 检查旧版命名空间是否已经卸载
stopifnot(
  !("DirColoc" %in% loadedNamespaces())
)

# 4. 重新加载磁盘上的新版软件包
library(
  DirColoc,
  lib.loc = "/users/zhangjh/R/x86_64-pc-linux-gnu-library/4.5"
)

# 5. 检查磁盘安装版本
packageVersion("DirColoc")

# 6. 检查实际加载版本
getNamespaceVersion("DirColoc")

# 7. 强制确认加载的是0.1.1
stopifnot(
  as.character(getNamespaceVersion("DirColoc")) == "0.1.1"
)

# 2. 加载软件包
library(DirColoc)

# 3. 查看帮助
?dircoloc_abf

res <- dircoloc_abf(
  beta1 = c(0.110, 0.104, 0.040),
  se1   = c(0.020, 0.020, 0.020),
  beta2 = c(-0.156, -0.150, -0.051),
  se2   = c(0.030, 0.030, 0.030),
  snp   = c("SNP1", "SNP2", "SNP3")
)

res$summary
res$direction
res$snp_results


###真实数据测试Dircoloc
#1. 设置环境、文件路径及分析参数
# ============================================================
# DirColoc test: IHD vs IgA
# rs56254331, chr19:41826020 (hg19), +/- 1 Mb
# R version: 4.3.3
# ============================================================

rm(list = ls())
gc()

library(data.table)
library(dplyr)
library(coloc)
library(DirColoc)

# ------------------------------------------------------------
# 1.1 输入文件
# ------------------------------------------------------------

input_dir <- "/media/DS1/zhangjh/202606_GWAS/input/Coloc/kidney_cardiovascular_coloc"

ihd_file <- file.path(input_dir, "IHD_coloc.txt")
iga_file <- file.path(input_dir, "IgA_coloc.txt")

# ------------------------------------------------------------
# 1.2 输出文件夹
# ------------------------------------------------------------

output_dir <- "/media/DS1/zhangjh/2026_11_26_Dircoloc/output/DirColoc/IHD_vs_IgA_rs56254331"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 1.3 分析区域
# ------------------------------------------------------------

index_snp <- "rs56254331"

chr_target <- 19
pos_target <- 41826020

window_size <- 1000000

region_start <- pos_target - window_size
region_end   <- pos_target + window_size

cat("分析中心 SNP:", index_snp, "\n")
cat("染色体: chr", chr_target, "\n")
cat("中心位置:", pos_target, "\n")
cat("分析区间:", region_start, "-", region_end, "\n")

# ------------------------------------------------------------
# 1.4 GWAS 数据列名
# 按照你之前 coloc 脚本中的列名设置
# ------------------------------------------------------------

COL <- list(
  snp    = "SNP",
  chr    = "CHROM_hg19",
  pos    = "POS_hg19",
  ea     = "effect_allele",
  oa     = "other_allele",
  beta   = "beta",
  se     = "se",
  eaf    = "eaf",
  pval   = "pval",
  N      = "samplesize"
)

# ------------------------------------------------------------
# 1.5 共定位先验参数
# ------------------------------------------------------------

P1  <- 1e-4
P2  <- 1e-4
P12 <- 1e-5

# 两个方法统一使用相同的效应先验标准差
SD_PRIOR <- 0.2

# DirColoc 方向分类阈值
DIRECTION_THRESHOLD <- 0.90
SHARING_THRESHOLD <- 0.80


#2. 读取 GWAS 数据并提取目标区域
# ============================================================
# Step 2. 读取 GWAS 数据
# ============================================================

if (!file.exists(ihd_file)) {
  stop("IHD 文件不存在：", ihd_file)
}

if (!file.exists(iga_file)) {
  stop("IgA 文件不存在：", iga_file)
}

ihd_raw <- fread(ihd_file, data.table = FALSE)
iga_raw <- fread(iga_file, data.table = FALSE)

cat("IHD 原始数据:", nrow(ihd_raw), "\n")
cat("IgA 原始数据:", nrow(iga_raw), "\n")

# ------------------------------------------------------------
# 2.1 检查必要字段
# ------------------------------------------------------------

required_cols <- unlist(COL)

check_columns <- function(dat, trait) {
  
  missing_cols <- setdiff(
    required_cols,
    colnames(dat)
  )
  
  if (length(missing_cols) > 0) {
    stop(
      trait, " 缺少以下字段：",
      paste(missing_cols, collapse = ", ")
    )
  }
}

check_columns(ihd_raw, "IHD")
check_columns(iga_raw, "IgA")

# ------------------------------------------------------------
# 2.2 标准化数据列名
# ------------------------------------------------------------

standardize_gwas <- function(dat, trait) {
  
  out <- data.frame(
    SNP = as.character(dat[[COL$snp]]),
    CHR = gsub(
      "^chr", "",
      as.character(dat[[COL$chr]]),
      ignore.case = TRUE
    ),
    POS = suppressWarnings(
      as.numeric(dat[[COL$pos]])
    ),
    EA = toupper(as.character(dat[[COL$ea]])),
    OA = toupper(as.character(dat[[COL$oa]])),
    beta = suppressWarnings(
      as.numeric(dat[[COL$beta]])
    ),
    se = suppressWarnings(
      as.numeric(dat[[COL$se]])
    ),
    eaf = suppressWarnings(
      as.numeric(dat[[COL$eaf]])
    ),
    pval = suppressWarnings(
      as.numeric(dat[[COL$pval]])
    ),
    samplesize = suppressWarnings(
      as.numeric(dat[[COL$N]])
    ),
    stringsAsFactors = FALSE
  )
  
  out$CHR <- trimws(out$CHR)
  out$SNP <- trimws(out$SNP)
  
  cat(trait, "标准化数据:", nrow(out), "\n")
  
  out
}

ihd <- standardize_gwas(ihd_raw, "IHD")
iga <- standardize_gwas(iga_raw, "IgA")

# ------------------------------------------------------------
# 2.3 提取 chr19 ± 1 Mb
# ------------------------------------------------------------

extract_region <- function(dat) {
  
  dat %>%
    filter(
      CHR == as.character(chr_target),
      POS >= region_start,
      POS <= region_end
    )
}

ihd_region <- extract_region(ihd)
iga_region <- extract_region(iga)

cat("IHD 区域 SNP 数:", nrow(ihd_region), "\n")
cat("IgA 区域 SNP 数:", nrow(iga_region), "\n")

# ------------------------------------------------------------
# 2.4 检查中心 SNP
# ------------------------------------------------------------

cat(
  "IHD 是否存在中心 SNP:",
  index_snp %in% ihd_region$SNP,
  "\n"
)

cat(
  "IgA 是否存在中心 SNP:",
  index_snp %in% iga_region$SNP,
  "\n"
)

#3. SNP 匹配、去重和等位基因协调
# ============================================================
# Step 3. SNP 匹配和等位基因协调
# ============================================================

# ------------------------------------------------------------
# 3.1 删除缺失和非法数据
# ------------------------------------------------------------

clean_gwas <- function(dat) {
  
  dat %>%
    filter(
      !is.na(SNP),
      SNP != "",
      !is.na(POS),
      is.finite(POS),
      !is.na(beta),
      is.finite(beta),
      !is.na(se),
      is.finite(se),
      se > 0,
      !is.na(EA),
      !is.na(OA),
      !is.na(eaf),
      eaf > 0,
      eaf < 1,
      !is.na(pval),
      pval >= 0,
      pval <= 1,
      !is.na(samplesize),
      samplesize > 0
    )
}

ihd_region <- clean_gwas(ihd_region)
iga_region <- clean_gwas(iga_region)

# ------------------------------------------------------------
# 3.2 去除重复 SNP
# 保留 P 值最小的一条记录
# ------------------------------------------------------------

deduplicate_snp <- function(dat, trait) {
  
  n_dup <- sum(duplicated(dat$SNP))
  
  if (n_dup > 0) {
    message(trait, " 存在重复 SNP 数量：", n_dup)
  }
  
  dat %>%
    arrange(pval) %>%
    distinct(SNP, .keep_all = TRUE)
}

ihd_region <- deduplicate_snp(ihd_region, "IHD")
iga_region <- deduplicate_snp(iga_region, "IgA")

# ------------------------------------------------------------
# 3.3 按 SNP 匹配
# ------------------------------------------------------------

dat_merge <- merge(
  ihd_region,
  iga_region,
  by = "SNP",
  suffixes = c("_IHD", "_IgA")
)

cat("共同 SNP 数:", nrow(dat_merge), "\n")

# ------------------------------------------------------------
# 3.4 检查两个文件中的染色体和位置是否一致
# ------------------------------------------------------------

dat_merge <- dat_merge %>%
  filter(
    CHR_IHD == CHR_IgA,
    POS_IHD == POS_IgA
  )

cat("坐标一致 SNP 数:", nrow(dat_merge), "\n")

# ------------------------------------------------------------
# 3.5 等位基因协调
# ------------------------------------------------------------

complement_allele <- function(x) {
  chartr("ACGT", "TGCA", x)
}

# 回文变异
is_palindromic <- function(ea, oa) {
  
  (ea == "A" & oa == "T") |
    (ea == "T" & oa == "A") |
    (ea == "C" & oa == "G") |
    (ea == "G" & oa == "C")
}

harmonise_dircoloc <- function(dat) {
  
  ea1 <- dat$EA_IHD
  oa1 <- dat$OA_IHD
  
  ea2 <- dat$EA_IgA
  oa2 <- dat$OA_IgA
  
  # 仅保留常规双等位单核苷酸变异
  is_snv <- (
    ea1 %in% c("A", "C", "G", "T") &
      oa1 %in% c("A", "C", "G", "T") &
      ea2 %in% c("A", "C", "G", "T") &
      oa2 %in% c("A", "C", "G", "T") &
      nchar(ea1) == 1 &
      nchar(oa1) == 1 &
      nchar(ea2) == 1 &
      nchar(oa2) == 1
  )
  
  pal <- is_palindromic(ea1, oa1) |
    is_palindromic(ea2, oa2)
  
  # 四种可能的等位基因关系
  direct <- ea1 == ea2 & oa1 == oa2
  
  swapped <- ea1 == oa2 & oa1 == ea2
  
  complement_direct <-
    ea1 == complement_allele(ea2) &
    oa1 == complement_allele(oa2)
  
  complement_swapped <-
    ea1 == complement_allele(oa2) &
    oa1 == complement_allele(ea2)
  
  # 是否需要翻转 IgA beta
  flip <- swapped | complement_swapped
  
  # 是否可以可靠协调
  valid <- is_snv &
    !pal &
    (
      direct |
        swapped |
        complement_direct |
        complement_swapped
    )
  
  dat$harmonise_status <- "Excluded"
  
  dat$harmonise_status[valid & (direct | complement_direct)] <-
    "Same orientation"
  
  dat$harmonise_status[valid & flip] <-
    "Flipped"
  
  # 记录翻转前的 beta
  dat$beta_IgA_original <- dat$beta_IgA
  
  # 翻转 beta
  dat$beta_IgA[valid & flip] <-
    -dat$beta_IgA[valid & flip]
  
  # 翻转后 IgA 的 EAF
  dat$eaf_IgA_original <- dat$eaf_IgA
  
  dat$eaf_IgA[valid & flip] <-
    1 - dat$eaf_IgA[valid & flip]
  
  list(
    data = dat[valid, ],
    audit = dat
  )
}

harm_result <- harmonise_dircoloc(dat_merge)

harmonised <- harm_result$data
harmonise_audit <- harm_result$audit

cat("等位基因协调后 SNP 数:", nrow(harmonised), "\n")

cat(
  "翻转 SNP 数:",
  sum(harmonised$harmonise_status == "Flipped"),
  "\n"
)

cat(
  "同方向 SNP 数:",
  sum(harmonised$harmonise_status == "Same orientation"),
  "\n"
)

cat(
  "排除 SNP 数:",
  sum(harmonise_audit$harmonise_status == "Excluded"),
  "\n"
)

if (nrow(harmonised) == 0) {
  stop("没有可用于分析的共同 SNP，请检查等位基因和坐标。")
}

# ------------------------------------------------------------
# 3.6 最终检查
# ------------------------------------------------------------

stopifnot(
  !anyDuplicated(harmonised$SNP),
  all(harmonised$se_IHD > 0),
  all(harmonised$se_IgA > 0),
  all(is.finite(harmonised$beta_IHD)),
  all(is.finite(harmonised$beta_IgA))
)

# 计算 MAF
harmonised$MAF_IHD <- pmin(
  harmonised$eaf_IHD,
  1 - harmonised$eaf_IHD
)

harmonised$MAF_IgA <- pmin(
  harmonised$eaf_IgA,
  1 - harmonised$eaf_IgA
)

# 保存协调后的数据
fwrite(
  harmonised,
  file.path(output_dir, "IHD_IgA_harmonised_SNPs.csv")
)

fwrite(
  harmonise_audit,
  file.path(output_dir, "IHD_IgA_harmonisation_audit.csv")
)

#4. 计算传统 coloc 和 DirColoc
# ============================================================
# Step 4. coloc 与 DirColoc 分析
# ============================================================

# ------------------------------------------------------------
# 4.1 提取样本量
# ------------------------------------------------------------

get_sample_size <- function(dat, trait) {
  
  N_vec <- unique(na.omit(dat$samplesize))
  
  if (length(N_vec) == 0) {
    stop(trait, " 没有有效 samplesize")
  }
  
  if (length(N_vec) > 1) {
    message(
      trait,
      " 存在多个样本量，采用最大值: ",
      max(N_vec)
    )
  }
  
  max(N_vec)
}

N_IHD <- get_sample_size(ihd, "IHD")
N_IgA <- get_sample_size(iga, "IgA")

cat("IHD 样本量:", N_IHD, "\n")
cat("IgA 样本量:", N_IgA, "\n")

# ------------------------------------------------------------
# 4.2 构建 coloc 输入数据
# ------------------------------------------------------------

ihd_form <- list(
  snp = harmonised$SNP,
  beta = harmonised$beta_IHD,
  varbeta = harmonised$se_IHD^2,
  MAF = harmonised$MAF_IHD,
  type = "cc",
  N = N_IHD
)

iga_form <- list(
  snp = harmonised$SNP,
  beta = harmonised$beta_IgA,
  varbeta = harmonised$se_IgA^2,
  MAF = harmonised$MAF_IgA,
  type = "cc",
  N = N_IgA
)

# ------------------------------------------------------------
# 4.3 运行传统 coloc
# ------------------------------------------------------------

cat("\n========== Running coloc.abf ==========\n")

coloc_res <- coloc::coloc.abf(
  dataset1 = ihd_form,
  dataset2 = iga_form,
  p1 = P1,
  p2 = P2,
  p12 = P12,
)

coloc_summary <- coloc_res$summary

print(coloc_summary)

# 提取传统 coloc 结果
PP_H0_coloc <- coloc_summary[["PP.H0.abf"]]
PP_H1_coloc <- coloc_summary[["PP.H1.abf"]]
PP_H2_coloc <- coloc_summary[["PP.H2.abf"]]
PP_H3_coloc <- coloc_summary[["PP.H3.abf"]]
PP_H4_coloc <- coloc_summary[["PP.H4.abf"]]

# ------------------------------------------------------------
# 4.4 运行 DirColoc
# ------------------------------------------------------------

cat("\n========== Running DirColoc ==========\n")

dircoloc_res <- DirColoc::dircoloc_abf(
  
  beta1 = harmonised$beta_IHD,
  se1 = harmonised$se_IHD,
  
  beta2 = harmonised$beta_IgA,
  se2 = harmonised$se_IgA,
  
  snp = harmonised$SNP,
  
  prior_sd1 = SD_PRIOR,
  prior_sd2 = SD_PRIOR,
  
  p1 = P1,
  p2 = P2,
  p12 = P12,
  
  direction_threshold = DIRECTION_THRESHOLD,
  sharing_threshold = SHARING_THRESHOLD
)

# 输出 DirColoc 结果
print(dircoloc_res)

dircoloc_summary <- dircoloc_res$summary

print(dircoloc_summary)

# ------------------------------------------------------------
# 4.5 提取 DirColoc 后验概率
# ------------------------------------------------------------

PP_H0_dir <- dircoloc_summary[["H0"]]
PP_H1_dir <- dircoloc_summary[["H1"]]
PP_H2_dir <- dircoloc_summary[["H2"]]
PP_H3_dir <- dircoloc_summary[["H3"]]

PP_H4C <- dircoloc_summary[["H4C"]]
PP_H4D <- dircoloc_summary[["H4D"]]

PP_H4_dir <- dircoloc_summary[["PP.H4"]]

QC <- dircoloc_summary[["Q.Concordant"]]
QD <- dircoloc_summary[["Q.Discordant"]]

direction_class <- dircoloc_res$direction

# ------------------------------------------------------------
# 4.6 检查两个方法的 PP.H4 是否一致
# ------------------------------------------------------------

PP4_difference <- abs(
  PP_H4_coloc - PP_H4_dir
)

cat("\n========== PP.H4 comparison ==========\n")

cat("coloc PP.H4:", PP_H4_coloc, "\n")
cat("DirColoc PP.H4:", PP_H4_dir, "\n")
cat("绝对差值:", PP4_difference, "\n")

if (PP4_difference < 1e-5) {
  
  cat("两个方法的 PP.H4 基本一致。\n")
  
} else {
  
  warning(
    "两个方法的 PP.H4 不一致，请检查 ABF、先验参数、SNP顺序和输入数据。"
  )
}

#5. 整理区域级结果
# ============================================================
# Step 5. 区域级结果整理
# ============================================================

regional_result <- data.frame(
  
  exposure = "IHD",
  outcome = "IgA",
  
  index_snp = index_snp,
  
  chromosome = chr_target,
  
  center_position = pos_target,
  
  region_start = region_start,
  
  region_end = region_end,
  
  nsnps = nrow(harmonised),
  
  # 传统 coloc
  coloc_PP_H0 = PP_H0_coloc,
  coloc_PP_H1 = PP_H1_coloc,
  coloc_PP_H2 = PP_H2_coloc,
  coloc_PP_H3 = PP_H3_coloc,
  coloc_PP_H4 = PP_H4_coloc,
  
  # DirColoc
  DirColoc_PP_H0 = PP_H0_dir,
  DirColoc_PP_H1 = PP_H1_dir,
  DirColoc_PP_H2 = PP_H2_dir,
  DirColoc_PP_H3 = PP_H3_dir,
  
  DirColoc_PP_H4 = PP_H4_dir,
  
  DirColoc_PP_H4C = PP_H4C,
  DirColoc_PP_H4D = PP_H4D,
  
  Q_Concordant = QC,
  Q_Discordant = QD,
  
  Direction = direction_class,
  
  PP4_difference = PP4_difference,
  
  stringsAsFactors = FALSE
)

print(regional_result)

fwrite(
  regional_result,
  file.path(
    output_dir,
    "IHD_IgA_DirColoc_regional_result.csv"
  )
)

#6. 输出 SNP 层面的方向性结果
# ============================================================
# Step 6. SNP-level results
# ============================================================

snp_result <- dircoloc_res$snp_results

# 合并位置信息和等位基因信息
snp_result <- merge(
  
  snp_result,
  
  harmonised %>%
    select(
      SNP,
      CHR_IHD,
      POS_IHD,
      EA_IHD,
      OA_IHD,
      EA_IgA,
      OA_IgA,
      eaf_IHD,
      eaf_IgA,
      harmonise_status
    ),
  
  by = "SNP"
)

# 排序：按照 SNP 的 H4 条件后验权重
snp_result <- snp_result %>%
  arrange(desc(SNP.PP.H4))

print(head(snp_result, 20))

# 输出全部 SNP 结果
fwrite(
  snp_result,
  file.path(
    output_dir,
    "IHD_IgA_DirColoc_SNP_results.csv"
  )
)

#7. 数学一致性检查和最终 QC 报告
# ============================================================
# Step 7. 数学一致性检查
# ============================================================

# 7.1 区域后验概率之和
pp_sum <- sum(
  dircoloc_summary[c(
    "H0", "H1", "H2", "H3", "H4C", "H4D"
  )]
)

# 7.2 方向概率之和
direction_sum <- QC + QD

# 7.3 H4 分解是否正确
h4_sum <- PP_H4C + PP_H4D

# 7.4 SNP 权重之和
weight_sum <- sum(snp_result$SNP.PP.H4)

# 7.5 SNP 层面贡献是否等于区域结果
snp_h4c_sum <- sum(snp_result$PP.H4C.SNP)
snp_h4d_sum <- sum(snp_result$PP.H4D.SNP)

qc_result <- data.frame(
  check = c(
    "Regional posterior sum",
    "Concordant + discordant probability",
    "PP.H4C + PP.H4D = PP.H4",
    "SNP conditional weights sum",
    "SNP PP.H4C contributions",
    "SNP PP.H4D contributions"
  ),
  observed = c(
    pp_sum,
    direction_sum,
    h4_sum,
    weight_sum,
    snp_h4c_sum,
    snp_h4d_sum
  ),
  expected = c(
    1,
    1,
    PP_H4_dir,
    1,
    PP_H4C,
    PP_H4D
  )
)

qc_result$absolute_difference <- abs(
  qc_result$observed - qc_result$expected
)

qc_result$pass <- qc_result$absolute_difference < 1e-8

print(qc_result)

fwrite(
  qc_result,
  file.path(output_dir, "DirColoc_QC_checks.csv")
)

if (!all(qc_result$pass)) {
  warning("部分数学一致性检查未通过，请检查计算结果。")
}

# ------------------------------------------------------------
# 7.6 中心 SNP 检查
# ------------------------------------------------------------

index_snp_present <- index_snp %in% harmonised$SNP

cat(
  "\n中心 SNP 是否进入最终分析:",
  index_snp_present,
  "\n"
)

# ------------------------------------------------------------
# 7.7 保存 RDS 完整对象
# ------------------------------------------------------------

saveRDS(
  list(
    coloc = coloc_res,
    DirColoc = dircoloc_res,
    regional_result = regional_result,
    snp_result = snp_result,
    harmonised_data = harmonised,
    qc_result = qc_result
  ),
  file = file.path(
    output_dir,
    "IHD_IgA_DirColoc_complete_results.rds"
  )
)

# ------------------------------------------------------------
# 7.8 保存文本报告
# ------------------------------------------------------------

report <- c(
  "============================================",
  "IHD vs IgA: DirColoc analysis report",
  "============================================",
  paste("Index SNP:", index_snp),
  paste("Region: chr19:", region_start, "-", region_end),
  paste("Genome build: hg19"),
  paste("IHD original regional SNPs:", nrow(ihd_region)),
  paste("IgA original regional SNPs:", nrow(iga_region)),
  paste("Harmonised SNPs:", nrow(harmonised)),
  paste("Index SNP retained:", index_snp_present),
  "",
  "Traditional coloc:",
  paste("PP.H4:", PP_H4_coloc),
  "",
  "DirColoc:",
  paste("PP.H4:", PP_H4_dir),
  paste("PP.H4C:", PP_H4C),
  paste("PP.H4D:", PP_H4D),
  paste("Q.Concordant:", QC),
  paste("Q.Discordant:", QD),
  paste("Direction:", direction_class),
  "",
  paste("PP.H4 difference:", PP4_difference),
  "",
  "Mathematical QC:",
  paste(capture.output(print(qc_result)), collapse = "\n")
)

writeLines(
  report,
  file.path(output_dir, "DirColoc_analysis_report.txt")
)

cat("\n============================================\n")
cat("IHD vs IgA DirColoc 分析完成！\n")
cat("结果目录:", output_dir, "\n")
cat("============================================\n")




#导出共享snp用于 Dircoloc 软件测试
# ============================================================
# Step 3.7 分别导出两个性状共同拥有的 SNP
# ============================================================

# 1. 检查共同 SNP 数量
cat("\n========== Shared SNP extraction ==========\n")

cat("共同 SNP 数量：", nrow(harmonised), "\n")

# 预期数量检查
if (nrow(harmonised) != 2070) {
  warning(
    "当前共同 SNP 数量不是 2070，请检查数据筛选过程。"
  )
}

# 2. 提取 IHD 数据
# IHD 的效应等位基因作为统一参考方向

IHD_shared <- data.frame(
  SNP = harmonised$SNP,
  CHR = harmonised$CHR_IHD,
  POS = harmonised$POS_IHD,
  
  EA = harmonised$EA_IHD,
  OA = harmonised$OA_IHD,
  
  beta = harmonised$beta_IHD,
  se = harmonised$se_IHD,
  
  eaf = harmonised$eaf_IHD,
  MAF = harmonised$MAF_IHD,
  
  pval = harmonised$pval_IHD,
  samplesize = harmonised$samplesize_IHD,
  
  trait = "IHD",
  
  stringsAsFactors = FALSE
)

# 3. 提取 IgA 数据
# beta 和 eaf 使用已经协调后的数值
# EA/OA 统一采用 IHD 的效应等位基因方向

IgA_shared <- data.frame(
  SNP = harmonised$SNP,
  CHR = harmonised$CHR_IHD,
  POS = harmonised$POS_IHD,
  
  EA = harmonised$EA_IHD,
  OA = harmonised$OA_IHD,
  
  beta = harmonised$beta_IgA,
  se = harmonised$se_IgA,
  
  eaf = harmonised$eaf_IgA,
  MAF = harmonised$MAF_IgA,
  
  pval = harmonised$pval_IgA,
  samplesize = harmonised$samplesize_IgA,
  
  # 保留原始等位基因信息，方便追溯
  EA_original = harmonised$EA_IgA,
  OA_original = harmonised$OA_IgA,
  
  beta_original = harmonised$beta_IgA_original,
  eaf_original = harmonised$eaf_IgA_original,
  
  harmonise_status = harmonised$harmonise_status,
  
  trait = "IgA",
  
  stringsAsFactors = FALSE
)

# 4. 按 SNP 顺序检查两个文件是否完全对应
stopifnot(
  nrow(IHD_shared) == nrow(IgA_shared),
  identical(IHD_shared$SNP, IgA_shared$SNP),
  !anyDuplicated(IHD_shared$SNP),
  !anyDuplicated(IgA_shared$SNP)
)

# 5. 分别输出 CSV 文件
fwrite(
  IHD_shared,
  file.path(
    output_dir,
    "IHD_shared_2070_SNPs.csv"
  )
)

fwrite(
  IgA_shared,
  file.path(
    output_dir,
    "IgA_shared_2070_SNPs.csv"
  )
)

# 6. 额外输出共同 SNP ID 列表
fwrite(
  data.frame(SNP = harmonised$SNP),
  file.path(
    output_dir,
    "IHD_IgA_shared_SNP_IDs.csv"
  )
)

# 7. 输出检查报告
cat("\n========== Export completed ==========\n")

cat("IHD SNP 数量：", nrow(IHD_shared), "\n")
cat("IgA SNP 数量：", nrow(IgA_shared), "\n")

cat(
  "两个文件 SNP 是否完全一致：",
  identical(IHD_shared$SNP, IgA_shared$SNP),
  "\n"
)

cat("输出目录：", output_dir, "\n")








































#可视化结果
#1. 加载包及读取数据
# ============================================================
# 0. Packages
# ============================================================

library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(scales)

# ============================================================
# 1. Input and output directories
# ============================================================

input_dir <- "/media/DS1/zhangjh/2026_11_26_Dircoloc/output/DirColoc/IHD_vs_IgA_rs56254331"

output_dir <- file.path(
  input_dir,
  "IHD_IgA_visualization"
)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# ============================================================
# 2. Read results
# ============================================================

regional <- fread(
  file.path(
    input_dir,
    "IHD_IgA_DirColoc_regional_result.csv"
  )
)

snp <- fread(
  file.path(
    input_dir,
    "IHD_IgA_DirColoc_SNP_results.csv"
  )
)

qc <- fread(
  file.path(
    input_dir,
    "DirColoc_QC_checks.csv"
  )
)

# Basic checks
stopifnot(
  nrow(regional) == 1,
  nrow(snp) == 2070,
  all(c(
    "SNP.PP.H4",
    "Q.Concordant",
    "Q.Discordant",
    "PP.H4C.SNP",
    "PP.H4D.SNP"
  ) %in% colnames(snp))
)

# Sort SNPs by conditional posterior probability
snp <- snp %>%
  arrange(desc(SNP.PP.H4)) %>%
  mutate(
    SNP_rank = row_number(),
    Cumulative_PP = cumsum(SNP.PP.H4)
  )

# Extract regional posterior probabilities
r <- regional[1, ]

cat("Number of harmonised SNPs:", nrow(snp), "\n")
cat("Coloc PP.H4:", r$coloc_PP_H4, "\n")
cat("DirColoc PP.H4:", r$DirColoc_PP_H4, "\n")
cat("DirColoc direction:", r$Direction, "\n")

#2.Figure A：两种方法的假设后验概率比较
# ============================================================
# Figure A. Hypothesis posterior comparison
# ============================================================
hyp_coloc <- data.frame(
  Method = "coloc",
  Hypothesis = c("H0", "H1", "H2", "H3", "H4"),
  PP = as.numeric(unlist(
    r[, c(
      "coloc_PP_H0",
      "coloc_PP_H1",
      "coloc_PP_H2",
      "coloc_PP_H3",
      "coloc_PP_H4"
    )]
  ))
)

hyp_dircoloc <- data.frame(
  Method = "DirColoc",
  Hypothesis = c(
    "H0", "H1", "H2", "H3", "H4C", "H4D"
  ),
  PP = as.numeric(unlist(
    r[, c(
      "DirColoc_PP_H0",
      "DirColoc_PP_H1",
      "DirColoc_PP_H2",
      "DirColoc_PP_H3",
      "DirColoc_PP_H4C",
      "DirColoc_PP_H4D"
    )]
  ))
)

hyp_all <- bind_rows(
  hyp_coloc,
  hyp_dircoloc
)

hyp_all$Hypothesis <- factor(
  hyp_all$Hypothesis,
  levels = c("H0", "H1", "H2", "H3", "H4", "H4C", "H4D")
)

pA <- ggplot(
  hyp_all,
  aes(
    x = Hypothesis,
    y = PP,
    fill = Hypothesis
  )
) +
  geom_col(
    width = 0.7,
    colour = "black",
    linewidth = 0.2
  ) +
  facet_wrap(
    ~Method,
    ncol = 1,
    scales = "free_x"
  ) +
  scale_y_log10(
    labels = label_scientific(),
    expand = expansion(mult = c(0.05, 0.15))
  ) +
  labs(
    x = NULL,
    y = "Posterior probability (log10 scale)",
    title = "A. Posterior probability of colocalization hypotheses"
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "none",
    strip.text = element_text(
      size = 13,
      face = "bold"
    ),
    axis.text = element_text(
      colour = "black"
    ),
    plot.title = element_text(
      face = "bold"
    )
  )
pA
ggsave(
  file.path(output_dir, "Figure_A_hypothesis_comparison.pdf"),
  pA,
  width = 7,
  height = 7
)



3. Figure B：DirColoc 的方向性分解
这是最能体现 DirColoc 创新性的图。
# ============================================================
# Figure B. H4 direction decomposition
# ============================================================

direction_df <- data.frame(
  Direction = c(
    "Concordant",
    "Discordant"
  ),
  PP = c(
    r$DirColoc_PP_H4C,
    r$DirColoc_PP_H4D
  )
)

direction_df$Direction <- factor(
  direction_df$Direction,
  levels = c("Concordant", "Discordant")
)

pB <- ggplot(
  direction_df,
  aes(
    x = Direction,
    y = PP,
    fill = Direction
  )
) +
  geom_col(
    width = 0.6,
    colour = "black",
    linewidth = 0.25
  ) +
  geom_text(
    aes(
      label = sprintf("%.4g", PP)
    ),
    vjust = -0.6,
    size = 4
  ) +
  scale_fill_manual(
    values = c(
      Concordant = "#3B9B79",
      Discordant = "#C95D63"
    )
  ) +
  scale_y_log10(
    limits = c(1e-18, 2),
    labels = label_scientific()
  ) +
  labs(
    x = NULL,
    y = "Posterior probability (log10 scale)",
    title = "B. Directional decomposition of PP.H4"
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "none",
    axis.text = element_text(colour = "black"),
    plot.title = element_text(face = "bold")
  )
pB

4. Figure C：coloc 与 DirColoc 的 PP.H4 比较
这里建议用点图，而不是普通柱状图。

因为两个数值几乎完全一致，柱状图容易造成视觉误导。
# ============================================================
# Figure C. PP.H4 comparison
# ============================================================

pp4_df <- data.frame(
  Method = c(
    "coloc",
    "DirColoc"
  ),
  PP_H4 = c(
    r$coloc_PP_H4,
    r$DirColoc_PP_H4
  )
)

pC <- ggplot(
  pp4_df,
  aes(
    x = PP_H4,
    y = Method,
    colour = Method
  )
) +
  geom_point(
    size = 4
  ) +
  geom_text_repel(
    aes(
      label = sprintf("%.8f", PP_H4)
    ),
    nudge_y = 0.18,
    size = 3.5,
    show.legend = FALSE
  ) +
  scale_colour_manual(
    values = c(
      coloc = "#3977A8",
      DirColoc = "#C95D63"
    )
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "Posterior probability PP.H4",
    y = NULL,
    title = "C. Comparison of shared-causal-variant evidence"
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "none",
    axis.text = element_text(colour = "black"),
    plot.title = element_text(face = "bold")
  )

pC


Figure D：两个性状的 SNP 效应方向散点图
重点推荐
这张图非常适合突出 DirColoc 的方向性价值。

横轴：IHD beta。

纵轴：IgA beta。

颜色：Q.Discordant。

大小：SNP.PP.H4。
# ============================================================
# Figure D. Effect direction scatter plot
# ============================================================

top3 <- snp %>%
  slice_max(
    SNP.PP.H4,
    n = 3,
    with_ties = FALSE
  )

pD <- ggplot(
  snp,
  aes(
    x = beta1,
    y = beta2
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    colour = "grey50"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    colour = "grey50"
  ) +
  geom_point(
    aes(
      size = SNP.PP.H4,
      colour = Q.Discordant
    ),
    alpha = 0.75
  ) +
  geom_point(
    data = top3,
    shape = 21,
    fill = NA,
    colour = "black",
    size = 4,
    stroke = 0.8
  ) +
  geom_text_repel(
    data = top3,
    aes(label = SNP),
    size = 3.5,
    max.overlaps = Inf
  ) +
  scale_colour_viridis_c(
    option = "C",
    limits = c(0, 1),
    name = "Discordant\nprobability"
  ) +
  scale_size_continuous(
    range = c(1, 8),
    name = "SNP.PP.H4"
  ) +
  labs(
    x = "IHD effect estimate (beta)",
    y = "IgA effect estimate (beta)",
    title = "D. Cross-trait genetic effect direction"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black")
  )
pD



Figure E：SNP 区域后验权重分布
# ============================================================
# Figure E. Regional SNP posterior distribution
# ============================================================

pE <- ggplot(
  snp,
  aes(
    x = POS_IHD,
    y = SNP.PP.H4
  )
) +
  geom_point(
    aes(
      colour = Q.Discordant
    ),
    size = 1.6,
    alpha = 0.75
  ) +
  geom_vline(
    xintercept = 41826020,
    linetype = 2,
    colour = "black"
  ) +
  geom_text_repel(
    data = top3,
    aes(label = SNP),
    size = 3.2,
    max.overlaps = Inf
  ) +
  scale_y_log10(
    labels = label_scientific()
  ) +
  scale_colour_viridis_c(
    option = "C",
    limits = c(0, 1),
    name = "Discordant\nprobability"
  ) +
  labs(
    x = "Genomic position (hg19)",
    y = "SNP.PP.H4 (log10 scale)",
    title = "E. Regional distribution of shared-causal SNP weights"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black")
  )
pE

Figure F：SNP 累积后验概率
这张图可以展示 95% credible set 的大小。
# ============================================================
# Figure F. Cumulative posterior probability
# ============================================================

credible_n <- which(
  snp$Cumulative_PP >= 0.95
)[1]

credible_set <- snp %>%
  slice_head(
    n = credible_n
  )

pF <- ggplot(
  snp,
  aes(
    x = SNP_rank,
    y = Cumulative_PP
  )
) +
  geom_line(
    linewidth = 0.8
  ) +
  geom_hline(
    yintercept = 0.95,
    linetype = 2,
    colour = "red"
  ) +
  geom_vline(
    xintercept = credible_n,
    linetype = 2,
    colour = "blue"
  ) +
  geom_point(
    data = credible_set,
    size = 2
  ) +
  annotate(
    "text",
    x = credible_n + 20,
    y = 0.90,
    label = paste0(
      "95% credible set: ",
      credible_n,
      " SNPs"
    ),
    hjust = 0
  ) +
  scale_y_continuous(
    limits = c(0, 1.02),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "SNP rank",
    y = "Cumulative posterior probability",
    title = "F. Cumulative posterior probability of shared causal variants"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold")
  )

pF

8. Figure G：核心 SNP 的双性状效应森林图
# ============================================================
# Figure G. Effect-size forest plot
# ============================================================

top10 <- snp %>%
  slice_max(
    SNP.PP.H4,
    n = 10,
    with_ties = FALSE
  ) %>%
  mutate(
    SNP = factor(
      SNP,
      levels = rev(SNP)
    )
  )

top10_long <- bind_rows(
  
  top10 %>%
    transmute(
      SNP,
      beta = beta1,
      se = se1,
      trait = "IHD",
      SNP.PP.H4
    ),
  
  top10 %>%
    transmute(
      SNP,
      beta = beta2,
      se = se2,
      trait = "IgA",
      SNP.PP.H4
    )
  
) %>%
  mutate(
    lower = beta - 1.96 * se,
    upper = beta + 1.96 * se
  )

pG <- ggplot(
  top10_long,
  aes(
    x = SNP,
    y = beta,
    colour = trait
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    colour = "grey40"
  ) +
  geom_pointrange(
    aes(
      ymin = lower,
      ymax = upper
    ),
    linewidth = 0.5
  ) +
  coord_flip() +
  facet_wrap(
    ~trait,
    scales = "free_x"
  ) +
  scale_colour_manual(
    values = c(
      IHD = "#3977A8",
      IgA = "#C95D63"
    )
  ) +
  labs(
    x = NULL,
    y = "Effect estimate (beta, 95% CI)",
    title = "G. Effect estimates of top shared-causal SNPs"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black")
  )
pG















