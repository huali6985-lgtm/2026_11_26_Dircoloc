


# (4) 绘图------
library(data.table)
library(ggplot2)
library(ggrepel)
library(scales)

#--------------------------------------------------
# 1. 定义性状
#--------------------------------------------------

renal_traits <- c(
  "ARF", "ATIN", "BUN", "CKDIII", "CKDIV", "CRF",
  "eGFRcr_cys", "ESRD", "GD", "IgA", "KSD", "RF", "SCr"
)


cardio_traits <- c(
  "AFfinngen", "AMI", "AP", "Arrhythmia", "AS", "AVB",
  "CHD", "CM", "DBP", "HFfinngen", "HTN", "ICH",
  "IHD", "IS", "LBBB", "MI", "NICM", "PHLEBITIS",
  "PVD", "SAH", "SBP", "STROKE", "TIA", "VHD",
  "VTEfinngen"
)


#--------------------------------------------------
# 2. 读取数据
#--------------------------------------------------

plot_dat <- fread(
  "/media/DS1/zhangjh/202606_GWAS/output/SMR/pleio2_coloc_result.txt"
)


#--------------------------------------------------
# 3. 方向标准化
#--------------------------------------------------

# cardiovascular -> renal
plot_dat[
  exposure %in% cardio_traits &
    outcome %in% renal_traits,
  `:=`(
    cardiovascular_PPH4 = exposure_coloc_PP.H4,
    renal_PPH4 = outcome_coloc_PP.H4
  )
]

# renal -> cardiovascular
plot_dat[
  exposure %in% renal_traits &
    outcome %in% cardio_traits,
  `:=`(
    cardiovascular_PPH4 = outcome_coloc_PP.H4,
    renal_PPH4 = exposure_coloc_PP.H4
  )
]


#--------------------------------------------------
# 4. 去掉无法标准化的记录
#--------------------------------------------------

plot_dat <- plot_dat[
  !is.na(cardiovascular_PPH4) &
    !is.na(renal_PPH4)
]


#--------------------------------------------------
# 5. 标记双共定位
#--------------------------------------------------

plot_dat[
  ,
  coloc_group := ifelse(
    cardiovascular_PPH4 >= 0.7 &
      renal_PPH4 >= 0.7,
    "Colocalized",
    "Background"
  )
]


#--------------------------------------------------
# 6. 处理P值
#--------------------------------------------------

# 防止P值为0导致 -log10 = Inf
plot_dat[
  ,
  SMR_logP := -log10(pmax(p_SMR, 1e-300))
]

plot_dat[
  ,
  HEIDI_logP := -log10(pmax(p_HEIDI, 1e-300))
]


#--------------------------------------------------
# 7. 排序
#    SMR显著性强的点最后画，避免被覆盖
#--------------------------------------------------

plot_dat <- plot_dat[
  order(SMR_logP)
]


#--------------------------------------------------
# 8. 自定义分段坐标
#
# 0-0.7   -> 占25%
# 0.7-1.0 -> 占75%
#--------------------------------------------------

compress_07_trans <- scales::trans_new(
  
  name = "compress_07",
  
  transform = function(x) {
    
    ifelse(
      x <= 0.7,
      
      # 0-0.7 映射到 0-0.25
      x * (0.25 / 0.70),
      
      # 0.7-1 映射到 0.25-1
      0.25 + (x - 0.7) * (0.75 / 0.30)
    )
  },
  
  inverse = function(x) {
    
    ifelse(
      x <= 0.25,
      
      # 0-0.25 映射回 0-0.7
      x * (0.70 / 0.25),
      
      # 0.25-1 映射回 0.7-1
      0.70 + (x - 0.25) * (0.30 / 0.75)
    )
  },
  
  domain = c(0, 1)
)


#--------------------------------------------------
# 9. 绘图
#--------------------------------------------------

p <- ggplot(
  plot_dat,
  aes(
    x = cardiovascular_PPH4,
    y = renal_PPH4
  )
) +
  
  #------------------------------------------------
# 0.7阈值线
#------------------------------------------------

geom_vline(
  xintercept = 0.7,
  linetype = "dashed",
  color = "grey40",
  linewidth = 0.8
) +
  
  geom_hline(
    yintercept = 0.7,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.8
  ) +
  
  #------------------------------------------------
# 背景点
#------------------------------------------------

geom_point(
  data = plot_dat[coloc_group == "Background"],
  aes(
    size = HEIDI_logP
  ),
  shape = 21,
  fill = "grey80",
  color = "grey60",
  stroke = 0.8,
  alpha = 0.50
) +
  
  #------------------------------------------------
# 双共定位点
#------------------------------------------------

geom_point(
  data = plot_dat[coloc_group == "Colocalized"],
  aes(
    color = SMR_logP,
    size = HEIDI_logP
  ),
  alpha = 0.85
) +
  
  #------------------------------------------------
# 颜色
#------------------------------------------------

scale_color_gradient(
  low = "#5B8DB8",
  high = "#E39A4A",
  name = "-log10(SMR P)"
) +
  
  #------------------------------------------------
# 点大小
#------------------------------------------------

scale_size_continuous(
  range = c(2.5, 8),
  name = "-log10(HEIDI P)"
) +
  
  #------------------------------------------------
# X轴
#
# 关键修改：
# 压缩区域不要放太多刻度
#------------------------------------------------

scale_x_continuous(
  trans = compress_07_trans,
  limits = c(0, 1),
  
  breaks = c(
    0,
    0.3,
    0.7,
    0.8,
    0.9,
    1.0
  ),
  
  labels = c(
    "0",
    "0.3",
    "0.7",
    "0.8",
    "0.9",
    "1.0"
  ),
  
  minor_breaks = NULL,
  
  expand = expansion(
    mult = c(0.01, 0.06)
  )
) +
  
  #------------------------------------------------
# Y轴
#------------------------------------------------

scale_y_continuous(
  trans = compress_07_trans,
  limits = c(0, 1),
  
  breaks = c(
    0,
    0.3,
    0.7,
    0.8,
    0.9,
    1.0
  ),
  
  labels = c(
    "0",
    "0.3",
    "0.7",
    "0.8",
    "0.9",
    "1.0"
  ),
  
  minor_breaks = NULL,
  
  expand = expansion(
    mult = c(0.01, 0.06)
  )
) +
  
  #------------------------------------------------
# 坐标轴标题
#------------------------------------------------

labs(
  x = "Cardiovascular PP.H4",
  y = "Renal PP.H4"
) +
  
  #------------------------------------------------
# 主题
#------------------------------------------------

theme_classic(
  base_size = 16
) +
  
  theme(
    
    axis.title.x = element_text(
      size = 18,
      margin = margin(t = 8)
    ),
    
    axis.title.y = element_text(
      size = 18,
      margin = margin(r = 8)
    ),
    
    axis.text.x = element_text(
      size = 14
    ),
    
    axis.text.y = element_text(
      size = 14
    ),
    
    axis.ticks = element_line(
      linewidth = 0.7
    ),
    
    axis.line = element_line(
      linewidth = 0.8
    ),
    
    legend.title = element_text(
      size = 15
    ),
    
    legend.text = element_text(
      size = 12
    ),
    
    legend.key.height = unit(
      0.7,
      "cm"
    ),
    
    plot.margin = margin(
      t = 10,
      r = 20,
      b = 10,
      l = 10
    )
  )


#--------------------------------------------------
# 10. 显示
#--------------------------------------------------

p
ggsave(
  filename = "/media/DS1/zhangjh/202606_GWAS/output/SMR/cardiorenal_gwas_eQTL_coloc_plot2.pdf",
  p,
  width = 8,
  height = 6,
  units = "in"
)

























# (4) 绘图------
library(data.table)
library(ggplot2)
library(ggrepel)
library(scales)

#--------------------------------------------------
# 1. 定义性状
#--------------------------------------------------

renal_traits <- c(
  "ARF", "ATIN", "BUN", "CKDIII", "CKDIV", "CRF",
  "eGFRcr_cys", "ESRD", "GD", "IgA", "KSD", "RF", "SCr"
)

cardio_traits <- c(
  "AFfinngen", "AMI", "AP", "Arrhythmia", "AS", "AVB",
  "CHD", "CM", "DBP", "HFfinngen", "HTN", "ICH",
  "IHD", "IS", "LBBB", "MI", "NICM", "PHLEBITIS",
  "PVD", "SAH", "SBP", "STROKE", "TIA", "VHD",
  "VTEfinngen"
)


#--------------------------------------------------
# 2. 读取数据
#--------------------------------------------------

plot_dat <- fread(
  "/media/DS1/zhangjh/202606_GWAS/output/SMR/pleio2_coloc_result.txt"
)


#--------------------------------------------------
# 3. 方向标准化
#--------------------------------------------------

# cardiovascular -> renal
plot_dat[
  exposure %in% cardio_traits &
    outcome %in% renal_traits,
  `:=`(
    cardiovascular_PPH4 = exposure_coloc_PP.H4,
    renal_PPH4 = outcome_coloc_PP.H4
  )
]

# renal -> cardiovascular
plot_dat[
  exposure %in% renal_traits &
    outcome %in% cardio_traits,
  `:=`(
    cardiovascular_PPH4 = outcome_coloc_PP.H4,
    renal_PPH4 = exposure_coloc_PP.H4
  )
]


#--------------------------------------------------
# 4. 去掉无法标准化或P值缺失的记录
#--------------------------------------------------

plot_dat <- plot_dat[
  !is.na(cardiovascular_PPH4) &
    !is.na(renal_PPH4) &
    !is.na(p_SMR) &
    !is.na(p_HEIDI)
]


#--------------------------------------------------
# 5. 标记双共定位
#--------------------------------------------------

plot_dat[
  ,
  coloc_group := ifelse(
    cardiovascular_PPH4 >= 0.7 &
      renal_PPH4 >= 0.7,
    "Colocalized",
    "Background"
  )
]


#--------------------------------------------------
# 6. HEIDI状态
#
# p_HEIDI > 0.05  = Pass
# p_HEIDI <= 0.05 = Fail
#--------------------------------------------------

plot_dat[
  ,
  HEIDI_status := ifelse(
    p_HEIDI > 0.05,
    "HEIDI P > 0.05",
    "HEIDI P ≤ 0.05"
  )
]

plot_dat[
  ,
  HEIDI_status := factor(
    HEIDI_status,
    levels = c(
      "HEIDI P > 0.05",
      "HEIDI P ≤ 0.05"
    )
  )
]


#--------------------------------------------------
# 7. SMR显著性
#
# P越小 -> -log10(P)越大 -> 圆圈越大
#--------------------------------------------------

plot_dat[
  ,
  SMR_logP := -log10(
    pmax(p_SMR, 1e-300)
  )
]


#--------------------------------------------------
# 8. 排序
# 小点先画，大点后画
#--------------------------------------------------

plot_dat <- plot_dat[
  order(SMR_logP)
]


#--------------------------------------------------
# 9. 三段坐标比例
#
# 0 - 0.70     占15%
# 0.70 - 0.99  占45%
# 0.99 - 1.00  占40%
#--------------------------------------------------

part1 <- 0.15
part2 <- 0.45
part3 <- 0.40


#--------------------------------------------------
# 10. 自定义三段式坐标变换
#--------------------------------------------------

compress_3part_trans <- scales::trans_new(
  
  name = "compress_3part",
  
  transform = function(x) {
    
    ifelse(
      x <= 0.70,
      
      # 0 - 0.70 -> 0 - 0.15
      x / 0.70 * part1,
      
      ifelse(
        x <= 0.99,
        
        # 0.70 - 0.99 -> 0.15 - 0.60
        part1 +
          (x - 0.70) / 0.29 * part2,
        
        # 0.99 - 1.00 -> 0.60 - 1.00
        part1 + part2 +
          (x - 0.99) / 0.01 * part3
      )
    )
  },
  
  
  inverse = function(x) {
    
    ifelse(
      x <= part1,
      
      # 第一段反变换
      x / part1 * 0.70,
      
      ifelse(
        x <= part1 + part2,
        
        # 第二段反变换
        0.70 +
          (x - part1) / part2 * 0.29,
        
        # 第三段反变换
        0.99 +
          (x - part1 - part2) / part3 * 0.01
      )
    )
  },
  
  domain = c(0, 1)
)


#--------------------------------------------------
# 11. 提取需要标注的TGFB1
# 只标注双共定位的TGFB1
#--------------------------------------------------

TGFB1_dat <- plot_dat[
  Gene == "TGFB1" &
    coloc_group == "Colocalized"
]


#--------------------------------------------------
# 12. 绘图
#--------------------------------------------------

p <- ggplot(
  plot_dat,
  aes(
    x = cardiovascular_PPH4,
    y = renal_PPH4
  )
) +
  
  #------------------------------------------------
# 0.7阈值线
#------------------------------------------------

geom_vline(
  xintercept = 0.7,
  linetype = "dashed",
  color = "grey40",
  linewidth = 0.8
) +
  
  geom_hline(
    yintercept = 0.7,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.8
  ) +
  
  #------------------------------------------------
# 背景点
#------------------------------------------------

geom_point(
  data = plot_dat[coloc_group == "Background"],
  aes(
    size = SMR_logP
  ),
  shape = 21,
  fill = "grey80",
  color = "black",
  stroke = 0.4,
  alpha = 0.45
) +
  
  #------------------------------------------------
# 双共定位点
#
# 颜色 = HEIDI状态
# 大小 = -log10(SMR P)
#------------------------------------------------

geom_point(
  data = plot_dat[coloc_group == "Colocalized"],
  aes(
    fill = HEIDI_status,
    size = SMR_logP
  ),
  shape = 21,
  color = "black",
  stroke = 0.5,
  alpha = 0.90
) +
  
  #------------------------------------------------
# 标注TGFB1
#------------------------------------------------

geom_text_repel(
  data = TGFB1_dat,
  aes(
    x = cardiovascular_PPH4,
    y = renal_PPH4,
    label = Gene
  ),
  
  inherit.aes = FALSE,
  
  size = 4.5,
  fontface = "italic",
  color = "black",
  
  box.padding = 0.5,
  point.padding = 0.5,
  
  min.segment.length = 0,
  
  segment.color = "black",
  segment.linewidth = 0.5,
  
  max.overlaps = Inf,
  
  seed = 123
) +
  
  #------------------------------------------------
# HEIDI颜色
#------------------------------------------------

scale_fill_manual(
  values = c(
    "HEIDI P > 0.05" = "#4C78A8",
    "HEIDI P ≤ 0.05" = "#E07B54"
  ),
  name = "HEIDI test",
  drop = FALSE
) +
  
  #------------------------------------------------
# 点大小 = -log10(SMR P)
#------------------------------------------------

scale_size_continuous(
  range = c(2.5, 8),
  name = "-log10(SMR P)"
) +
  
  #------------------------------------------------
# X轴
#
# 三段：
# 0-0.70
# 0.70-0.99
# 0.99-1.00
#
# 去掉0.4和0.95
#------------------------------------------------

scale_x_continuous(
  trans = compress_3part_trans,
  limits = c(0, 1),
  
  breaks = c(
    0,
    0.7,
    0.8,
    0.9,
    0.99,
    0.995,
    1.00
  ),
  
  labels = c(
    "0",
    "0.7",
    "0.8",
    "0.9",
    "0.99",
    "0.995",
    "1.0"
  ),
  
  minor_breaks = NULL,
  
  expand = expansion(
    mult = c(0.01, 0.05)
  )
) +
  
  #------------------------------------------------
# Y轴
#------------------------------------------------

scale_y_continuous(
  trans = compress_3part_trans,
  limits = c(0, 1),
  
  breaks = c(
    0,
    0.7,
    0.8,
    0.9,
    0.99,
    0.995,
    1.00
  ),
  
  labels = c(
    "0",
    "0.7",
    "0.8",
    "0.9",
    "0.99",
    "0.995",
    "1.0"
  ),
  
  minor_breaks = NULL,
  
  expand = expansion(
    mult = c(0.01, 0.05)
  )
) +
  
  #------------------------------------------------
# 坐标轴标题
#------------------------------------------------

labs(
  x = "Cardiovascular PP.H4",
  y = "Renal PP.H4"
) +
  
  #------------------------------------------------
# 主题
#------------------------------------------------

theme_classic(
  base_size = 16
) +
  
  theme(
    
    axis.title.x = element_text(
      size = 18,
      margin = margin(t = 8)
    ),
    
    axis.title.y = element_text(
      size = 18,
      margin = margin(r = 8)
    ),
    
    axis.text.x = element_text(
      size = 13
    ),
    
    axis.text.y = element_text(
      size = 13
    ),
    
    axis.ticks = element_line(
      linewidth = 0.7
    ),
    
    axis.line = element_line(
      linewidth = 0.8
    ),
    
    legend.title = element_text(
      size = 14
    ),
    
    legend.text = element_text(
      size = 12
    ),
    
    legend.key.height = grid::unit(
      0.7,
      "cm"
    ),
    
    plot.margin = margin(
      t = 20,
      r = 30,
      b = 10,
      l = 10
    )
  )


#--------------------------------------------------
# 13. 显示图形
#--------------------------------------------------

p


#--------------------------------------------------
# 14. 保存PDF
#--------------------------------------------------

ggsave(
  filename = "/media/DS1/zhangjh/202606_GWAS/output/SMR/cardiorenal_gwas_eQTL_coloc_plot2.pdf",
  plot = p,
  width = 7.5,
  height = 5,
  units = "in"
)










# (4) 绘图------
library(data.table)
library(ggplot2)
library(ggrepel)
library(scales)

#--------------------------------------------------
# 1. 定义性状
#--------------------------------------------------

renal_traits <- c(
  "ARF", "ATIN", "BUN", "CKDIII", "CKDIV", "CRF",
  "eGFRcr_cys", "ESRD", "GD", "IgA", "KSD", "RF", "SCr"
)

cardio_traits <- c(
  "AFfinngen", "AMI", "AP", "Arrhythmia", "AS", "AVB",
  "CHD", "CM", "DBP", "HFfinngen", "HTN", "ICH",
  "IHD", "IS", "LBBB", "MI", "NICM", "PHLEBITIS",
  "PVD", "SAH", "SBP", "STROKE", "TIA", "VHD",
  "VTEfinngen"
)


#--------------------------------------------------
# 2. 读取数据
#--------------------------------------------------

plot_dat <- fread(
  "/media/DS1/zhangjh/202606_GWAS/output/SMR/pleio2_coloc_result.txt"
)


#--------------------------------------------------
# 3. 方向标准化
#--------------------------------------------------

# cardiovascular -> renal
plot_dat[
  exposure %in% cardio_traits &
    outcome %in% renal_traits,
  `:=`(
    cardiovascular_PPH4 = exposure_coloc_PP.H4,
    renal_PPH4 = outcome_coloc_PP.H4
  )
]

# renal -> cardiovascular
plot_dat[
  exposure %in% renal_traits &
    outcome %in% cardio_traits,
  `:=`(
    cardiovascular_PPH4 = outcome_coloc_PP.H4,
    renal_PPH4 = exposure_coloc_PP.H4
  )
]


#--------------------------------------------------
# 4. 去掉缺失记录
#--------------------------------------------------

plot_dat <- plot_dat[
  !is.na(cardiovascular_PPH4) &
    !is.na(renal_PPH4) &
    !is.na(p_SMR) &
    !is.na(p_HEIDI)
]


#--------------------------------------------------
# 5. 标记双共定位
#--------------------------------------------------

plot_dat[
  ,
  coloc_group := ifelse(
    cardiovascular_PPH4 >= 0.7 &
      renal_PPH4 >= 0.7,
    "Colocalized",
    "Background"
  )
]


#--------------------------------------------------
# 6. HEIDI状态
#
# p_HEIDI > 0.05  = Pass
# p_HEIDI <= 0.05 = Fail
#--------------------------------------------------

plot_dat[
  ,
  HEIDI_status := ifelse(
    p_HEIDI > 0.05,
    "HEIDI P > 0.05",
    "HEIDI P <= 0.05"
  )
]

plot_dat[
  ,
  HEIDI_status := factor(
    HEIDI_status,
    levels = c(
      "HEIDI P > 0.05",
      "HEIDI P <= 0.05"
    )
  )
]


#--------------------------------------------------
# 7. SMR显著性
#
# P越小 -> -log10(P)越大 -> 圆圈越大
#--------------------------------------------------

plot_dat[
  ,
  SMR_logP := -log10(
    pmax(p_SMR, 1e-300)
  )
]


#--------------------------------------------------
# 8. 排序
# 小点先画，大点后画
#--------------------------------------------------

plot_dat <- plot_dat[
  order(SMR_logP)
]


#--------------------------------------------------
# 9. 三段坐标比例
#
# 0 - 0.70      占15%
# 0.70 - 0.99   占45%
# 0.99 - 1.00   占40%
#--------------------------------------------------

part1 <- 0.15
part2 <- 0.45
part3 <- 0.40


#--------------------------------------------------
# 10. 自定义三段式坐标变换
#--------------------------------------------------

compress_3part_trans <- scales::trans_new(
  
  name = "compress_3part",
  
  transform = function(x) {
    
    ifelse(
      x <= 0.70,
      
      # 第一段：0 - 0.70
      x / 0.70 * part1,
      
      ifelse(
        x <= 0.99,
        
        # 第二段：0.70 - 0.99
        part1 +
          (x - 0.70) / 0.29 * part2,
        
        # 第三段：0.99 - 1.00
        part1 + part2 +
          (x - 0.99) / 0.01 * part3
      )
    )
  },
  
  
  inverse = function(x) {
    
    ifelse(
      x <= part1,
      
      # 第一段反变换
      x / part1 * 0.70,
      
      ifelse(
        x <= part1 + part2,
        
        # 第二段反变换
        0.70 +
          (x - part1) / part2 * 0.29,
        
        # 第三段反变换
        0.99 +
          (x - part1 - part2) / part3 * 0.01
      )
    )
  },
  
  domain = c(0, 1)
)


#--------------------------------------------------
# 11. 提取需要标注的TGFB1
# 只标注双共定位的TGFB1
#--------------------------------------------------

TGFB1_dat <- plot_dat[
  Gene == "TGFB1" &
    coloc_group == "Colocalized"
]


#--------------------------------------------------
# 12. 创建虚拟数据
#
# 目的：
# 即使真实数据没有 HEIDI P <= 0.05，
# 图例仍强制显示两种颜色
#
# 该数据不会真正显示在图中
#--------------------------------------------------

legend_dat <- data.table(
  
  cardiovascular_PPH4 = c(0, 0),
  
  renal_PPH4 = c(0, 0),
  
  HEIDI_status = factor(
    c(
      "HEIDI P > 0.05",
      "HEIDI P <= 0.05"
    ),
    levels = c(
      "HEIDI P > 0.05",
      "HEIDI P <= 0.05"
    )
  )
)


#--------------------------------------------------
# 13. 绘图
#--------------------------------------------------

p <- ggplot(
  plot_dat,
  aes(
    x = cardiovascular_PPH4,
    y = renal_PPH4
  )
) +
  
  #------------------------------------------------
# 0.7阈值线
#------------------------------------------------

geom_vline(
  xintercept = 0.7,
  linetype = "dashed",
  color = "grey40",
  linewidth = 0.8
) +
  
  geom_hline(
    yintercept = 0.7,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.8
  ) +
  
  #------------------------------------------------
# 背景点
#------------------------------------------------

geom_point(
  data = plot_dat[
    coloc_group == "Background"
  ],
  
  aes(
    size = SMR_logP
  ),
  
  shape = 21,
  fill = "grey80",
  color = "black",
  stroke = 0.4,
  alpha = 0.45
) +
  
  #------------------------------------------------
# 双共定位点
#
# 颜色 = HEIDI状态
# 大小 = -log10(SMR P)
#------------------------------------------------

geom_point(
  data = plot_dat[
    coloc_group == "Colocalized"
  ],
  
  aes(
    fill = HEIDI_status,
    size = SMR_logP
  ),
  
  shape = 21,
  color = "black",
  stroke = 0.5,
  alpha = 0.90
) +
  
  #------------------------------------------------
# 虚拟图层
#
# 只用于强制生成完整HEIDI图例
# alpha = 0，因此图中看不到
#------------------------------------------------

geom_point(
  data = legend_dat,
  
  aes(
    x = cardiovascular_PPH4,
    y = renal_PPH4,
    fill = HEIDI_status
  ),
  
  inherit.aes = FALSE,
  
  shape = 21,
  color = "black",
  size = 3,
  stroke = 0.5,
  
  alpha = 0,
  
  show.legend = TRUE
) +
  
  #------------------------------------------------
# 标注TGFB1
#------------------------------------------------

geom_text_repel(
  data = TGFB1_dat,
  
  aes(
    x = cardiovascular_PPH4,
    y = renal_PPH4,
    label = Gene
  ),
  
  inherit.aes = FALSE,
  
  size = 4.5,
  fontface = "italic",
  color = "black",
  
  box.padding = 0.5,
  point.padding = 0.5,
  
  min.segment.length = 0,
  
  segment.color = "black",
  segment.linewidth = 0.5,
  
  max.overlaps = Inf,
  
  seed = 123
) +
  
  #------------------------------------------------
# HEIDI颜色
#------------------------------------------------

scale_fill_manual(
  
  values = c(
    
    # HEIDI通过
    "HEIDI P > 0.05" = "#4C78A8",
    
    # HEIDI未通过
    "HEIDI P <= 0.05" = "#E39A4A"
  ),
  
  breaks = c(
    "HEIDI P > 0.05",
    "HEIDI P <= 0.05"
  ),
  
  labels = c(
    "HEIDI P > 0.05",
    "HEIDI P <= 0.05"
  ),
  
  name = "HEIDI test",
  
  drop = FALSE
) +
  
  #------------------------------------------------
# 点大小 = -log10(SMR P)
#------------------------------------------------

scale_size_continuous(
  range = c(2.5, 8),
  name = "-log10(SMR P)"
) +
  
  #------------------------------------------------
# 强制HEIDI图例中的两种颜色均显示为圆圈
#------------------------------------------------

guides(
  
  # HEIDI颜色图例
  fill = guide_legend(
    override.aes = list(
      shape = 21,
      size = 4,
      alpha = 1,
      color = "black",
      linewidth = 0.5
    ),
    order = 1
  ),
  
  # SMR P大小图例：纯黑圆点
  size = guide_legend(
    override.aes = list(
      shape = 21,
      fill = "black",
      color = "black",
      alpha = 1,
      stroke = 0.4
    ),
    order = 2
  )
) +
  
  #------------------------------------------------
# X轴
#
# 三段：
# 0 - 0.70
# 0.70 - 0.99
# 0.99 - 1.00
#------------------------------------------------

scale_x_continuous(
  
  trans = compress_3part_trans,
  
  limits = c(0, 1),
  
  breaks = c(
    0,
    0.7,
    0.8,
    0.9,
    0.99,
    0.995,
    1.00
  ),
  
  labels = c(
    "0",
    "0.7",
    "0.8",
    "0.9",
    "0.99",
    "0.995",
    "1.0"
  ),
  
  minor_breaks = NULL,
  
  expand = expansion(
    mult = c(0.01, 0.05)
  )
) +
  
  #------------------------------------------------
# Y轴
#------------------------------------------------

scale_y_continuous(
  
  trans = compress_3part_trans,
  
  limits = c(0, 1),
  
  breaks = c(
    0,
    0.7,
    0.8,
    0.9,
    0.99,
    0.995,
    1.00
  ),
  
  labels = c(
    "0",
    "0.7",
    "0.8",
    "0.9",
    "0.99",
    "0.995",
    "1.0"
  ),
  
  minor_breaks = NULL,
  
  expand = expansion(
    mult = c(0.01, 0.05)
  )
) +
  
  #------------------------------------------------
# 坐标轴标题
#------------------------------------------------

labs(
  x = "Cardiovascular PP.H4",
  y = "Renal PP.H4"
) +
  
  #------------------------------------------------
# 主题
#------------------------------------------------

theme_classic(
  base_size = 16
) +
  
  theme(
    
    axis.title.x = element_text(
      size = 18,
      margin = margin(t = 8)
    ),
    
    axis.title.y = element_text(
      size = 18,
      margin = margin(r = 8)
    ),
    
    axis.text.x = element_text(
      size = 13
    ),
    
    axis.text.y = element_text(
      size = 13
    ),
    
    axis.ticks = element_line(
      linewidth = 0.7
    ),
    
    axis.line = element_line(
      linewidth = 0.8
    ),
    
    legend.title = element_text(
      size = 14
    ),
    
    legend.text = element_text(
      size = 12
    ),
    
    legend.key.height = grid::unit(
      0.7,
      "cm"
    ),
    
    legend.spacing.y = grid::unit(
      0.25,
      "cm"
    ),
    
    plot.margin = margin(
      t = 20,
      r = 30,
      b = 10,
      l = 10
    )
  )


#--------------------------------------------------
# 14. 显示图形
#--------------------------------------------------

p


#--------------------------------------------------
# 15. 检查双共定位结果中的HEIDI分布
#--------------------------------------------------

print(
  plot_dat[
    coloc_group == "Colocalized",
    .N,
    by = HEIDI_status
  ]
)


#--------------------------------------------------
# 16. 保存PDF
#--------------------------------------------------

ggsave(
  filename = "/media/DS1/zhangjh/202606_GWAS/output/SMR/cardiorenal_gwas_eQTL_coloc_plot2.pdf",
  plot = p,
  width = 7.5,
  height = 5,
  units = "in"
)







# (4) 绘图------
library(data.table)
library(ggplot2)
library(ggrepel)
library(scales)

#--------------------------------------------------
# 1. 定义性状
#--------------------------------------------------

renal_traits <- c(
  "ARF", "ATIN", "BUN", "CKDIII", "CKDIV", "CRF",
  "eGFRcr_cys", "ESRD", "GD", "IgA", "KSD", "RF", "SCr"
)

cardio_traits <- c(
  "AFfinngen", "AMI", "AP", "Arrhythmia", "AS", "AVB",
  "CHD", "CM", "DBP", "HFfinngen", "HTN", "ICH",
  "IHD", "IS", "LBBB", "MI", "NICM", "PHLEBITIS",
  "PVD", "SAH", "SBP", "STROKE", "TIA", "VHD",
  "VTEfinngen"
)


#--------------------------------------------------
# 2. 读取数据
#--------------------------------------------------

plot_dat <- fread(
  "/media/DS1/zhangjh/202606_GWAS/output/SMR/pleio2_coloc_result.txt"
)


#--------------------------------------------------
# 3. 检查Gene列
#--------------------------------------------------

if (!"Gene" %in% names(plot_dat)) {
  stop("数据中不存在 Gene 列，请检查基因列名称。")
}


#--------------------------------------------------
# 4. 方向标准化
#--------------------------------------------------

# cardiovascular -> renal
plot_dat[
  exposure %in% cardio_traits &
    outcome %in% renal_traits,
  `:=`(
    cardiovascular_PPH4 = exposure_coloc_PP.H4,
    renal_PPH4 = outcome_coloc_PP.H4
  )
]

# renal -> cardiovascular
plot_dat[
  exposure %in% renal_traits &
    outcome %in% cardio_traits,
  `:=`(
    cardiovascular_PPH4 = outcome_coloc_PP.H4,
    renal_PPH4 = exposure_coloc_PP.H4
  )
]


#--------------------------------------------------
# 5. 去掉缺失记录
#--------------------------------------------------

plot_dat <- plot_dat[
  !is.na(cardiovascular_PPH4) &
    !is.na(renal_PPH4) &
    !is.na(p_SMR) &
    !is.na(p_HEIDI)
]


#--------------------------------------------------
# 6. 处理Gene缺失
#--------------------------------------------------

plot_dat[
  ,
  Gene_plot := ifelse(
    is.na(Gene) | Gene == "",
    "Unknown",
    Gene
  )
]


#--------------------------------------------------
# 7. 标记双共定位
#--------------------------------------------------

plot_dat[
  ,
  coloc_group := ifelse(
    cardiovascular_PPH4 >= 0.7 &
      renal_PPH4 >= 0.7,
    "Colocalized",
    "Background"
  )
]


#--------------------------------------------------
# 8. HEIDI状态
#--------------------------------------------------

plot_dat[
  ,
  HEIDI_status := ifelse(
    p_HEIDI > 0.05,
    "HEIDI P > 0.05",
    "HEIDI P <= 0.05"
  )
]

plot_dat[
  ,
  HEIDI_status := factor(
    HEIDI_status,
    levels = c(
      "HEIDI P > 0.05",
      "HEIDI P <= 0.05"
    )
  )
]


#--------------------------------------------------
# 9. SMR显著性
#
# P越小，-log10(P)越大，圆圈越大
#--------------------------------------------------

plot_dat[
  ,
  SMR_logP := -log10(
    pmax(p_SMR, 1e-300)
  )
]


#--------------------------------------------------
# 10. 排序
# 小点先画，大点后画
#--------------------------------------------------

plot_dat <- plot_dat[
  order(SMR_logP)
]


#--------------------------------------------------
# 11. 给每个基因自动生成颜色
#--------------------------------------------------

gene_list <- sort(
  unique(plot_dat$Gene_plot)
)

gene_colors <- setNames(
  scales::hue_pal(
    h = c(15, 375),
    c = 100,
    l = 60
  )(length(gene_list)),
  gene_list
)

# 如果存在Unknown，固定为灰色
if ("Unknown" %in% gene_list) {
  gene_colors["Unknown"] <- "grey70"
}


#--------------------------------------------------
# 12. 三段坐标比例
#
# 0 - 0.70      15%
# 0.70 - 0.99   45%
# 0.99 - 1.00   40%
#--------------------------------------------------

part1 <- 0.15
part2 <- 0.45
part3 <- 0.40


#--------------------------------------------------
# 13. 自定义三段式坐标变换
#--------------------------------------------------

compress_3part_trans <- scales::trans_new(
  
  name = "compress_3part",
  
  transform = function(x) {
    
    ifelse(
      x <= 0.70,
      
      # 第一段：0 - 0.70
      x / 0.70 * part1,
      
      ifelse(
        x <= 0.99,
        
        # 第二段：0.70 - 0.99
        part1 +
          (x - 0.70) / 0.29 * part2,
        
        # 第三段：0.99 - 1.00
        part1 + part2 +
          (x - 0.99) / 0.01 * part3
      )
    )
  },
  
  
  inverse = function(x) {
    
    ifelse(
      x <= part1,
      
      # 第一段反变换
      x / part1 * 0.70,
      
      ifelse(
        x <= part1 + part2,
        
        # 第二段反变换
        0.70 +
          (x - part1) / part2 * 0.29,
        
        # 第三段反变换
        0.99 +
          (x - part1 - part2) / part3 * 0.01
      )
    )
  },
  
  domain = c(0, 1)
)


#--------------------------------------------------
# 14. 提取需要标注的TGFB1
# 只标双共定位TGFB1
#--------------------------------------------------

TGFB1_dat <- plot_dat[
  Gene_plot == "TGFB1" &
    coloc_group == "Colocalized"
]


#--------------------------------------------------
# 15. 绘图
#--------------------------------------------------

p <- ggplot(
  plot_dat,
  aes(
    x = cardiovascular_PPH4,
    y = renal_PPH4
  )
) +
  
  #------------------------------------------------
# 0.7阈值线
#------------------------------------------------

geom_vline(
  xintercept = 0.7,
  linetype = "dashed",
  color = "grey40",
  linewidth = 0.8
) +
  
  geom_hline(
    yintercept = 0.7,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.8
  ) +
  
  #------------------------------------------------
# 所有点
#
# fill = Gene
# size = -log10(SMR P)
# shape = HEIDI状态
#------------------------------------------------

geom_point(
  aes(
    fill = Gene_plot,
    size = SMR_logP,
    shape = HEIDI_status
  ),
  color = "black",
  stroke = 0.5,
  alpha = 0.90
) +
  
  #------------------------------------------------
# 标注TGFB1
#------------------------------------------------

geom_text_repel(
  data = TGFB1_dat,
  
  aes(
    x = cardiovascular_PPH4,
    y = renal_PPH4,
    label = Gene_plot
  ),
  
  inherit.aes = FALSE,
  
  size = 4.5,
  fontface = "italic",
  color = "black",
  
  box.padding = 0.5,
  point.padding = 0.5,
  
  min.segment.length = 0,
  
  segment.color = "black",
  segment.linewidth = 0.5,
  
  max.overlaps = Inf,
  
  seed = 123
) +
  
  #------------------------------------------------
# Gene颜色
#------------------------------------------------

scale_fill_manual(
  values = gene_colors,
  name = "Gene"
) +
  
  #------------------------------------------------
# HEIDI状态用形状区分
#
# 21 = 圆形
# 24 = 三角形
# 两者均支持fill
#------------------------------------------------

scale_shape_manual(
  values = c(
    "HEIDI P > 0.05" = 21,
    "HEIDI P <= 0.05" = 24
  ),
  name = "HEIDI test",
  drop = FALSE
) +
  
  #------------------------------------------------
# 点大小 = -log10(SMR P)
#------------------------------------------------

scale_size_continuous(
  range = c(2.5, 8),
  name = "-log10(SMR P)"
) +
  
  #------------------------------------------------
# X轴
#------------------------------------------------

scale_x_continuous(
  
  trans = compress_3part_trans,
  
  limits = c(0, 1),
  
  breaks = c(
    0,
    0.7,
    0.8,
    0.9,
    0.99,
    0.995,
    1.00
  ),
  
  labels = c(
    "0",
    "0.7",
    "0.8",
    "0.9",
    "0.99",
    "0.995",
    "1.0"
  ),
  
  minor_breaks = NULL,
  
  expand = expansion(
    mult = c(0.01, 0.05)
  )
) +
  
  #------------------------------------------------
# Y轴
#------------------------------------------------

scale_y_continuous(
  
  trans = compress_3part_trans,
  
  limits = c(0, 1),
  
  breaks = c(
    0,
    0.7,
    0.8,
    0.9,
    0.99,
    0.995,
    1.00
  ),
  
  labels = c(
    "0",
    "0.7",
    "0.8",
    "0.9",
    "0.99",
    "0.995",
    "1.0"
  ),
  
  minor_breaks = NULL,
  
  expand = expansion(
    mult = c(0.01, 0.05)
  )
) +
  
  #------------------------------------------------
# 坐标轴标题
#------------------------------------------------

labs(
  x = "Cardiovascular PP.H4",
  y = "Renal PP.H4"
) +
  
  #------------------------------------------------
# 图例
#------------------------------------------------

guides(
  
  # Gene颜色图例
  fill = guide_legend(
    override.aes = list(
      shape = 21,
      size = 4,
      alpha = 1,
      color = "black"
    ),
    order = 1,
    ncol = 2
  ),
  
  # HEIDI形状图例
  shape = guide_legend(
    override.aes = list(
      size = 4,
      fill = "grey70",
      color = "black",
      alpha = 1
    ),
    order = 2
  ),
  
  # SMR大小图例：纯黑填充
  size = guide_legend(
    override.aes = list(
      shape = 21,
      fill = "black",
      color = "black",
      alpha = 1,
      stroke = 0.4
    ),
    order = 3
  )
) +
  
  #------------------------------------------------
# 主题
#------------------------------------------------

theme_classic(
  base_size = 16
) +
  
  theme(
    
    axis.title.x = element_text(
      size = 18,
      margin = margin(t = 8)
    ),
    
    axis.title.y = element_text(
      size = 18,
      margin = margin(r = 8)
    ),
    
    axis.text.x = element_text(
      size = 13
    ),
    
    axis.text.y = element_text(
      size = 13
    ),
    
    axis.ticks = element_line(
      linewidth = 0.7
    ),
    
    axis.line = element_line(
      linewidth = 0.8
    ),
    
    legend.title = element_text(
      size = 14
    ),
    
    legend.text = element_text(
      size = 11
    ),
    
    legend.key.height = grid::unit(
      0.6,
      "cm"
    ),
    
    legend.key.width = grid::unit(
      0.7,
      "cm"
    ),
    
    plot.margin = margin(
      t = 20,
      r = 30,
      b = 10,
      l = 10
    )
  )


#--------------------------------------------------
# 16. 显示
#--------------------------------------------------

p


#--------------------------------------------------
# 16. 保存PDF
#--------------------------------------------------

ggsave(
  filename = "/media/DS1/zhangjh/202606_GWAS/output/SMR/cardiorenal_gwas_eQTL_coloc_plot2.pdf",
  plot = p,
  width = 7.5,
  height = 5,
  units = "in"
)












