rm(list=ls())

# 1. 安装与加载必要包（含linkET）
pkg_needed <- c("ggplot2", "dplyr", "vegan")
for(pkg in pkg_needed) if(!require(pkg, character.only = TRUE)) install.packages(pkg)
if(!require(linkET)) {
  if (!requireNamespace("devtools")) install.packages("devtools")
  devtools::install_github("Hy4m/linkET")
}

library(ggplot2)
library(dplyr)
library(vegan)
library(linkET)
library(RColorBrewer)

setwd("D:/盐湖/写作/RDA/mantel")

# 2. 读取你的数据（注意文件名/路径）
dom <- t(read.csv("DOM表.csv", row.names = 1, check.names = FALSE))   # t()转置回[样本×分子]
otu <- t(read.csv("OTU总.csv", row.names = 1, check.names = FALSE))   # t()转置回[样本×OTU]
env <- read.csv("参数.csv", row.names = 1, check.names = FALSE)

# 检查行名是否为样本
print(rownames(dom))
print(rownames(otu))
print(rownames(env))

# 对齐样本
samples <- Reduce(intersect, list(rownames(dom), rownames(otu), rownames(env)))
dom <- dom[samples, , drop = FALSE]
otu <- otu[samples, , drop = FALSE]
env <- env[samples, , drop = FALSE]

# ---------【数据标准化处理】----------
# 环境参数：log(x+1) + z-score标准化
env_log <- log1p(env)    # log(x+1)
env_z <- as.data.frame(scale(env_log))  # z-score

# OTU/DOM：Hellinger转换
library(vegan)
otu_hel <- decostand(otu, method = "hellinger")
dom_hel <- decostand(dom, method = "hellinger")

# 5. Mantel分析(批量)——对“OTU”和“DOM” vs 环境参数批量mantel检验
library(tidyr)
mantel_df <- data.frame()
for (env_name in colnames(env)) {
  env_vector <- env[, env_name]
  env_dist <- dist(env_vector)
  otu_dist <- vegdist(otu, method = "bray")
  dom_dist <- vegdist(dom, method = "bray")
  m1 <- mantel(otu_dist, env_dist, permutations = 999)
  m2 <- mantel(dom_dist, env_dist, permutations = 999)
  mantel_df <- rbind(mantel_df,
                     data.frame(Group1 = "Microbial", Group2 = env_name, MantelR = m1$statistic, Pvalue = m1$signif),
                     data.frame(Group1 = "DOM", Group2 = env_name, MantelR = m2$statistic, Pvalue = m2$signif)
  )
}

# 6. 转换为linkET作图所需分组
mantel_df <- mantel_df %>%
  mutate(
    df_r = cut(abs(MantelR), breaks = c(-Inf, 0.25, 0.5, Inf), labels = c("< 0.25", "0.25 - 0.5", ">= 0.5")),
    df_p = cut(Pvalue, breaks = c(-Inf, 0.01, 0.05, Inf), labels = c("< 0.01", "0.01 - 0.05", ">= 0.05")),
    line_type = ifelse(Pvalue >= 0.05, "dashed", "solid")  # 添加线型列
  )

# —— 自定义线条颜色向量 —— 
my_line_colors <- c(
  "< 0.01"      = "#E65164",  # 深红
  "0.01 - 0.05" = "#92C5DE",  # 橙色
  ">= 0.05"     = "grey80"    # 浅灰
)

env_names <- colnames(env_z)

# 自定义红-白-蓝色带
RdWhBu <- colorRampPalette(c("#4575B4", "white", "#E65164"))#4575B4
my_colors <- RdWhBu(11)


# —— 绘图部分 —— 
p1 <- qcorrplot(correlate(env_z), type = "lower", diag = FALSE) +
  geom_square() +
  geom_couple(
    aes(
      xend = .xend + 0.15, 
      yend = .yend + 0.05,
      colour = df_p, 
      size   = df_r,
      linetype = line_type     # 新增线型映射
    ),
    data      = mantel_df,
    curvature = 0.1
  ) +
  geom_mark(
    only_mark = TRUE,
    size     = 4,          # 星号大小（数字越大，星号越大）
    hjust    = 0.5,        # 水平居中
    vjust    = 0.7,        # 垂直居中
    ) +
  
  
  # 环形矩阵填色
  scale_fill_gradientn(colours = my_colors) +
  # 连线粗细映射
  scale_size_manual(values = c(0.5, 1, 2)) +
  # 使用自定义线条颜色
  scale_colour_manual(values = my_line_colors) +
  
  scale_linetype_manual(values = c("solid" = "solid", "dashed" = "dashed")) +
  guides(
    linetype = guide_legend(title = "Significance (p ≥ 0.05)", override.aes = list(size = 1), order = 4),
    size   = guide_legend(title = "Mantel's |r|", override.aes = list(colour = "grey35"), order = 2),
    colour = guide_legend(title = "Mantel's p", override.aes = list(size = 3), order = 1),
    fill   = guide_colorbar(title = "Pearson's r", order = 3)
  ) +
  
  # 全局serif字体、加粗主题
  theme(
    axis.text.y = element_text(family = "serif", face = "bold"),
    text = element_text(family = "serif", face = "bold"),
    axis.text.x = element_text(family = "serif", face = "bold"),
    legend.text = element_text(family = "serif", face = "bold"),
    legend.title = element_text(family = "serif", face = "bold"),
    plot.title = element_text(family = "serif", face = "bold"),
    strip.text = element_text(family = "serif", face = "bold")
  )

p1

ggsave("Mantel_linkET_env_heatmap_RdWhBu.pdf", plot = p1, width = 12, dpi = 300,  height = 9.6)

library(officer)
library(rvg)

# 创建ppt对象
doc <- read_pptx()
doc <- add_slide(doc, layout = "Title and Content", master = "Office Theme")
doc <- ph_with(doc, dml(ggobj = p1), location = ph_location_fullsize())

# 保存
print(doc, target = "Mantel_linkET_env_heatmap_RdWhBu.pptx")
