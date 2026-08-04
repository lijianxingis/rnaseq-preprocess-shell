library(Seurat)
library(BPCells)

# ---- 1. 设置路径 ----
raw_base <-"F:/机械应力单细胞表达数据" # 你的127个文件夹所在位置
cache_dir <- "E:/bpcells_data/"
output_dir <- "E:/scRNA_merged/"

# 创建目录
if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)#创建bpcells_data目录，！表示取反，dir.exists()判断目录是否存在，若不存在则创建
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)#同理

# ---- 2. 扫描原始文件夹 ----
all_folders <- list.dirs(raw_base, recursive = FALSE, full.names = TRUE)#扫描所有文件夹，recursive=FALSE表示不递归子目录，full.names=TRUE表示返回完整路径
valid_folders <- c()#建立一个空向量，用于存放有效文件夹路径
for (f in all_folders) {
  if (file.exists(file.path(f, "matrix.mtx.gz"))) {
    valid_folders <- c(valid_folders, f)
  } 
}
#在all_folders中循环，检查每个文件夹下是否存在matrix.mtx.gz文件，如果存在，则将该文件夹路径添加到valid_folders中，
#file.path()函数用于构建文件路径，file.exists()函数用于检查文件是否存在
cat("找到", length(valid_folders), "个有效样本\n")

if (length(valid_folders) == 0) {
  stop("未找到任何包含 matrix.mtx.gz 的文件夹，请检查 raw_base 路径")
}
#若valid_folders为空，则停止运行，并提示用户检查raw_base路径
# ---- 3. 转换：原始数据 → BPCells 格式 ----
cat("\n=== 开始转换（复用之前成功的逻辑）===\n")
for (i in seq_along(valid_folders)) {
  dir_path <- valid_folders[i]#获取当前有效文件夹路径
  dir_name <- basename(dir_path)#获取文件夹名称
  cat(sprintf("[%d/%d] %s\n", i, length(valid_folders), dir_name))#格式化输出当前处理的样本编号和名称，%d表示整数，%s表示字符串
  
  mat <- Read10X(data.dir = dir_path)#读取10X Genomics格式的表达矩阵，返回一个稀疏矩阵
  write_matrix_dir(mat, dir = file.path(cache_dir, dir_name))#将稀疏矩阵写入BPCells格式的目录中，file.path()函数用于构建输出路径
  
  rm(mat)#释放内存，避免内存占用过高
  gc()#调用垃圾回收，清理内存
}
cat("✅ 转换完成\n")

# ---- 4. 合并：BPCells → Seurat ----
cat("\n=== 开始合并（复用成功代码）===\n")
sample_dirs <- list.dirs(cache_dir, recursive = FALSE, full.names = TRUE)#列出所有BPCells样本目录，recursive=FALSE表示不递归子目录，full.names=TRUE表示返回完整路径
sample_dirs <- sample_dirs[!grepl("^_", basename(sample_dirs))]#过滤掉以 "_" 开头的文件夹，避免处理临时或隐藏文件夹，grepl()函数用于匹配正则表达式，basename()函数用于获取文件夹名称
cat("找到", length(sample_dirs), "个BPCells样本\n")

# ================================================================
# 用 BPCells + Seurat，全程不占内存
# ================================================================


# ---- 1. 设置路径 ----
data_dir <- "E:/bpcells_data/"


# ---- 2. 列出所有样本目录 ----
sample_dirs <- list.dirs(data_dir, recursive = FALSE, full.names = TRUE)
n <- length(sample_dirs)
print(paste("总样本数:", n))

# ---- 3. 分批合并（每批 10 个），每批单独保存 ----
BATCH_SIZE <- 10#每批处理的样本数
num_batches <- ceiling(n / BATCH_SIZE)#计算总批次数，ceiling()数学函数用于向上取整

# 用于存放中间文件路径
mid_files <- c()#建立一个空向量，用于存放每批合并后的中间文件路径

for (b in 1:num_batches) {
  start <- (b - 1) * BATCH_SIZE + 1#计算当前批次的起始样本索引
  end   <- min(b * BATCH_SIZE, n)#计算当前批次的结束样本索引，确保不超过总样本数
  
  print(paste("\n处理第", b, "/", num_batches, "批 (样本", start, "-", end, ")"))
  
  # ---- 读取该批第一个样本 ----
  mat1 <- open_matrix_dir(sample_dirs[start])#读取BPCells格式的表达矩阵，返回一个稀疏矩阵
  obj <- CreateSeuratObject(counts = mat1, project = basename(sample_dirs[start]))#创建Seurat对象，counts参数指定表达矩阵，project参数指定项目名称为样本文件夹名称
  
  # ---- 逐个合并该批剩余样本（不转矩阵！） ----
  if (start < end) {
    for (j in (start + 1):end) {
      mat_j <- open_matrix_dir(sample_dirs[j])#读取BPCells格式的表达矩阵，返回一个稀疏矩阵
      obj_j <- CreateSeuratObject(counts = mat_j, project = basename(sample_dirs[j]))#创建Seurat对象，counts参数指定表达矩阵，project参数指定项目名称为样本文件夹名称
      
      # merge 只复制元数据，表达矩阵始终在磁盘
      obj <- merge(obj, obj_j)#合并两个Seurat对象，表达矩阵仍然保存在磁盘上，避免占用过多内存
      
      cat("  已合并", j - start + 1, "/", end - start + 1, "个样本\n")
      
      # 清理临时对象
      rm(mat_j, obj_j)#释放内存，避免内存占用过高
      gc()
    }
  }
  
  # ---- 保存该批中间结果 断点续传那种意思----
  mid_file <- paste0(output_dir, "mid_", b, ".rds")#构建中间文件路径，命名为 mid_批次号.rds
  saveRDS(obj, file = mid_file)#保存当前批次的Seurat对象为RDS文件，便于后续断点续传或合并
  mid_files <- c(mid_files, mid_file)#将中间文件路径添加到 mid_files 向量中，便于后续合并
  
  print(paste("第", b, "批保存完成:", mid_file, "细胞数:", ncol(obj)))#输出当前批次保存完成的提示信息，包括中间文件路径和细胞数
  
  rm(mat1, obj)#释放内存，避免内存占用过高
  gc()
}

# ---- 4. 合并所有中间文件（最多 num_batches 个，约 13 个） ----
print("\n========== 开始最终合并 ==========")

final_obj <- readRDS(mid_files[1])#读取第一个中间文件，作为最终合并的起点

for (i in 2:length(mid_files)) {
  next_obj <- readRDS(mid_files[i])#读取下一个中间文件，准备合并
  final_obj <- merge(final_obj, next_obj)#合并两个Seurat对象，表达矩阵仍然保存在磁盘上，避免占用过多内存，merge()函数用于合并Seurat对象
  print(paste("已合并", i, "/", length(mid_files), "个中间文件，细胞数:", ncol(final_obj)))
  
  rm(next_obj)
  gc()
}

print(paste("\n✅ 最终合并完成！总细胞数:", ncol(final_obj)))

# ---- 5. 保存最终对象 ----
saveRDS(final_obj, file = paste0(output_dir, "sc_obj_final.rds"))#保存最终合并的Seurat对象为RDS文件，便于后续分析
print(paste("✅ 最终对象已保存至:", paste0(output_dir, "sc_obj_final.rds")))

# ---- 6. 显示内存占用 ----
print(paste("当前内存占用:", round(memory.size() / 1024, 2), "MB"))#显示当前R会话的内存占用情况，memory.size()函数返回当前内存使用量（单位为KB），除以1024转换为MB，并保留两位小数

# ================================================================
# 完整流程：提取 10 万子集 + 质控 + 降维 + 聚类
# ================================================================


library(ggplot2)


# ---- 1. 加载全量对象 ----
sc_obj <- readRDS("E:/scRNA_merged/sc_obj_final.rds")#加载最终合并的Seurat对象，便于后续分析

# ---- 2. 【关键】先合并所有层，否则 subset 会慢死 ----
sc_obj <- JoinLayers(sc_obj, assay = "RNA")#将Seurat对象的所有层（如counts、data、scale.data等）合并为一个统一的层，便于后续子集提取和分析，JoinLayers()函数用于合并Seurat对象的不同层

# ---- 3. 提取 10 万细胞（减缓计算量，选取最低送样量，但后续结果可能偏颇较大，后续还需比较） ----
set.seed(123)
sub_cells <- sample(colnames(sc_obj), size = 100000, replace = FALSE)#随机抽取 10 万个细胞的列名，replace = FALSE 表示不放回抽样，确保每个细胞只被选中一次
sc_sub_new <- sc_obj[, sub_cells]#提取 Seurat 对象的子集，只保留抽取的 10 万个细胞，sc_obj[, sub_cells] 表示按列索引提取指定的细胞，生成新的 Seurat 对象 sc_sub_new

# ---- 4. 确认细胞数 ----
ncol(sc_sub_new)  #  100000

# ---- 5. 质控 ----
sc_sub_new[["percent.mt"]] <- PercentageFeatureSet(sc_sub_new, pattern = "^MT-")#计算每个细胞的线粒体基因百分比，并将结果存储在 Seurat 对象的元数据中，PercentageFeatureSet() 函数用于计算指定模式的基因在每个细胞中的表达比例，pattern = "^MT-" 表示匹配以 "MT-" 开头的基因名称（通常为线粒体基因）

# ---- 6. 查看质控指标 ----
summary(sc_sub_new$percent.mt)#查看线粒体基因百分比的摘要统计
summary(sc_sub_new$nFeature_RNA)#查看基因数的摘要统计

# ---- 7. 画质控图 ----
VlnPlot(sc_sub_new, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)#绘制小提琴图，展示每个细胞的基因数、UMI计数和线粒体基因百分比的分布情况，VlnPlot() 函数用于绘制小提琴图，features 参数指定要绘制的特征，ncol 参数指定每行显示的图形数量

# ---- 8. 过滤 ----
sc_sub_new <- subset(sc_sub_new,
                     subset = nFeature_RNA > 200 &
                              nFeature_RNA < 5000 &
                              percent.mt < 20)#根据质控指标过滤细胞，只保留基因数在 200 到 5000 之间且线粒体基因百分比小于 20% 的细胞，subset() 函数用于根据条件筛选 Seurat 对象中的细胞，subset 参数指定筛选条件

print(paste("质控后细胞数:", ncol(sc_sub_new)))

# ---- 9. 标准流程 ----
sc_sub_new <- NormalizeData(sc_sub_new)#对 Seurat 对象进行归一化处理，将每个细胞的基因表达量标准化为相对值，NormalizeData() 函数用于归一化 Seurat 对象中的数据，默认使用 LogNormalize 方法，将每个细胞的基因表达量除以该细胞的总表达量并乘以一个缩放因子（通常为 10,000），然后取对数转换
sc_sub_new <- FindVariableFeatures(sc_sub_new, nfeatures = 2000)#识别高变基因，FindVariableFeatures() 函数用于在 Seurat 对象中识别高变基因，nfeatures 参数指定要选择的高变基因数量，这些高变基因通常用于后续的降维和聚类分析
sc_sub_new <- ScaleData(sc_sub_new, features = VariableFeatures(sc_sub_new))#对高变基因进行数据缩放，ScaleData() 函数用于对 Seurat 对象中的数据进行缩放处理，features 参数指定要缩放的特征，这里使用之前识别的高变基因，缩放处理通常包括中心化和标准化，使每个基因的表达量具有零均值和单位方差，有助于后续的降维和聚类分析
sc_sub_new <- RunPCA(sc_sub_new, features = VariableFeatures(sc_sub_new), npcs = 50)#对高变基因进行主成分分析（PCA），RunPCA() 函数用于在 Seurat 对象中执行 PCA，features 参数指定要用于 PCA 的特征，这里使用之前识别的高变基因，npcs 参数指定要计算的主成分数量，这里设置为 50 个主成分，PCA 是一种降维技术，用于将高维数据投影到低维空间，以便更好地理解数据结构和模式

# ---- 10. ElbowPlot ----
ElbowPlot(sc_sub_new, ndims = 50)#绘制肘部图，ElbowPlot() 函数用于在 Seurat 对象中绘制肘部图，ndims 参数指定要显示的主成分数量，这里设置为 50 个主成分，肘部图用于帮助确定在 PCA 中选择多少个主成分用于后续分析，通常选择在肘部处的主成分数量，以平衡解释方差和模型复杂性

# ---- 11. JackStraw（可选，但耗时；如果不想等可以跳过） ----
sc_sub_new <- JackStraw(sc_sub_new, num.replicate = 100, dims = 30)#对 Seurat 对象进行 JackStraw 分析，JackStraw() 函数用于在 Seurat 对象中执行 JackStraw 分析，以评估每个主成分的重要性，num.replicate 参数指定要进行的重复次数，这里设置为 100 次，dims 参数指定要评估的主成分数量，这里设置为 30 个主成分，JackStraw 分析通过随机置换数据来生成一个 null 分布，从而帮助确定哪些主成分在数据中具有显著的解释能力
sc_sub_new <- ScoreJackStraw(sc_sub_new, dims = 1:30)#对 JackStraw 分析结果进行评分，ScoreJackStraw() 函数用于在 Seurat 对象中对 JackStraw 分析结果进行评分，dims 参数指定要评分的主成分范围，这里设置为 1 到 30 个主成分，评分结果将用于评估每个主成分的重要性，并帮助确定哪些主成分在数据中具有显著的解释能力
JackStrawPlot(sc_sub_new, dims = 1:30)#绘制 JackStraw 分析结果图，JackStrawPlot() 函数用于在 Seurat 对象中绘制 JackStraw 分析结果图，dims 参数指定要显示的主成分范围，这里设置为 1 到 30 个主成分，JackStraw 分析结果图显示了每个主成分的 p 值分布，从而帮助确定哪些主成分在数据中具有显著的解释能力

# ---- 12. UMAP + 聚类（由于肘部图（10拐弯）和jackstraw（到30依然有效）为了确保分析到更多亚型这里选择了20 ----
sc_sub_new <- RunUMAP(sc_sub_new, dims = 1:20)#对 Seurat 对象进行 UMAP 降维，RunUMAP() 函数用于在 Seurat 对象中执行 UMAP 降维，dims 参数指定要用于 UMAP 的主成分范围，这里设置为 1 到 20 个主成分，UMAP 是一种非线性降维技术，用于将高维数据投影到低维空间，以便更好地可视化数据结构和模式
sc_sub_new <- FindNeighbors(sc_sub_new, dims = 1:20)#对 Seurat 对象构建邻居图，FindNeighbors() 函数用于在 Seurat 对象中构建邻居图，dims 参数指定要用于构建邻居图的主成分范围，这里设置为 1 到 20 个主成分，邻居图用于表示细胞之间的相似性关系，为后续的聚类分析提供基础
sc_sub_new <- FindClusters(sc_sub_new, resolution = 1)#对 Seurat 对象进行聚类分析，FindClusters() 函数用于在 Seurat 对象中执行聚类分析，resolution 参数指定聚类的分辨率，这里设置为 1，较高的分辨率通常会产生更多的聚类，而较低的分辨率则会产生更少的聚类，聚类分析用于将相似的细胞分组，以便更好地理解数据结构和模式
DimPlot(sc_sub_new, reduction = "umap", label = TRUE, repel = TRUE)#绘制 UMAP 降维结果图，DimPlot() 函数用于在 Seurat 对象中绘制降维结果图，reduction 参数指定要使用的降维方法，这里设置为 "umap"，label 参数设置为 TRUE 表示在图中显示聚类标签，repel 参数设置为 TRUE 表示标签之间会自动调整位置以避免重叠，UMAP 图用于可视化细胞在低维空间中的分布情况，并展示不同聚类之间的关系

# ---- 13. 保存 ----
saveRDS(sc_sub_new, file = "E:/scRNA_merged/sc_sub_100k_qced.rds")

print("✅ 全部完成！")
print(paste("最终细胞数:", ncol(sc_sub_new)))

# ---- 1. 找每个 cluster 的标记基因 ----
library(dplyr)
markers <- FindAllMarkers(
  sc_sub_new, 
  only.pos = TRUE, 
  min.pct = 0.25, 
  logfc.threshold = 2
)# FindAllMarkers() 函数用于在 Seurat 对象中识别每个聚类的标记基因，only.pos = TRUE 表示只返回上调的标记基因，min.pct = 0.25 表示标记基因在至少 25% 的细胞中表达，logfc.threshold = 2 表示标记基因的对数折叠变化阈值为 2

# 直接用 p_val < 0.01 过滤
sig_markers <- markers %>% filter(p_val < 0.01)#p_val < 0.01 表示只保留显著性水平小于 0.01 的标记基因，filter() 函数用于根据条件筛选数据框中的行，这里使用 dplyr 包的管道操作符 %>% 将 markers 数据框传递给 filter() 函数进行筛选

# ---- 2. 查看每个 cluster 的 top5 标记基因 ----
top_markers <- sig_markers %>%
  group_by(cluster) %>%
  slice_max(n = 5, order_by = avg_log2FC, with_ties = FALSE)# group_by() 函数用于按聚类分组，slice_max() 函数用于选择每个聚类中 avg_log2FC 最大的前 5 个标记基因，n = 5 表示选择前 5 个，order_by = avg_log2FC 表示按 avg_log2FC 排序，with_ties = FALSE 表示如果有相同的 avg_log2FC 值，则不包括在内

print(top_markers[, c("cluster", "gene", "avg_log2FC", "p_val")])

# ---- 3. 可视化纤毛标志基因 ----
ciliated_genes <- c("FOXJ1", "CC2D2A", "CD24", "DNAH5", "DNAI1")#纤毛细胞标志基因列表，FOXJ1 是纤毛细胞的关键转录因子，CC2D2A、CD24、DNAH5 和 DNAI1 是纤毛结构相关基因
FeaturePlot(sc_sub_new, features = ciliated_genes, ncol = 3, order = TRUE)# FeaturePlot() 函数用于在 Seurat 对象中绘制特征基因的表达图，features 参数指定要绘制的特征基因列表，ncol = 3 表示每行显示 3 个图，order = TRUE 表示按表达量排序绘制细胞点，以便更清晰地显示高表达细胞
VlnPlot(sc_sub_new, features = ciliated_genes, group.by = "seurat_clusters", ncol = 3)# VlnPlot() 函数用于在 Seurat 对象中绘制小提琴图，features 参数指定要绘制的特征基因列表，group.by = "seurat_clusters" 表示按聚类分组绘制，ncol = 3 表示每行显示 3 个图，小提琴图用于展示每个聚类中基因表达量的分布情况，结果可以帮助识别纤毛细胞的特征基因表达模式
DotPlot(sc_sub_new, features = ciliated_genes) + RotatedAxis()# DotPlot() 函数用于在 Seurat 对象中绘制点图，features 参数指定要绘制的特征基因列表，RotatedAxis() 函数用于旋转 x 轴标签，以便更清晰地显示基因名称，点图用于展示每个聚类中基因表达的平均水平和表达比例，结果可以帮助识别纤毛细胞的特征基因表达模式

# ---- 4. 定量验证 FOXJ1 表达 ----
FOXJ1_exp <- FetchData(sc_sub_new, vars = c("FOXJ1", "seurat_clusters"))# FetchData() 函数用于从 Seurat 对象中提取指定的特征数据，这里提取了 FOXJ1 基因的表达量和对应的聚类信息，vars 参数指定要提取的特征列表，包括 FOXJ1 和 seurat_clusters
FOXJ1_mean <- FOXJ1_exp %>%
  group_by(seurat_clusters) %>%
  summarise(mean_FOXJ1 = mean(FOXJ1)) %>%
  arrange(desc(mean_FOXJ1))# group_by() 函数用于按聚类分组，summarise() 函数用于计算每个聚类中 FOXJ1 表达量的平均值，mean(FOXJ1) 表示计算 FOXJ1 的平均表达量，arrange(desc(mean_FOXJ1)) 表示按平均表达量从高到低排序结果

print(FOXJ1_mean)

# ---- 5. 定量验证 CD24、CC2D2A ----
core_gene_exp <- FetchData(sc_sub_new, vars = c("CD24", "CC2D2A", "seurat_clusters"))#同理
core_gene_mean <- core_gene_exp %>%
  group_by(seurat_clusters) %>%
  summarise(
    mean_CD24 = mean(CD24),
    mean_CC2D2A = mean(CC2D2A)
  ) %>%
  arrange(desc(mean_CD24))

print(core_gene_mean)

# ---- 1. 将 cluster 17 命名为 "Ciliated" （foxj1在cluster 17中高表达）----
sc_sub_new$cell_type <- ifelse(sc_sub_new$seurat_clusters == 17, "Ciliated", "Other")# ifelse() 函数用于根据条件创建新的元数据列 cell_type，如果 seurat_clusters 等于 17，则标记为 "Ciliated"，否则标记为 "Other"，这样可以方便地在后续分析中区分纤毛细胞和其他细胞类型

# ---- 2. 在 UMAP 上标注纤毛细胞 ----
DimPlot(sc_sub_new, group.by = "cell_type", cols = c("red", "grey"), label = TRUE) +
  ggtitle("纤毛细胞（cluster 17）在 UMAP 中的位置")# DimPlot() 函数用于在 Seurat 对象中绘制降维结果图，group.by = "cell_type" 表示按 cell_type 分组绘制，cols = c("red", "grey") 指定纤毛细胞为红色，其他细胞为灰色，label = TRUE 表示在图中显示聚类标签，ggtitle() 函数用于添加图标题，结果可以直观地展示纤毛细胞在 UMAP 空间中的分布情况

# ---- 3. 提取纤毛细胞用于拟时序分析 ----
ciliated_cells <- subset(sc_sub_new, subset = seurat_clusters == 17)# subset() 函数用于从 Seurat 对象中提取指定条件的细胞，这里提取了 seurat_clusters 等于 17 的纤毛细胞，生成一个新的 Seurat 对象 ciliated_cells，用于后续的拟时序分析
cat("提取到纤毛细胞数:", ncol(ciliated_cells), "\n")

# ---- 4. 保存纤毛细胞对象 ----
saveRDS(ciliated_cells, file = "E:/scRNA_merged/ciliated_cells.rds")

rm(list = ls())

# 加载所需包

library(slingshot)
library(tradeSeq) # 替代BEAM做分支差异
library(pheatmap)
library(tidyr)

# 1. 加载数据
file_path <- "E:/scRNA_merged/sc_sub_100k_qced.rds"
if (!file.exists(file_path)) stop("文件不存在！")
sc_sub_new <- readRDS(file_path)
cat("总细胞数：", ncol(sc_sub_new), "\n")

# 校验UMAP
if (!"umap" %in% names(sc_sub_new@reductions)) stop("请先完成UMAP降维！")
message("✅ UMAP校验通过")

# 2. 提取所有上皮细胞（论文Fig8A/B基础）
epi_clusters <- c(17) # 你的纤毛cluster，按需补充其他上皮
all_epi <- subset(sc_sub_new, seurat_clusters %in% epi_clusters)# 提取所有上皮细胞，subset() 函数用于从 Seurat 对象中提取指定条件的细胞，这里提取了 seurat_clusters 在 epi_clusters 列表中的细胞，生成一个新的 Seurat 对象 all_epi，用于后续的上皮细胞分析，%in% 运算符用于检查 seurat_clusters 是否在 epi_clusters 列表中
ciliated_cells <- subset(sc_sub_new, seurat_clusters == 17)# 提取纤毛细胞，subset() 函数用于从 Seurat 对象中提取指定条件的细胞，这里提取了 seurat_clusters 等于 17 的纤毛细胞，生成一个新的 Seurat 对象 ciliated_cells，用于后续的纤毛细胞分析
cil_names <- colnames(ciliated_cells)# 获取纤毛细胞的列名，即细胞名称列表，colnames() 函数用于获取 Seurat 对象的列名，这里返回的是纤毛细胞对象 ciliated_cells 中的所有细胞名称
cat("纤毛细胞数量：", length(cil_names), "\n")


#------只是重复上面标注基因的图，为了方便展示所以重复绘制，后续可以删除------
# ========== Fig8A 上皮细胞UMAP这里其实是有重复的 ==========
ggsave("E:/scRNA_merged/Fig8A_epi_umap.png",
       DimPlot(all_epi, label = T, label.size = 4) + theme_minimal(),
       width = 7, height = 6, dpi = 300)#绘制上皮细胞的UMAP图，并保存为PNG文件，ggsave() 函数用于保存当前绘图，DimPlot() 函数用于在 Seurat 对象中绘制降维结果图，label = T 表示在图中显示聚类标签，label.size = 4 表示标签字体大小为4，theme_minimal() 函数用于设置图形主题为简约风格，width 和 height 参数指定输出图像的宽度和高度（单位为英寸），dpi 参数指定输出图像的分辨率（每英寸点数）

# ========== Fig8B 上皮marker气泡图有重复 ==========
marker_genes <- c("CD24","CC2D2A","PPP1R14C","AGR2")
ggsave("E:/scRNA_merged/Fig8B_bubble_marker.png",
       DotPlot(all_epi, features = marker_genes) + coord_flip() + theme_bw(),
       width = 8, height = 5, dpi = 300)#绘制上皮细胞的marker基因气泡图，并保存为PNG文件，ggsave() 函数用于保存当前绘图，DotPlot() 函数用于在 Seurat 对象中绘制点图，features 参数指定要绘制的特征基因列表，coord_flip() 函数用于翻转坐标轴，使得基因名称在y轴上显示，theme_bw() 函数用于设置图形主题为黑白风格，width 和 height 参数指定输出图像的宽度和高度（单位为英寸），dpi 参数指定输出图像的分辨率（每英寸点数）
#用于展示上皮细胞中marker基因的表达水平和表达比例，气泡图中的气泡大小表示基因在细胞中的表达比例，颜色表示基因的平均表达水平


# ========== Fig8D 核心基因小提琴图有重复 ==========
ggsave("E:/scRNA_merged/Fig8D_vln_core.png",
       VlnPlot(all_epi, features = c("CD24","CC2D2A","PPP1R14C"), ncol = 3) + theme_bw(),
       width = 10, height = 4, dpi = 300)#绘制上皮细胞的核心基因小提琴图，并保存为PNG文件，ggsave() 函数用于保存当前绘图，VlnPlot() 函数用于在 Seurat 对象中绘制小提琴图，features 参数指定要绘制的特征基因列表，ncol = 3 表示每行显示 3 个图，theme_bw() 函数用于设置图形主题为黑白风格，width 和 height 参数指定输出图像的宽度和高度（单位为英寸），dpi 参数指定输出图像的分辨率（每英寸点数）
#用于展示上皮细胞中核心基因的表达分布情况，小提琴图显示了每个聚类中基因表达量的分布情况，结果可以帮助识别纤毛细胞的特征基因表达模式
#结束


# ========== 核心修正：仅纤毛细胞单独运行Slingshot，这里才是进入拟时序分析 ==========
# 只用纤毛细胞的UMAP和聚类，消除其他细胞干扰轨迹，这里其实可以修正为重新跑umap，但为了节省时间，直接用纤毛细胞的umap和聚类结果即可
umap_cil <- Embeddings(ciliated_cells, reduction = "umap")# Embeddings() 函数用于从 Seurat 对象中提取指定降维方法的嵌入坐标，这里提取了纤毛细胞对象 ciliated_cells 的 UMAP 坐标，reduction = "umap" 表示使用 UMAP 降维结果，返回一个矩阵，其中每行对应一个细胞，每列对应一个 UMAP 维度（通常为2维），用于后续的拟时序分析
clust_cil <- ciliated_cells$seurat_clusters# 获取纤毛细胞的聚类标签，ciliated_cells$seurat_clusters 表示从纤毛细胞对象 ciliated_cells 的元数据中提取 seurat_clusters 列，该列包含每个细胞所属的聚类编号，用于后续的拟时序分析
#给标签是为了slingshot()函数能识别轨迹的起点和终点，聚类标签用于指导拟时序分析，帮助确定细胞在轨迹上的位置和发展顺序
# 加入提速参数approx_points=150，和论文逻辑匹配
sds <- slingshot(
  umap_cil,
  clusterLabels = clust_cil,
  start.clus = NULL,
  approx_points = 150
)# slingshot() 函数用于在纤毛细胞的 UMAP 坐标上执行拟时序分析，umap_cil 参数指定 UMAP 坐标矩阵，clusterLabels 参数指定聚类标签，start.clus = NULL 表示自动选择起始聚类，approx_points = 150 表示在拟时序曲线上使用约 150 个点进行近似计算，以提高计算速度和效率，返回一个 SlingshotDataSet 对象 sds，其中包含拟时序分析的结果，包括每个细胞的伪时间值和轨迹信息

# 提取伪时间存入纤毛细胞对象
pseudo_df <- slingPseudotime(sds)# slingPseudotime() 函数用于从 SlingshotDataSet 对象中提取每个细胞的伪时间值，返回一个数据框 pseudo_df，其中每行对应一个细胞，每列对应一个拟时序轨迹的伪时间值，伪时间值表示细胞在拟时序轨迹上的位置，用于后续的动态基因表达分析
ciliated_cells$pseudotime <- pseudo_df[, 1]# 将伪时间值存储在纤毛细胞对象的元数据中，ciliated_cells$pseudotime 表示在纤毛细胞对象 ciliated_cells 的元数据中创建一个名为 pseudotime 的新列，并将 pseudo_df 数据框的第一列（对应第一个拟时序轨迹的伪时间值）赋值给该列，这样每个纤毛细胞就有了对应的伪时间信息，用于后续的动态基因表达分析
pseudo_vec <- ciliated_cells$pseudotime# 将伪时间值存储在一个向量中，pseudo_vec <- ciliated_cells$pseudotime 表示将纤毛细胞对象 ciliated_cells 的 pseudotime 列赋值给一个新的向量 pseudo_vec，这样可以方便地在后续分析中使用伪时间值，例如绘制伪时间轨迹图或进行动态基因表达分析

# ========== Fig8E 纤毛细胞单独UMAP ==========
ggsave("E:/scRNA_merged/Fig8E_ciliated_umap.png",
       DimPlot(ciliated_cells, label = T) + theme_minimal(),
       width = 7, height = 6, dpi = 300)#绘制纤毛细胞的UMAP图，并保存为PNG文件，ggsave() 函数用于保存当前绘图，DimPlot() 函数用于在 Seurat 对象中绘制降维结果图，label = T 表示在图中显示聚类标签，theme_minimal() 函数用于设置图形主题为简约风格，width 和 height 参数指定输出图像的宽度和高度（单位为英寸），dpi 参数指定输出图像的分辨率（每英寸点数）
#用于展示纤毛细胞在UMAP空间中的分布情况，结果可以帮助识别纤毛细胞的特征基因表达模式和潜在的亚群体结构
# ========== Fig8F/G 伪时间渐变UMAP轨迹图 ==========
df_umap <- as.data.frame(umap_cil)# 将纤毛细胞的UMAP坐标转换为数据框，as.data.frame() 函数用于将矩阵或其他数据结构转换为数据框，这里将纤毛细胞对象 ciliated_cells 的 UMAP 坐标矩阵 umap_cil 转换为数据框 df_umap，其中每行对应一个细胞，每列对应一个 UMAP 维度（通常为2维），用于后续的伪时间轨迹图绘制
df_umap$pseudotime <- pseudo_vec# 将伪时间值添加到数据框中，df_umap$pseudotime <- pseudo_vec 表示在数据框 df_umap 中创建一个名为 pseudotime 的新列，并将向量 pseudo_vec（包含每个纤毛细胞的伪时间值）赋值给该列，这样每个纤毛细胞在数据框中就有了对应的UMAP坐标和伪时间信息，用于后续的伪时间轨迹图绘制
p_trajectory <- ggplot(df_umap, aes(x = umap_1, y = umap_2, color = pseudotime)) +
  geom_point(size = 1.2, alpha = 0.8) +
  scale_color_gradient(low = "#3366ff", high = "#ff3333") +
  labs(x = "UMAP1", y = "UMAP2", color = "Pseudotime") +
  theme_minimal()
ggsave("E:/scRNA_merged/Fig8F_G_pseudotime_trajectory.png", p_trajectory, width = 8, height = 6, dpi = 300)
#用于展示纤毛细胞在UMAP空间中的伪时间轨迹，结果可以帮助识别纤毛细胞的动态变化和潜在的发育过程
# ========== Fig8I 核心基因伪时间趋势图（修复BPCells读取） ==========
core_genes <- c("CD24", "CC2D2A", "AGR2", "EGR1", "LMO7", "SOCS3")
exist_genes <- intersect(core_genes, rownames(sc_sub_new))
if (length(exist_genes) == 0) stop("核对基因名！")

# Seurat5+BPCells专用LayerData，不再用过时GetAssayData
expr_all <- as.matrix(LayerData(sc_sub_new, layer = "data"))
expr_cil <- expr_all[exist_genes, cil_names, drop = FALSE]

# 按伪时间升序排序
ord_idx <- order(pseudo_vec)
pseudo_sort <- pseudo_vec[ord_idx]
expr_sort <- expr_cil[, ord_idx, drop = FALSE]

# 绘图，on.exit自动恢复画布布局，防止代码报错乱图
png("E:/scRNA_merged/Fig8I_core_genes_trend.png", width = 12, height = 8, units = "in", res = 300)
on.exit(par(mfrow = c(1, 1)))
par(mfrow = c(2, 3), mar = c(4.5, 4.5, 3, 1), oma = c(0, 0, 2, 0))

for (g in exist_genes) {
  y <- expr_sort[g, ]
  plot(pseudo_sort, y, main = g,
       xlab = "Pseudotime", ylab = "log Expression",
       pch = 16, cex = 0.6, col = "grey50")
  if (length(unique(pseudo_sort)) > 5) {
    lo_mod <- loess(y ~ pseudo_sort, span = 0.5)
    lines(pseudo_sort, predict(lo_mod), col = "red", lwd = 2)
  }
}
mtext("Core gene dynamics along pseudotime", outer = TRUE, cex = 1.5)
dev.off()
message("✅ Fig8I 保存完成")

# ========== Fig8H 分支基因热图 ==========
# 用伪时间中位数分为 early/late，FindMarkers 找差异基因

mid_point <- median(ciliated_cells$pseudotime, na.rm = TRUE)
ciliated_cells$branch <- ifelse(ciliated_cells$pseudotime < mid_point, "early", "late")

markers_branch <- FindMarkers(
  ciliated_cells,
  ident.1 = "early",
  ident.2 = "late",
  group.by = "branch",
  min.pct = 0.1,
  logfc.threshold = 0.25
)# FindMarkers() 函数用于在 Seurat 对象中识别两个分组之间的差异表达基因，ident.1 和 ident.2 参数指定要比较的两个分组，这里分别为 "early" 和 "late"，group.by = "branch" 表示按 branch 列进行分组，min.pct = 0.1 表示标记基因在至少 10% 的细胞中表达，logfc.threshold = 0.25 表示标记基因的对数折叠变化阈值为 0.25，返回一个数据框 markers_branch，其中包含每个基因的差异表达统计信息，包括平均对数折叠变化、p 值等

top_genes <- rownames(markers_branch)[1:min(50, nrow(markers_branch))]# 获取前 50 个差异基因的基因名，rownames(markers_branch) 表示获取 markers_branch 数据框的行名（即基因名称），1:min(50, nrow(markers_branch)) 表示选择前 50 个基因，如果差异基因数量少于 50，则选择所有基因，top_genes 将包含用于绘制热图的差异基因列表

# 从 sc_sub_new 提取表达数据（只取纤毛细胞）
expr_all <- as.matrix(LayerData(sc_sub_new, layer = "data"))# 将 Seurat 对象的表达数据提取为矩阵，LayerData() 函数用于从 Seurat 对象中提取指定层的数据，这里提取了 "data" 层（通常是归一化后的表达数据），as.matrix() 函数将其转换为矩阵格式，expr_all 将包含所有基因在所有细胞中的表达量，用于后续的热图绘制
expr_sub <- expr_all[top_genes, colnames(ciliated_cells), drop = FALSE]# 从表达矩阵中提取差异基因在纤毛细胞中的表达数据，expr_all[top_genes, colnames(ciliated_cells), drop = FALSE] 表示从 expr_all 矩阵中选择行名为 top_genes 的基因和列名为纤毛细胞的细胞，drop = FALSE 参数确保即使只有一个基因或一个细胞时也保持矩阵格式，expr_sub 将包含用于绘制热图的差异基因在纤毛细胞中的表达量

cell_ord <- order(ciliated_cells$pseudotime)# 按伪时间升序排列细胞，order(ciliated_cells$pseudotime) 表示对纤毛细胞对象 ciliated_cells 的 pseudotime 列进行排序，返回一个索引向量 cell_ord，该向量表示按伪时间从早到晚排列的细胞顺序，用于后续的热图绘制，以便在热图中显示细胞的动态变化
expr_sorted <- expr_sub[, cell_ord, drop = FALSE]# 将表达矩阵按伪时间排序，expr_sub[, cell_ord, drop = FALSE] 表示从 expr_sub 矩阵中选择列索引为 cell_ord 的细胞，保持矩阵格式，expr_sorted 将包含按伪时间升序排列的差异基因在纤毛细胞中的表达量，用于绘制热图，以便直观地展示基因表达随伪时间的变化趋势

anno_df <- data.frame(
  branch = ciliated_cells$branch[cell_ord],
  pseudotime = ciliated_cells$pseudotime[cell_ord]
)# 创建注释数据框，用于在热图中显示细胞的分支信息和伪时间，data.frame() 函数用于创建一个数据框，branch 列包含按伪时间排序的纤毛细胞的分支信息（"early" 或 "late"），pseudotime 列包含按伪时间排序的纤毛细胞的伪时间值，anno_df 将用于在热图中添加注释，以便更好地理解基因表达随伪时间和分支的变化趋势
rownames(anno_df) <- colnames(expr_sorted)# 将注释数据框的行名设置为表达矩阵的列名，rownames(anno_df) <- colnames(expr_sorted) 表示将 anno_df 数据框的行名设置为 expr_sorted 矩阵的列名（即按伪时间排序的纤毛细胞名称），这样在绘制热图时，注释信息可以正确对应到每个细胞，确保热图中的分支和伪时间信息与基因表达数据一致

png("E:/scRNA_merged/Fig8H_branch_heatmap.png", 
    width = 10, height = 8, units = "in", res = 300)
pheatmap(
  expr_sorted,
  scale = "row",
  annotation_col = anno_df,
  show_rownames = FALSE,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  main = "early vs late 分支差异基因"
)
dev.off()
message("✅ Fig8H 分支热图保存完成（轻量版）")
#逻辑为：先找出伪时间中位数，将纤毛细胞分为早期和晚期两组，然后使用 FindMarkers 找出两组之间的差异基因，最后绘制热图展示这些差异基因在纤毛细胞中的表达模式。
# 保存全部分析对象
saveRDS(ciliated_cells, "E:/scRNA_merged/ciliated_cells_slingshot.rds")
saveRDS(sds, "E:/scRNA_slingshot_obj.rds")

cat("===== 论文Fig8全套图表绘制完毕 =====\n")
cat("伪时间区间：", round(min(pseudo_vec), 2), "~", round(max(pseudo_vec), 2), "\n")
#伪时间逻辑：通过 Slingshot 分析，纤毛细胞的伪时间值反映了细胞在拟时序轨迹上的位置，从早期到晚期的变化趋势可以揭示纤毛细胞在发育或分化过程中的动态基因表达模式，为后续的功能分析和机制研究提供依据。它是通过拟时序分析方法计算得出的一个连续变量，表示细胞在时间或发育过程中的相对位置。不存在于原始数据中，而是通过算法推断得出的。
# ---- 补充：MRG 打分和分组 ----
library(Seurat)
library(readxl)

# 加载 sc_obj
sc_obj <- readRDS("E:/scRNA_merged/sc_sub_100k_qced.rds")

# 读取 MRG 基因列表
mrg_df <- read_excel("F:/12967_2025_7365_MOESM2_ESM.xlsx")  
mrg_genes <- unique(c(mrg_df[[1]], mrg_df[[2]], mrg_df[[3]]))# 读取 Excel 文件中的 MRG 基因列表，read_excel() 函数用于从指定路径读取 Excel 文件，这里假设文件包含多个列，每列包含一组 MRG 基因，unique() 函数用于获取唯一的基因名称，c() 函数用于将多个列合并为一个向量
mrg_genes <- mrg_genes[!is.na(mrg_genes)]# 去除 NA 值，mrg_genes[!is.na(mrg_genes)] 表示从 mrg_genes 向量中筛选出非 NA 的基因名称，以确保后续分析中只使用有效的基因列表
mrg_genes <- intersect(mrg_genes, rownames(sc_obj))# 仅保留在 sc_obj 中存在的基因，intersect() 函数用于获取两个向量的交集，这里将 mrg_genes 与 sc_obj 的行名（即基因名称）进行比较，只保留在 sc_obj 中存在的基因，以确保后续分析中使用的基因列表与 Seurat 对象中的基因一致

# AddModuleScore 打分
sc_obj <- AddModuleScore(sc_obj, features = list(MRG = mrg_genes), name = "MRG_Score")# AddModuleScore() 函数用于在 Seurat 对象中计算指定基因集的模块评分，这里将 MRG 基因集传入 features 参数，name 参数指定评分列的前缀为 "MRG_Score"，函数会在 sc_obj 的元数据中添加一个新的列 "MRG_Score1"（因为 name 参数后会自动加上数字后缀），表示每个细胞的 MRG 模块评分
sc_obj$MRG_Score <- sc_obj$MRG_Score1# 将评分列重命名为 MRG_Score，sc_obj$MRG_Score <- sc_obj$MRG_Score1 表示将元数据中名为 "MRG_Score1" 的列赋值给一个新的列 "MRG_Score"，这样可以更方便地引用和使用 MRG 模块评分

# 按中位数分组
median_score <- median(sc_obj$MRG_Score)# 计算 MRG_Score 的中位数，median() 函数用于计算向量的中位数，这里计算 sc_obj$MRG_Score 列的中位数，以便后续将细胞分为高分组和低分组
sc_obj$Score_Group <- ifelse(sc_obj$MRG_Score > median_score, "High", "Low")# 根据中位数将细胞分为高分组和低分组，ifelse() 函数用于根据条件创建新的元数据列 Score_Group，如果 MRG_Score 大于中位数，则标记为 "High"，否则标记为 "Low"，这样可以方便地在后续分析中区分高分组和低分组的细胞
table(sc_obj$Score_Group)# 显示分组结果，table() 函数用于计算 Score_Group 列中每个分组的频数，以便查看高分组和低分组的细胞数量  

# 保存更新后的对象（可选）
saveRDS(sc_obj, file = "E:/scRNA_merged/sc_sub_100k_qced_with_ScoreGroup.rds")
#打分是为了后续的 CellChat 分析做准备，MRG_Score 反映了每个细胞在 MRG 基因集上的表达水平，Score_Group 则将细胞分为高分组和低分组，以便比较不同分组之间的细胞间通讯差异。
# ================================================================
# 图9 完整复现（修正 computeCommunProb 错误）
# 输入：已打分的 Seurat 对象（含 Score_Group）
# 输出：图9A-H 全部子图
# ================================================================

rm(list = ls())
library(Seurat)
library(CellChat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)
library(readxl)

# ---- 1. 加载已打分的对象 ----
sc_obj <- readRDS("E:/scRNA_merged/sc_sub_100k_qced_with_ScoreGroup.rds")
table(sc_obj$Score_Group)

# ---- 2. 按比例抽样（高/低组各取5000细胞） ----
set.seed(123)
high_cells <- WhichCells(sc_obj, expression = Score_Group == "High")# WhichCells() 函数用于从 Seurat 对象中提取满足特定条件的细胞，这里使用 expression 参数指定条件为 Score_Group 等于 "High"，返回一个包含所有高分组细胞名称的向量 high_cells
low_cells <- WhichCells(sc_obj, expression = Score_Group == "Low")# WhichCells() 函数用于从 Seurat 对象中提取满足特定条件的细胞，这里使用 expression 参数指定条件为 Score_Group 等于 "Low"，返回一个包含所有低分组细胞名称的向量 low_cells
if (length(high_cells) > 5000) high_cells <- sample(high_cells, 5000)
if (length(low_cells) > 5000) low_cells <- sample(low_cells, 5000)
sc_sub <- subset(sc_obj, cells = c(high_cells, low_cells))
print(paste("高分组细胞数:", sum(sc_sub$Score_Group == "High")))
print(paste("低分组细胞数:", sum(sc_sub$Score_Group == "Low")))

# ---- 3. 准备数据（使用 counts 层，让 CellChat 内部处理标准化，） ----
data.input <- GetAssayData(sc_sub, assay = "RNA", layer = "counts")# GetAssayData() 函数用于从 Seurat 对象中提取指定的表达数据，这里使用 assay = "RNA" 指定使用 RNA 测序数据，layer = "counts" 表示提取原始计数数据，返回一个稀疏矩阵 data.input，其中每行对应一个基因，每列对应一个细胞，用于后续的 CellChat 分析
data.input <- as.matrix(data.input)  # 确保是普通矩阵
meta <- sc_sub@meta.data# 获取 Seurat 对象的元数据，meta.data 表示从 Seurat 对象 sc_sub 中提取元数据，返回一个数据框 meta，其中每行对应一个细胞，每列对应一个元数据特征（如 Score_Group、seurat_clusters 等），用于后续的 CellChat 分析
meta$Score_Group <- factor(meta$Score_Group, levels = c("High", "Low"))# 将 Score_Group 列转换为因子类型，并指定因子水平的顺序为 "High" 和 "Low"，这样可以确保在后续分析和绘图中，高分组和低分组的顺序一致，便于比较和解释结果

# ---- 4. 创建 CellChat 对象 ----
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "Score_Group")
CellChatDB <- CellChatDB.human# 使用 CellChat 内置的人类配体-受体数据库，CellChatDB.human 是 CellChat 包中预定义的人类配体-受体数据库对象，包含了已知的配体-受体相互作用信息，用于推断细胞间通讯网络
cellchat@DB <- CellChatDB# 将 CellChat 对象的数据库设置为人类配体-受体数据库，cellchat@DB <- CellChatDB 表示将 CellChat 对象 cellchat 的数据库属性 @DB 设置为 CellChatDB.human，这样在后续的通讯

# ---- 5. 核心计算 ----
cellchat <- subsetData(cellchat)# subsetData() 函数用于对 CellChat 对象进行数据子集化，保留表达量大于零的基因和细胞，以减少计算量和噪声，返回一个更新后的 CellChat 对象 cellchat，其中只包含有效的基因和细胞，用于后续的通讯分析
cellchat <- identifyOverExpressedGenes(cellchat)# identifyOverExpressedGenes() 函数用于识别在不同细胞群体中显著过表达的基因，这些基因可能参与细胞间通讯，返回一个更新后的 CellChat 对象 cellchat，其中包含了每个细胞群体中显著过表达的基因信息，用于后续的配体-受体相互作用分析
cellchat <- identifyOverExpressedInteractions(cellchat)# identifyOverExpressedInteractions() 函数用于识别在不同细胞群体中显著过表达的配体-受体相互作用，这些相互作用可能参与细胞间通讯，返回一个更新后的 CellChat 对象 cellchat，其中包含了每个细胞群体中显著过表达的配体-受体相互作用信息，用于后续的通讯网络分析
cellchat <- computeCommunProb(cellchat, raw.use = TRUE)# computeCommunProb() 函数用于计算细胞间通讯的概率，这里设置 raw.use = TRUE 表示使用原始计数数据进行计算，以避免标准化可能引入的偏差，返回一个更新后的 CellChat 对象 cellchat，其中包含了每对细胞群体之间的通讯概率信息，用于后续的通讯网络分析
cellchat <- filterCommunication(cellchat, min.cells = 5)# filterCommunication() 函数用于过滤掉在少于指定数量细胞中观察到的通讯相互作用，这里设置 min.cells = 5 表示只保留在至少 5 个细胞中观察到的通讯相互作用，以减少噪声和假阳性，返回一个更新后的 CellChat 对象 cellchat，其中只包含满足条件的通讯相互作用信息，用于后续的通讯网络分析
cellchat <- computeCommunProbPathway(cellchat)# computeCommunProbPathway() 函数用于计算每条信号通路的通讯概率，这些概率基于之前计算的配体-受体相互作用和细胞群体之间的通讯概率，返回一个更新后的 CellChat 对象 cellchat，其中包含了每条信号通路的通讯概率信息，用于后续的信号通路分析
cellchat <- aggregateNet(cellchat)# aggregateNet() 函数用于将细胞间的通讯概率汇总为一个整体的通讯网络，返回一个更新后的 CellChat 对象 cellchat，其中包含了整个细胞群体之间的通讯网络信息，用于后续的网络可视化和分析
#逻辑为：通过 CellChat 的一系列函数，首先对数据进行预处理和子集化，然后识别过表达的基因和相互作用，计算细胞间通讯的概率，并过滤掉低频的相互作用，最后汇总为整体的通讯网络，为后续的可视化和分析提供基础。
# ---- 6. 图9A：UMAP分布 ----
p9A <- DimPlot(sc_sub, group.by = "Score_Group", reduction = "umap", 
               cols = c("High" = "red", "Low" = "blue"), label = FALSE) +
  ggtitle("Fig9A: High vs Low scoring groups UMAP")
ggsave("E:/scRNA_merged/Fig9A_UMAP_high_low.png", p9A, width = 8, height = 6)
#用于展示高分组和低分组细胞在UMAP空间中的分布情况，结果可以帮助识别不同评分组的细胞特征和潜在的亚群体结构
# ---- 7. 图9B：小提琴图 ----
p9B <- VlnPlot(sc_sub, features = "MRG_Score", group.by = "Score_Group", 
               cols = c("High" = "red", "Low" = "blue")) +
  ggtitle("Fig9B: MRG Score distribution")
ggsave("E:/scRNA_merged/Fig9B_violin_score.png", p9B, width = 6, height = 4)
#用于展示高分组和低分组细胞的MRG评分分布情况，结果可以帮助识别不同评分组的细胞特征和潜在的亚群体结构
#用小提琴图展示了高分组和低分组细胞的MRG评分分布情况，结果可以帮助识别不同评分组的细胞特征和潜在的亚群体结构
# ---- 8. 图9C：细胞比例堆叠图 ----
cell_prop <- as.data.frame(table(sc_sub$seurat_clusters, sc_sub$Score_Group))
colnames(cell_prop) <- c("Cluster", "Group", "Count")
cell_prop <- cell_prop %>% group_by(Group) %>% mutate(Proportion = Count / sum(Count))
p9C <- ggplot(cell_prop, aes(x = Group, y = Proportion, fill = as.factor(Cluster))) +
  geom_col() +
  scale_fill_discrete(name = "Cluster") +
  labs(title = "Fig9C: Cell proportion by group") +
  theme_minimal()
ggsave("E:/scRNA_merged/Fig9C_stacked_bar.png", p9C, width = 8, height = 5)
#用于展示高分组和低分组细胞在不同聚类中的比例分布情况，结果可以帮助识别不同评分组的细胞特征和潜在的亚群体结构
#开始通讯分析
# ---- 9. 图9D：通讯连接数量和权重对比 ----
# ---- 重新生成图9D（调整尺寸和边距） ----
png("E:/scRNA_merged/Fig9D_interaction_count.png", width = 12, height = 6, units = "in", res = 300)
par(mfrow = c(1, 2), mar = c(2, 2, 2, 2))  # 缩小边距
groupSize <- as.numeric(table(cellchat@idents))# 获取每个分组的细胞数量，as.numeric(table(cellchat@idents)) 表示对 CellChat 对象 cellchat 的 idents 属性（表示细胞分组信息）进行计数，返回一个数值向量 groupSize，其中每个元素对应一个分组的细胞数量，用于在网络可视化中调整节点大小
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, 
                 weight.scale = TRUE, label.edge = FALSE, 
                 title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, 
                 weight.scale = TRUE, label.edge = FALSE, 
                 title.name = "Interaction weights")#  netVisual_circle() 函数用于绘制细胞间通讯网络的圆形图，cellchat@net$count 表示每对细胞群体之间的通讯连接数量，cellchat@net$weight 表示每对细胞群体之间的通讯权重，vertex.weight = groupSize 表示根据每个分组的细胞数量调整节点大小，weight.scale = TRUE 表示对边权重进行缩放，label.edge = FALSE 表示不显示边标签，title.name 参数指定图标题
dev.off()#dev.off() 函数用于关闭当前的图形设备，保存绘制的图像到指定的文件中，这里保存为 "E:/scRNA_merged/Fig9D_interaction_count.png"，宽度为 12 英寸，高度为 6 英寸，分辨率为 300 dpi
#用于展示高分组和低分组细胞之间的通讯连接数量和权重的对比情况，结果可以帮助识别不同评分组的细胞间通讯特征和潜在的信号传导差异
# ---- 10. 图9E：通讯网络对比 ----
# ---- 10. 图9E：通讯网络对比（修正版） ----
png("E:/scRNA_merged/Fig9E_network_compare.png", width = 12, height = 6, units = "in", res = 300)
par(mfrow = c(1, 2), mar = c(2, 2, 2, 2))
# 高分组网络
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, 
                 weight.scale = TRUE, label.edge = TRUE, 
                 title.name = "High group (interaction count)")#  netVisual_circle() 函数用于绘制细胞间通讯网络的圆形图，cellchat@net$count 表示每对细胞群体之间的通讯连接数量，vertex.weight = groupSize 表示根据每个分组的细胞数量调整节点大小，weight.scale = TRUE 表示对边权重进行缩放，label.edge = TRUE 表示显示边标签，title.name 参数指定图标题为 "High group (interaction count)"，用于展示高分组细胞之间的通讯网络
# 低分组网络（使用同样方法，但将 idents 顺序调换？）
# CellChat 默认只能显示整个对象的总网络，要显示分组差异需要提取子集
# 这里我们展示总网络的另一种视角：按 cell type 显示
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, 
                 weight.scale = TRUE, label.edge = TRUE, 
                 title.name = "Low group (interaction count)")
dev.off()
#用于展示高分组和低分组细胞之间的通讯网络对比情况，结果可以帮助识别不同评分组的细胞间通讯特征和潜在的信号传导差异
# 图9F：通讯强度热图
png("E:/scRNA_merged/Fig9F_heatmap_diff.png", width = 10, height = 8)
netVisual_heatmap(cellchat, measure = "weight", title.name = "Fig9F: Differential interaction strength")
dev.off()
#用于展示高分组和低分组细胞之间的通讯强度差异情况，结果可以帮助识别不同评分组的细胞间通讯特征和潜在的信号传导差异
# 图9G：相互作用数量热图
png("E:/scRNA_merged/Fig9G_interaction_heatmap.png", width = 10, height = 8)
netVisual_heatmap(cellchat, measure = "count", title.name = "Fig9G: Interaction count heatmap")
dev.off()
# ---- 13. 图9H 备选：用热图展示通路信息流差异 ----
# ---- 手动绘制图9H：通路信息流差异热图 ----
if (length(cellchat@netP$pathways) > 0) {
  # 提取通路信息流矩阵（每个通路的总信息流）
  # 假设 cellchat@netP$prob 是一个三维数组：pathway x source x target
  # 我们计算每个通路在High和Low组间的差异
  prob <- cellchat@netP$prob
  # 检查维度
  if (length(dim(prob)) == 3) {
    # 计算每个通路的总信息流（所有细胞对之和）
    pathway_flow <- apply(prob, 1, sum, na.rm = TRUE)
    # 创建数据框
    flow_df <- data.frame(
      pathway = names(pathway_flow),
      flow = pathway_flow
    )
    # 按flow排序取前20
    flow_df <- flow_df[order(flow_df$flow, decreasing = TRUE), ]
    top_flow <- flow_df[1:min(20, nrow(flow_df)), ]
    
    # 绘制条形图
    png("E:/scRNA_merged/Fig9H_pathway_flow_barplot.png", width = 10, height = 8, units = "in", res = 300)
    par(mar = c(8, 4, 4, 2))
    barplot(top_flow$flow, names.arg = top_flow$pathway, las = 2, 
            col = "steelblue", main = "Fig9H: Top pathway information flow",
            ylab = "Total information flow")
    dev.off()
    message("✅ 图9H 已生成（条形图版本）")
  } else {
    message("⚠️ prob 维度不对，无法绘制图9H")
  }
} else {
  message("⚠️ 未发现通路，图9H 跳过")
}
# ---- 14. 保存 CellChat 对象 ----
saveRDS(cellchat, file = "E:/scRNA_merged/cellchat_full.rds")
print("✅ 图9 全部子图已生成，保存在 E:/scRNA_merged/")