# Run sections from the project root. Use an isolated working copy.
library(data.table)
library(Seurat)
library(ggplot2)
library(patchwork)
library(ggrepel)
library(grid)
library(survival)
for (d in c("data_proc","data_raw/scRNA","results/scRNA","results/figures/final",
            "data_raw/drug","results/drug","results/spatial","results/tables"))
  dir.create(d, recursive=TRUE, showWarnings=FALSE)

# ===== 第五课：单细胞分析（GSE152048） =====
# 107. 准备 11 个样本的编号和下载地址
samples = c("BC2", "BC3", "BC5", "BC6", "BC10", "BC11", "BC16", "BC17", "BC20", "BC21", "BC22")
base    = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152048/suppl/"
files   = paste0("GSE152048_", samples, ".matrix.tar.gz")
dest    = file.path("data_raw/scRNA", files)

for (i in seq_along(files)) if (!file.exists(dest[i]))
  download.file(paste0(base,files[i]),dest[i],mode="wb")

# 115. 用 curl 下载 GSE152048 的样本信息文件（很小）
mx_url  = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152048/matrix/GSE152048_series_matrix.txt.gz"
mx_file = "data_raw/scRNA/GSE152048_series_matrix.txt.gz"
system2("curl", c("-L", "-o", mx_file, mx_url))
file.size(mx_file)

# 116. 读入文件，只保留以 "!Sample_" 开头的样本信息行
mx_lines = readLines(gzfile(mx_file))
smp      = grep("^!Sample_", mx_lines, value = TRUE)

# 117. 显示样本名称和特征描述
grep("^!Sample_title|^!Sample_characteristics|^!Sample_source", smp, value = TRUE)
# 118. 挑出标题行和所有特征行
sel = grep("^!Sample_title|^!Sample_characteristics", smp, value = TRUE)

# 119. 每一行按制表符拆开、去掉引号，拼成一张表（每个 GSM 一行）
parts = lapply(sel, function(l) gsub('"', "", strsplit(l, "\t")[[1]]))
meta  = as.data.table(setNames(lapply(parts, `[`, -1), make.unique(sapply(parts, `[`, 1))))
dim(meta)

# 120. 从标题里取出病人编号（"BC2 1" → "BC2"）
meta[, patient := sub(" .*", "", `!Sample_title`)]

# 121. 每个病人只保留一行，显示所有特征
meta_pt = unique(meta[, !"!Sample_title"])
meta_pt
# 122. 根据原文给每个病人加上病灶类型
meta_pt[, lesion := "Primary"]
meta_pt[patient %in% c("BC10", "BC17"), lesion := "Lung_metastasis"]
meta_pt[patient == "BC11",              lesion := "Recurrent"]
meta_pt[patient %in% c("BC20", "BC22"), lesion := "Primary_or_Recurrent"]

# 123. 简化肿瘤类型这一列的写法
meta_pt[, histology := sub("tumor type: ", "", `!Sample_characteristics_ch1`)]
meta_pt = meta_pt[, .(patient, histology, lesion)]
meta_pt

# 124. 保存，以后读单细胞数据时用
fwrite(meta_pt, "data_proc/scRNA_sample_meta.csv")
# 109. 检查 11 个文件的大小（单位 MB）
round(file.size(dest) / 1024^2, 1)

# 110. 逐个解压到各自的文件夹
for (i in seq_along(files)) {
  untar(dest[i], exdir = file.path("data_raw/scRNA", samples[i]))
}

# 111. 看 BC2 解压出来的文件结构（显示完整路径）
list.files("data_raw/scRNA/BC2", recursive = TRUE, full.names = TRUE)
# 128. 确认 11 个样本都是同样的结构（每个应该是 3 个文件）
sapply(samples, function(s) length(list.files(file.path("data_raw/scRNA", s, s))))

# 129. 先试读 BC2，看矩阵大小（行 = 基因数，列 = 细胞数）
m = Read10X(file.path("data_raw/scRNA", "BC2", "BC2"))
dim(m)
rm(m)

# 130. 逐个读入 11 个样本，每个建成一个 Seurat 对象（要几分钟）
obj_list = lapply(samples, function(s) {
  m = Read10X(file.path("data_raw/scRNA", s, s))
  o = CreateSeuratObject(m, project = s, min.cells = 3, min.features = 200)
  o$patient = s
  o
})

# 131. 合并成一个对象，细胞编号前面加上样本名，防止重复
sc = merge(obj_list[[1]], obj_list[-1], add.cell.ids = samples)
rm(obj_list); gc()

# 132. 加上病灶类型和组织学类型，看每个样本的细胞数，保存
sc$lesion    = meta_pt$lesion[match(sc$patient, meta_pt$patient)]
sc$histology = meta_pt$histology[match(sc$patient, meta_pt$patient)]
table(sc$patient)
ncol(sc)
saveRDS(sc, "data_proc/sc_raw.rds")
# 133. 看看 BC10、BC11、BC17 多出来的是什么文件
list.files(file.path("data_raw/scRNA", c("BC10", "BC11", "BC17"), c("BC10", "BC11", "BC17")))

# 134. 确认基因名的格式，再计算每个细胞的线粒体基因比例
head(rownames(sc), 5)
sc[["percent.mt"]] = PercentageFeatureSet(sc, pattern = "^MT-")

# 135.（修正版）每个样本 3 个质控指标的中位数
qc = as.data.table(sc@meta.data)
qc[, .(cells    = .N,
       nFeature = median(as.numeric(nFeature_RNA)),
       nCount   = median(as.numeric(nCount_RNA)),
       mt_pct   = round(median(percent.mt), 1)), by = patient]

# 136. 画小提琴图，按样本分开看分布，并保存
p_qc = VlnPlot(sc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
               group.by = "patient", pt.size = 0, ncol = 1)
p_qc
ggplot2::ggsave("results/scRNA/qc_violin_before.pdf", p_qc, width = 10, height = 10)
# 137. 每个样本分别计算基因数的上限（对数尺度：中位数 + 3 倍 MAD）
qc[, f_hi := 10^(median(log10(nFeature_RNA)) + 3 * mad(log10(nFeature_RNA))), by = patient]

# 138. 标记每个细胞是否通过质控（3 个条件同时满足）
qc[, keep := nFeature_RNA >= 300 & nFeature_RNA <= f_hi & percent.mt < 20]

# 139. 看每个样本的上限，以及过滤前后的细胞数
qc[, .(f_hi   = round(f_hi[1]),
       before = .N,
       after  = sum(keep),
       kept   = paste0(round(100 * mean(keep), 1), "%")), by = patient]

# 140. 执行过滤，看剩下多少细胞
sc = sc[, qc$keep]
ncol(sc)

# 141. 保存质控后的数据（要等 1–3 分钟）
saveRDS(sc, "data_proc/sc_qc.rds")
library(scDblFinder)

# 143. 合并各样本的数据层，再转换成 scDblFinder 需要的格式
sc  = JoinLayers(sc)
sce = as.SingleCellExperiment(sc)

# 144. 按样本分别检测双细胞（可能要 10–20 分钟）
set.seed(123)
sce = scDblFinder(sce, samples = "patient")

# 145. 把结果放回 Seurat 对象，看每个样本有多少双细胞
sc$dbl = sce$scDblFinder.class
rm(sce); gc()
table(sc$patient, sc$dbl)

# 146. 只保留单细胞（singlet），保存（要等 1–3 分钟）
sc = subset(sc, dbl == "singlet")
ncol(sc)
saveRDS(sc, "data_proc/sc_qc.rds")
# 147. 标准化 → 找 2000 个高变基因 → 缩放 → PCA（要几分钟）
sc = NormalizeData(sc)
sc = FindVariableFeatures(sc, nfeatures = 2000)
sc = ScaleData(sc)
sc = RunPCA(sc, npcs = 30)

library(harmony)
sc = RunHarmony(sc, group.by.vars = "patient")

# 149. 用 Harmony 校正后的结果做聚类和 UMAP（要几分钟）
sc = FindNeighbors(sc, reduction = "harmony", dims = 1:30)
sc = FindClusters(sc, resolution = 0.5)
sc = RunUMAP(sc, reduction = "harmony", dims = 1:30)

# 150. 画两张 UMAP 图：按聚类上色、按病人上色
p1 = DimPlot(sc, group.by = "seurat_clusters", label = TRUE) + NoLegend()
p2 = DimPlot(sc, group.by = "patient")
p1 + p2
ggplot2::ggsave("results/scRNA/umap_cluster_patient.pdf", p1 + p2, width = 14, height = 6)

# 151. 保存（要等几分钟）
saveRDS(sc, "data_proc/sc_harmony.rds")
# 152. 列出各类细胞的经典标志基因
markers = list(
  Osteoblastic  = c("RUNX2", "ALPL", "IBSP", "COL1A1"),
  Chondroblastic = c("SOX9", "ACAN", "COL2A1"),
  Osteoclast    = c("ACP5", "CTSK", "MMP9"),
  Myeloid       = c("CD74", "LYZ", "CD68", "CD14"),
  T_NK          = c("CD3E", "IL7R", "NKG7", "GNLY"),
  B_Plasma      = c("MS4A1", "MZB1", "IGHG1"),
  Fibroblast    = c("DCN", "LUM"),
  MSC           = c("CXCL12", "SFRP2", "MME"),
  Endothelial   = c("PECAM1", "VWF", "EGFL7"),
  Pericyte      = c("RGS5", "ACTA2"),
  Proliferating = c("MKI67", "TOP2A")
)

# 153. 画气泡图：每个群 × 每个标志基因
p_dot = DotPlot(sc, features = markers, group.by = "seurat_clusters") + RotatedAxis()
p_dot
ggplot2::ggsave("results/scRNA/dotplot_markers.pdf", p_dot, width = 18, height = 7)

# 154. 每个群自动找出最特异的基因（每群随机抽 500 个细胞，速度快很多）
set.seed(123)
sc_ds = subset(sc, downsample = 500)
mk    = FindAllMarkers(sc_ds, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5)
top5  = as.data.table(mk)[order(cluster, -avg_log2FC)][, head(.SD, 5), by = cluster]
top5[, .(genes = paste(gene, collapse = ", ")), by = cluster]
rm(sc_ds); gc()
# 155. 看 17 号（肌肉）和 20 号（肺）群的细胞来自哪些病人
table(sc$seurat_clusters, sc$patient)[c("17", "20"), ]

p_b = FeaturePlot(sc, features = c("MZB1", "MS4A1", "JCHAIN", "CD79A"), order = TRUE, ncol = 2)
p_b
# 157. 把 21 个群对应到 10 个细胞大类
anno = c("0"  = "OS_Osteoblastic",   "1"  = "Myeloid",          "2"  = "OS_Osteoblastic",
         "3"  = "OS_Osteoblastic",   "4"  = "OS_Chondroblastic", "5"  = "OS_Osteoblastic",
         "6"  = "Osteoclast",        "7"  = "T_NK",             "8"  = "Endothelial",
         "9"  = "Myeloid",           "10" = "Myeloid",          "11" = "Pericyte",
         "12" = "Myeloid",           "13" = "Fibroblast_MSC",   "14" = "OS_Osteoblastic",
         "15" = "OS_Osteoblastic",   "16" = "OS_Osteoblastic",  "17" = "Myocyte",
         "18" = "OS_Osteoblastic",   "19" = "OS_Chondroblastic", "20" = "Lung_epithelial")
sc$celltype = unname(anno[as.character(sc$seurat_clusters)])
table(sc$celltype)

# 158. 画带细胞类型标签的 UMAP
p_ct = DimPlot(sc, group.by = "celltype", label = TRUE, repel = TRUE) + NoLegend()
p_ct
ggplot2::ggsave("results/scRNA/umap_celltype.pdf", p_ct, width = 8, height = 7)

# 159. 验证：肺上皮（20 号）和肌肉（17 号）的细胞来自哪些病人
table(sc$celltype, sc$patient)[c("Lung_epithelial", "Myocyte"), ]

# 160. 保存注释好的对象（要等几分钟）
saveRDS(sc, "data_proc/sc_annotated.rds")
# 161. 定义四层锰代谢基因集
mn_sets = list(
  T1_Transport     = c("SLC39A8", "SLC39A14", "SLC30A10", "SLC11A2", "ATP2C1", "ATP13A1", "TMEM165", "TFRC"),
  T2_Enzyme        = c("SOD2", "ARG1", "ARG2", "GLUL", "PC", "PPM1A", "PPM1B"),
  T3_Glycosylation = c("B4GALT1", "GALNT1", "GALNT2", "XYLT1", "B3GAT3", "MGAT1"),
  T4_STING         = c("CGAS", "STING1", "TBK1", "IRF3", "IFNB1", "CXCL10", "ISG15")
)

# 162. 检查每个基因在数据里是否存在（不存在的会列出来）
all_g = unlist(mn_sets)
all_g[!all_g %in% rownames(sc)]

# 163. 去掉两类"污染"的正常组织细胞，只分析肿瘤及其微环境
sc_tme = subset(sc, celltype %in% c("Myocyte", "Lung_epithelial"), invert = TRUE)
ncol(sc_tme)

# 165. 确认 TMEM173 存在，看 ARG1 在原始数据里有没有
c("TMEM173", "ARG1") %in% rownames(sc)

# 166. 更新基因集：STING1 换成 TMEM173，去掉 ARG1
mn_sets$T4_STING  = c("CGAS", "TMEM173", "TBK1", "IRF3", "IFNB1", "CXCL10", "ISG15")
mn_sets$T2_Enzyme = setdiff(mn_sets$T2_Enzyme, "ARG1")

# 164. 画气泡图：每类细胞 × 每个锰基因
p_mn = DotPlot(sc_tme, features = mn_sets, group.by = "celltype") + RotatedAxis()
p_mn
ggplot2::ggsave("results/scRNA/dotplot_mn_genes.pdf", p_mn, width = 16, height = 6)

# 167. 计算两个评分：锰稳态评分（T1–T3 合并）和 STING 评分（T4）
mn_homeo = unique(unlist(mn_sets[c("T1_Transport", "T2_Enzyme", "T3_Glycosylation")]))
sc_tme   = AddModuleScore(sc_tme, features = list(mn_homeo),       name = "Mn_score")
sc_tme   = AddModuleScore(sc_tme, features = list(mn_sets$T4_STING), name = "STING_score")

# 168. 画小提琴图：两个评分在各类细胞中的分布
p_sc = VlnPlot(sc_tme, features = c("Mn_score1", "STING_score1"),
               group.by = "celltype", pt.size = 0, ncol = 1)
# 169. 四个层级分别计算评分（会生成 Tier1、Tier2、Tier3、Tier4 四列）
sc_tme = AddModuleScore(sc_tme, features = mn_sets, name = "Tier")

# 170. 每类细胞、每个评分的中位数，做成表格
sc_md = as.data.table(sc_tme@meta.data)
score_tab = sc_md[, .(T1_Transport = median(Tier1), T2_Enzyme = median(Tier2),
                      T3_Glyco     = median(Tier3), T4_STING  = median(Tier4),
                      Mn_total     = median(Mn_score1)), by = celltype]
score_tab[, (2:6) := lapply(.SD, round, 3), .SDcols = 2:6]
score_tab[order(-T1_Transport)]

# 171. 画热图：每类细胞 × 四个层级的平均评分
score_mat = as.matrix(score_tab[, .(T1_Transport, T2_Enzyme, T3_Glyco, T4_STING)])
rownames(score_mat) = score_tab$celltype
pheatmap::pheatmap(score_mat, scale = "column", cluster_cols = FALSE,
                   display_numbers = TRUE, number_format = "%.2f",
                   filename = "results/scRNA/heatmap_mn_tiers.pdf", width = 6, height = 5)
pheatmap::pheatmap(score_mat, scale = "column", cluster_cols = FALSE,
                   display_numbers = TRUE, number_format = "%.2f")
p_sc
ggplot2::ggsave("results/scRNA/vln_mn_sting_score.pdf", p_sc, width = 10, height = 8)
# 173. 关掉所有画图设备，清空状态

# 174. 重新保存热图的 PDF
pheatmap::pheatmap(score_mat, scale = "column", cluster_cols = FALSE,
                   display_numbers = TRUE, number_format = "%.2f",
                   filename = "results/scRNA/heatmap_mn_tiers.pdf", width = 6, height = 5)

# 175. 检查 PDF 的大小（单位 KB），正常应该是几 KB 以上，不是 0
round(file.size("results/scRNA/heatmap_mn_tiers.pdf") / 1024, 1)

# 176. 在 Plots 窗口里再显示一次
pheatmap::pheatmap(score_mat, scale = "column", cluster_cols = FALSE,
                   display_numbers = TRUE, number_format = "%.2f")
# 172. 保存带有评分的对象（要等几分钟）
saveRDS(sc_tme, "data_proc/sc_tme_scored.rds")
fwrite(score_tab, "results/scRNA/mn_tier_scores_by_celltype.csv")
# ===== 第六课：按病人统计与病灶比较 =====

# 177. 准备：如果 R 重启过，先加载包和第五课的结果（没重启可以跳过读文件那一行）
library(data.table); library(Seurat); library(ggplot2)
# sc_tme = readRDS("data_proc/sc_tme_scored.rds")
md = as.data.table(sc_tme@meta.data)

# 178. 每个病人 × 每类细胞，计算四个层级评分的平均值（伪批量）
pb = md[, .(n_cells = .N,
            T1_Transport = mean(Tier1), T2_Enzyme = mean(Tier2),
            T3_Glyco     = mean(Tier3), T4_STING  = mean(Tier4)),
        by = .(patient, lesion, celltype)]

# 179. 只保留细胞数 ≥ 20 的组合（太少的平均值不稳定），看每类细胞有几个病人
pb = pb[n_cells >= 20]
pb[, .N, by = celltype][order(-N)]

# 180. 画箱线图：每个点是一个病人
pb_long = melt(pb, id.vars = c("patient", "lesion", "celltype", "n_cells"),
               variable.name = "tier", value.name = "score")
p_pb = ggplot(pb_long, aes(x = reorder(celltype, score), y = score)) +
  geom_boxplot(outlier.shape = NA, fill = "grey90") +
  geom_jitter(aes(color = lesion), width = 0.15, size = 1.5) +
  facet_wrap(~ tier, scales = "free_y", ncol = 2) +
  coord_flip() + theme_bw() + labs(x = NULL, y = "Mean module score per patient")
p_pb
ggsave("results/scRNA/pseudobulk_tiers_boxplot.pdf", p_pb, width = 10, height = 8)

# 181. Kruskal-Wallis 检验：每个层级的评分在不同细胞类型之间是否有差异
pb_long[, .(p_value = kruskal.test(score ~ celltype)$p.value), by = tier]
# 182. 把数据变宽：每行一个病人，每列一类细胞
wide = dcast(pb_long, patient + tier ~ celltype, value.var = "score")

# 183. 定义要比较的几组（都是和成骨型肿瘤细胞比）
comps = data.table(
  tier  = c("T1_Transport", "T1_Transport",      "T2_Enzyme", "T3_Glyco",       "T4_STING",    "T4_STING", "T4_STING"),
  cell  = c("Osteoclast",   "OS_Chondroblastic", "Myeloid",   "Fibroblast_MSC", "Endothelial", "Pericyte", "T_NK")
)

# 184. 逐组做配对 Wilcoxon 检验（只用两类细胞都有数据的病人）
comps[, c("n_pt", "median_diff", "p") := {
  d  = wide[tier == .BY$tier]
  x  = d[[cell]]; y = d[["OS_Osteoblastic"]]
  ok = !is.na(x) & !is.na(y)
  list(sum(ok), round(median(x[ok] - y[ok]), 3), wilcox.test(x[ok], y[ok], paired = TRUE)$p.value)
}, by = .(tier, cell)]

# 185. 多重检验校正（BH 法），显示结果
comps[, p_adj := p.adjust(p, method = "BH")]
comps[, `:=`(p = signif(p, 3), p_adj = signif(p_adj, 3))]
comps
fwrite(comps, "results/scRNA/pseudobulk_paired_tests.csv")
# 185b. 统计每组比较中，有几个病人的差值是正的（方向一致）
comps[, n_consistent := {
  d = wide[tier == .BY$tier]; x = d[[cell]]; y = d[["OS_Osteoblastic"]]
  ok = !is.na(x) & !is.na(y); sum(x[ok] > y[ok])
}, by = .(tier, cell)]
comps[, .(tier, cell, n_pt, n_consistent, p_adj)]
fwrite(comps, "results/scRNA/pseudobulk_paired_tests.csv")
# 186. 只看成骨型肿瘤细胞，把病灶分成两组：原发 vs 转移/复发（去掉分类不明的 BC20、BC22）
os_pb = pb[celltype == "OS_Osteoblastic" & lesion != "Primary_or_Recurrent"]
os_pb[, group := ifelse(lesion == "Primary", "Primary", "Met_or_Rec")]
os_pb[, .(patient, lesion, group, T1_Transport, T2_Enzyme, T3_Glyco, T4_STING)]

# 187. 两组的中位数和 Wilcoxon 检验（样本量小，仅供参考）
os_long = melt(os_pb, id.vars = c("patient", "group"),
               measure.vars = c("T1_Transport", "T2_Enzyme", "T3_Glyco", "T4_STING"),
               variable.name = "tier", value.name = "score")
os_long[, .(Primary    = round(median(score[group == "Primary"]), 3),
            Met_or_Rec = round(median(score[group == "Met_or_Rec"]), 3),
            p          = signif(wilcox.test(score ~ group)$p.value, 3)), by = tier]

# 188. 画图：每个点是一个病人
p_les = ggplot(os_long, aes(x = group, y = score, color = group)) +
  geom_boxplot(outlier.shape = NA) + geom_point(size = 2) +
  geom_text(aes(label = patient), size = 3, vjust = -0.8, color = "black") +
  facet_wrap(~ tier, scales = "free_y", ncol = 4) + theme_bw() + NoLegend() +
  labs(x = NULL, y = "Mean module score (OS osteoblastic cells)")
p_les
ggsave("results/scRNA/os_lesion_compare.pdf", p_les, width = 12, height = 4)
# ===== 第七课：细胞通讯（CellChat） =====
library(data.table); library(Seurat); library(ggplot2); library(CellChat)
sc_tme = readRDS("data_proc/sc_tme_scored.rds")
ncol(sc_tme)

# 190. 每类细胞最多随机抽 2000 个
Idents(sc_tme) = "celltype"
set.seed(123)
sc_cc = subset(sc_tme, downsample = 2000)
table(sc_cc$celltype)

# 191. 建立 CellChat 对象，使用人类配体–受体数据库
cellchat = createCellChat(object = sc_cc, group.by = "celltype", assay = "RNA")
cellchat@DB = subsetDB(CellChatDB.human)
rm(sc_cc); gc()

# 192. 预处理：找出每类细胞高表达的配体和受体
cellchat = subsetData(cellchat)
cellchat = identifyOverExpressedGenes(cellchat)
cellchat = identifyOverExpressedInteractions(cellchat)

# 202. 计算每对细胞之间、每个配体–受体的通讯概率（最慢的一步，可能要 10–30 分钟）
cellchat = computeCommunProb(cellchat)

# 203. 过滤 + 汇总：去掉细胞太少的通讯，按信号通路汇总，再算整体网络
cellchat = filterCommunication(cellchat, min.cells = 10)
cellchat = computeCommunProbPathway(cellchat)
cellchat = aggregateNet(cellchat)

# 204. 保存 CellChat 对象
saveRDS(cellchat, "data_proc/cellchat.rds")

# 205. 画两张圆圈图：细胞之间通讯的"次数"和"强度"，并保存
groupSize = as.numeric(table(cellchat@idents))
pdf("results/scRNA/cellchat_circle.pdf", width = 12, height = 6)
par(mfrow = c(1, 2), xpd = TRUE)
netVisual_circle(cellchat@net$count,  vertex.weight = groupSize, weight.scale = TRUE,
                 label.edge = FALSE, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = TRUE,
                 label.edge = FALSE, title.name = "Interaction strength")
dev.off()
# 206. 列出所有显著的信号通路
cellchat@netP$pathways

# 207. 提取"锰活跃细胞 → 肿瘤细胞"的所有配体–受体对，按通讯概率排序
mn_src = c("Osteoclast", "Myeloid", "Fibroblast_MSC")
os_tgt = c("OS_Osteoblastic", "OS_Chondroblastic")
lr = as.data.table(subsetCommunication(cellchat, sources.use = mn_src, targets.use = os_tgt))
lr[order(-prob)][1:20, .(source, target, ligand, receptor, pathway_name, prob = signif(prob, 3))]
fwrite(lr, "results/scRNA/cellchat_mn_to_os.csv")

# 208. 每类锰活跃细胞贡献了哪些主要通路（按总概率排）
lr[, .(n_pairs = .N, total_prob = signif(sum(prob), 3)), by = .(source, pathway_name)][order(source, -total_prob)][, head(.SD, 5), by = source]

# 209. 画气泡图：锰活跃细胞 → 肿瘤细胞的主要配体–受体对
p_bub = netVisual_bubble(cellchat, sources.use = mn_src, targets.use = os_tgt,
                         remove.isolate = TRUE, angle.x = 45)
ggsave("results/scRNA/cellchat_bubble_mn_to_os.pdf", p_bub, width = 10, height = 14)
# 210. 提取全部细胞间通讯，挑出受体是整合素（名字里带 ITG）的
all_lr = as.data.table(subsetCommunication(cellchat))
itg = all_lr[grepl("ITG", receptor)]
nrow(itg)

# 211. 整合素信号按"发出者 × 接收者"汇总，画热图
itg_mat = dcast(itg[, .(prob = sum(prob)), by = .(source, target)],
                source ~ target, value.var = "prob", fill = 0)
itg_m   = as.matrix(itg_mat[, -1]); rownames(itg_m) = itg_mat$source
pheatmap::pheatmap(itg_m, cluster_rows = FALSE, cluster_cols = FALSE,
                   display_numbers = TRUE, number_format = "%.2f",
                   main = "Integrin signalling (sum of probability)",
                   filename = "results/scRNA/cellchat_integrin_heatmap.pdf", width = 7, height = 6)
pheatmap::pheatmap(itg_m, cluster_rows = FALSE, cluster_cols = FALSE,
                   display_numbers = TRUE, number_format = "%.2f",
                   main = "Integrin signalling (sum of probability)")

# 212. 看关键受体在各类细胞上的表达（整合素、CD44、BSG、PLXNB1）
rec = c("ITGA10", "ITGA6", "ITGB1", "ITGAV", "ITGB3", "CD44", "BSG", "PLXNB1", "NCL", "SDC2")
p_rec = DotPlot(sc_tme, features = rec, group.by = "celltype") + RotatedAxis()
p_rec
ggsave("results/scRNA/dotplot_receptors.pdf", p_rec, width = 9, height = 5)

# 213. 反向：肿瘤细胞 → 破骨细胞 / 髓系细胞，通讯概率最高的 15 对
rev_lr = all_lr[source %in% os_tgt & target %in% c("Osteoclast", "Myeloid")]
rev_lr[order(-prob)][1:15, .(source, target, ligand, receptor, pathway_name, prob = signif(prob, 3))]
fwrite(rev_lr, "results/scRNA/cellchat_os_to_mn.csv")
# ===== 第八课：TARGET-OS 队列与生存分析 =====
# 214. 建文件夹，用 curl 下载 4 个文件（表达、基因对照表、临床、生存）
dir.create("data_raw/bulk", showWarnings = FALSE)
xena  = "https://gdc.xenahubs.net/download/"
files = c("TARGET-OS.star_tpm.tsv.gz", "gencode.v36.annotation.gtf.gene.probemap",
          "TARGET-OS.clinical.tsv.gz",  "TARGET-OS.survival.tsv.gz")
for (f in files) {
  system2("curl", c("-L", "-o", file.path("data_raw/bulk", f), paste0(xena, f)))
}

# 215. 检查文件大小（单位 MB）
round(file.size(file.path("data_raw/bulk", files)) / 1024^2, 2)

# 216. 读入表达矩阵和基因对照表，看看前几行
expr  = fread("data_raw/bulk/TARGET-OS.star_tpm.tsv.gz")
pmap  = fread("data_raw/bulk/gencode.v36.annotation.gtf.gene.probemap")
dim(expr)
expr[1:3, 1:4]
head(pmap, 3)

# 217. 读入临床和生存数据，看有哪些列
clin = fread("data_raw/bulk/TARGET-OS.clinical.tsv.gz")
surv = fread("data_raw/bulk/TARGET-OS.survival.tsv.gz")
dim(clin); dim(surv)
names(clin)
head(surv, 3)
# 218. 表达矩阵：Ensembl 编号换成基因名，同名基因取平均，变成"基因 × 样本"的矩阵
expr = merge(pmap[, .(Ensembl_ID = id, gene)], expr, by = "Ensembl_ID")
expr[, Ensembl_ID := NULL]
expr = expr[, lapply(.SD, mean), by = gene]
mat  = as.matrix(expr[, -1]); rownames(mat) = expr$gene
dim(mat)

# 219. 看样本类型：条形码第 18–19 位，01 = 原发肿瘤，其他是复发/转移等
table(substr(colnames(mat), 18, 19))
# 226. 用 GDC 接口查询 TARGET-OS 的"临床补充文件"列表
filt = '{"op":"and","content":[{"op":"in","content":{"field":"cases.project.project_id","value":["TARGET-OS"]}},{"op":"in","content":{"field":"data_type","value":["Clinical Supplement"]}}]}'
q_url = paste0("https://api.gdc.cancer.gov/files?size=50&fields=file_id,file_name,file_size,access&filters=",
               URLencode(filt, reserved = TRUE))
system2("curl", c("-s", "-o", "data_raw/bulk/gdc_clin_files.json", shQuote(q_url)))

# 227. 读取查询结果，显示文件列表
gdc_files = jsonlite::fromJSON("data_raw/bulk/gdc_clin_files.json")$data$hits
gdc_files
# 228. 下载第 3、4 个文件（发现队列和验证队列的临床数据）
dl = function(id, out) system2("curl", c("-s", "-o", out,
                                             paste0("https://api.gdc.cancer.gov/data/", id)))
dl("0bbb355b-da04-474a-a4f8-cacac10af5ee", "data_raw/bulk/TARGET_OS_ClinicalData_Discovery.xlsx")
dl("7a862330-297a-466c-bca5-6c4318c286e6", "data_raw/bulk/TARGET_OS_ClinicalData_Validation.xlsx")
file.size(c("data_raw/bulk/TARGET_OS_ClinicalData_Discovery.xlsx",
            "data_raw/bulk/TARGET_OS_ClinicalData_Validation.xlsx"))

# 229. 读入两个 Excel 文件，合并，看列名
library(readxl)
cd = rbind(as.data.table(read_excel("data_raw/bulk/TARGET_OS_ClinicalData_Discovery.xlsx")),
           as.data.table(read_excel("data_raw/bulk/TARGET_OS_ClinicalData_Validation.xlsx")),
           fill = TRUE)
dim(cd)
names(cd)

# 230. 看前 3 行
head(cd, 3)
# 231. 从原始临床表里挑出需要的列，改成简短的名字（同一个病人有多行时保留第一行）
cd2 = cd[, .(USI         = `TARGET USI`,
             vital       = `Vital Status`,
             os_days     = as.numeric(`Overall Survival Time in Days`),
             efs_days    = as.numeric(`Event Free Survival Time in Days`),
             first_event = `First Event`,
             dz_dx       = `Disease at diagnosis`,
             age_y       = `Age at Diagnosis in Days` / 365.25,
             sex         = Gender,
             hist_resp   = `Histologic response`)]
cd2 = unique(cd2, by = "USI")

# 232. 表达样本名的前 16 位就是病人编号，和临床表合并
cl2 = data.table(sample = colnames(mat), USI = substr(colnames(mat), 1, 16))
cl2 = merge(cl2, cd2, by = "USI", all.x = TRUE)
nrow(cl2)

# 233. 看看几个关键变量的取值
table(cl2$vital,       useNA = "ifany")
table(cl2$dz_dx,       useNA = "ifany")
table(cl2$first_event, useNA = "ifany")

# 234. 总生存数据完整的人数、去世人数、随访中位数
cl2[, OS := as.integer(vital == "Dead")]
cl2[!is.na(os_days) & vital %in% c("Alive", "Dead"),
    .(n = .N, dead = sum(OS), median_fu_days = median(os_days))]
# 235. 定义四层基因集（bulk 用新版名称 STING1），检查哪些基因不在数据里
bulk_sets = list(
  T1_Transport     = c("SLC39A8", "SLC39A14", "SLC30A10", "SLC11A2", "ATP2C1", "ATP13A1", "TMEM165", "TFRC"),
  T2_Enzyme        = c("SOD2", "ARG2", "GLUL", "PC", "PPM1A", "PPM1B"),
  T3_Glycosylation = c("B4GALT1", "GALNT1", "GALNT2", "XYLT1", "B3GAT3", "MGAT1"),
  T4_STING         = c("CGAS", "STING1", "TBK1", "IRF3", "IFNB1", "CXCL10", "ISG15")
)
setdiff(unlist(bulk_sets), rownames(mat))

# 236. 每个基因在样本间标准化（z 分数），再按层级取平均，得到每个样本 4 个评分
z = t(scale(t(mat[unlist(bulk_sets), ])))
bs = as.data.table(sapply(bulk_sets, function(g) colMeans(z[g, , drop = FALSE])), keep.rownames = "sample")
head(bs, 3)

# 237. 和临床表合并，整理转移分组和无事件生存
bk = merge(cl2, bs, by = "sample")
bk[, meta := fifelse(grepl("^Metastatic", dz_dx), "Metastatic",
                     fifelse(grepl("^Non", dz_dx), "Non-metastatic", NA_character_))]
bk[, EFS := as.integer(first_event %in% c("Relapse", "Death", "Second Malignant Neoplasm"))]
table(bk$meta, useNA = "ifany")

# 238. 转移 vs 未转移：四个评分的比较（Wilcoxon 检验）
bk_long = melt(bk[!is.na(meta)], id.vars = c("sample", "meta"),
               measure.vars = names(bulk_sets), variable.name = "tier", value.name = "score")
bk_long[, .(Non_met = round(median(score[meta == "Non-metastatic"]), 3),
            Met     = round(median(score[meta == "Metastatic"]), 3),
            p       = signif(wilcox.test(score ~ meta)$p.value, 3)), by = tier]

# 239. 单因素 Cox 回归：每个评分（标准化后）和总生存、无事件生存的关系
library(survival)
cox_one = function(tier, time, event) {
  d = bk[!is.na(get(time)) & !is.na(get(event))]
  f = as.formula(paste0("Surv(", time, ", ", event, ") ~ scale(", tier, ")"))
  s = summary(coxph(f, data = d))
  data.table(tier, endpoint = event, n = nrow(d),
             HR = round(s$conf.int[1], 2), lo = round(s$conf.int[3], 2),
             hi = round(s$conf.int[4], 2), p = signif(s$coefficients[5], 3))
}
rbindlist(c(lapply(names(bulk_sets), cox_one, time = "os_days",  event = "OS"),
            lapply(names(bulk_sets), cox_one, time = "efs_days", event = "EFS")))
# 240. bulk 的锰评分是否主要反映细胞组成：和各类细胞标志基因的相关性
mk_bulk = c(Osteoclast = "ACP5", Osteoclast2 = "CTSK", Myeloid = "CD68", Fibroblast = "DCN", T_cell = "CD3E", Endothelial = "PECAM1")
cor_tab = sapply(names(bulk_sets), function(t) round(sapply(mk_bulk, function(g) cor(bs[[t]], mat[g, bs$sample], method = "spearman")), 2))
cor_tab
# 241. 保存 TARGET 的表达矩阵、临床表和评分
saveRDS(mat, "data_proc/target_expr.rds")
fwrite(bk,   "data_proc/target_clin_scores.csv")
# ===== 第九课：外部验证（GSE21257） =====

# 242. 下载表达矩阵（series matrix）和芯片注释文件（探针 → 基因名）
dir.create("data_raw/gse21257", showWarnings = FALSE)
g_mx  = "data_raw/gse21257/GSE21257_series_matrix.txt.gz"
g_ann = "data_raw/gse21257/GPL6102.annot.gz"
system2("curl", c("-L", "-o", g_mx,
                      "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE21nnn/GSE21257/matrix/GSE21257_series_matrix.txt.gz"))
# 243. 读入 series matrix，整理样本的临床信息（每个样本一行）
mx    = readLines(gzfile(g_mx))
ch    = grep("^!Sample_geo_accession|^!Sample_characteristics_ch1", mx, value = TRUE)
parts = lapply(ch, function(l) gsub('"', "", strsplit(l, "\t")[[1]][-1]))
meta21 = data.table(sample = parts[[1]])
for (v in parts[-1]) meta21[[sub(":.*", "", v[1])]] = sub("^[^:]*: ", "", v)
dim(meta21)
names(meta21)

# 244. 看每一列有哪些取值（数字很多的列只显示前几个）
lapply(meta21[, -1], function(x) head(sort(table(x), decreasing = TRUE), 6))

# 245. 读入表达矩阵部分，看大小和数值范围
b  = grep("^!series_matrix_table_begin", mx)
e  = grep("^!series_matrix_table_end",   mx)
ex = fread(text = mx[(b + 1):(e - 1)])
dim(ex)
summary(as.numeric(as.matrix(ex[, -1])))
# 246. 从文字里拆出生存状态、生存时间（月）和转移信息
meta21[, OS      := as.integer(grepl("^Deceased", status))]
meta21[, os_mon  := as.numeric(sub(".* at ([0-9]+) months.*", "\\1", status))]
meta21[, meta_any := fifelse(grepl("No metastases", group), "No", "Yes")]
meta21[, meta_dx  := fifelse(grepl("present at diagnosis", group), "Yes", "No")]
library(lumiHumanAll.db)

# 255. 用 nuID 查基因名，看能匹配上多少
sym = AnnotationDbi::mapIds(lumiHumanAll.db, keys = ex$ID_REF, column = "SYMBOL",
                            keytype = "PROBEID", multiVals = "first")
sum(!is.na(sym))

# 256. 重新做第 247 步：nuID 换成基因名，同一基因保留平均表达最高的探针
ann = data.table(ID_REF = names(sym), gene = unname(sym))[!is.na(gene)]
ex2 = merge(ann, ex, by = "ID_REF")
ex2[, avg := rowMeans(.SD), .SDcols = meta21$sample]
ex2 = ex2[order(-avg)][!duplicated(gene)]
mat21 = as.matrix(ex2[, meta21$sample, with = FALSE]); rownames(mat21) = ex2$gene
dim(mat21)
setdiff(unlist(bulk_sets), rownames(mat21))
# 248. 用和 TARGET 完全一样的方法算四个评分
sets21 = lapply(bulk_sets, intersect, rownames(mat21))
z21    = t(scale(t(mat21[unlist(sets21), ])))
bs21   = as.data.table(sapply(sets21, function(g) colMeans(z21[g, , drop = FALSE])), keep.rownames = "sample")
g21    = merge(meta21, bs21, by = "sample")
colSums(is.na(bs21[, -1]))

# 249. 转移（有 vs 无）的比较
g21_long = melt(g21, id.vars = c("sample", "meta_any"), measure.vars = names(bulk_sets),
                variable.name = "tier", value.name = "score")
g21_long[, .(No  = round(median(score[meta_any == "No"]),  3),
             Yes = round(median(score[meta_any == "Yes"]), 3),
             p   = signif(wilcox.test(score[meta_any == "Yes"], score[meta_any == "No"])$p.value, 3)),
         by = tier]

# 250. 单因素 Cox 回归：每个评分和总生存的关系
rbindlist(lapply(names(bulk_sets), function(t) {
  s = summary(coxph(as.formula(paste0("Surv(os_mon, OS) ~ scale(", t, ")")), data = g21))
  data.table(tier = t, HR = round(s$conf.int[1], 2), lo = round(s$conf.int[3], 2),
             hi = round(s$conf.int[4], 2), p = signif(s$coefficients[5], 3))
}))
# 257. GSE21257：STING 评分是否也主要反映 T 细胞、内皮细胞浸润（和 TARGET 对照）
round(sapply(c(T_cell = "CD3E", Endothelial = "PECAM1", Myeloid = "CD68", Fibroblast = "DCN"),
             function(g) cor(g21$T4_STING, mat21[g, g21$sample], method = "spearman")), 2)

# 258. 多因素 Cox：T3 糖基化在调整 Huvos 分级、诊断时转移、年龄后是否仍有意义
g21[, huvos_good := fifelse(`huvos grade` %in% c("3", "4"), 1L, fifelse(`huvos grade` %in% c("1", "2"), 0L, NA_integer_))]
g21[, age_y := as.numeric(sub(" months", "", age)) / 12]
summary(coxph(Surv(os_mon, OS) ~ scale(T3_Glycosylation) + huvos_good + meta_dx + age_y, data = g21))$conf.int

# 259. 保存 GSE21257 的结果
fwrite(g21, "data_proc/gse21257_clin_scores.csv")
# ===== 第十课：随机基因集对照与免疫浸润 =====

# 260. GSE21257：所有基因都做 z 分数标准化（去掉有缺失的），准备好转移和生存信息
z_all = t(scale(t(mat21)))
z_all = z_all[complete.cases(z_all), ]
idx   = match(colnames(z_all), g21$sample)
yes   = g21$meta_any[idx] == "Yes"
tm    = g21$os_mon[idx]; ev = g21$OS[idx]
dim(z_all)

# 261. 两个检验函数：转移比较的 P 值、生存 Cox 的 P 值
p_meta = function(s) wilcox.test(s[yes], s[!yes])$p.value
p_cox  = function(s) summary(coxph(Surv(tm, ev) ~ scale(s)))$coefficients[5]

# 262. 每个层级：随机抽同样数量的基因 1000 次，算经验 P 值（要 1–3 分钟）
set.seed(123)
B = 1000
emp = rbindlist(lapply(names(sets21), function(t) {
  n   = length(sets21[[t]])
  obs = colMeans(z_all[sets21[[t]], ])
  rnd = replicate(B, colMeans(z_all[sample(nrow(z_all), n), ]))
  rp_meta = apply(rnd, 2, p_meta)
  rp_cox  = apply(rnd, 2, p_cox)
  data.table(tier = t, n_genes = n,
             p_meta = signif(p_meta(obs), 3), emp_meta = mean(rp_meta <= p_meta(obs)),
             p_cox  = signif(p_cox(obs), 3),  emp_cox  = mean(rp_cox  <= p_cox(obs)))
}))
emp
fwrite(emp, "results/random_geneset_gse21257.csv")
# 263. 用经典标志基因算几类免疫/间质细胞的浸润评分（不含 STING 基因，避免重复）
cell_sets = list(T_cell      = c("CD3D", "CD3E", "CD3G", "CD2", "CD5", "LCK"),
                 CD8_T       = c("CD8A", "CD8B"),
                 Macrophage  = c("CD68", "CD163", "CD14", "C1QA", "C1QB"),
                 Endothelial = c("VWF", "PECAM1", "CDH5", "EMCN"),
                 Osteoclast  = c("ACP5", "CTSK", "MMP9"))
cell_sets = lapply(cell_sets, intersect, rownames(z_all))
lengths(cell_sets)
cs = sapply(cell_sets, function(g) colMeans(z_all[g, , drop = FALSE]))
sting = colMeans(z_all[sets21$T4_STING, ])

# 264. 各类细胞浸润评分：和 STING 的相关性，以及转移比较的 P 值
data.table(cell     = colnames(cs),
           rho_STING = round(apply(cs, 2, cor, y = sting, method = "spearman"), 2),
           p_meta    = signif(apply(cs, 2, p_meta), 3))

# 265. 逻辑回归：转移 ~ STING 评分 + T 细胞评分（看调整后 STING 的效应）
d = data.table(meta = as.integer(yes), STING = scale(sting)[, 1], Tcell = scale(cs[, "T_cell"])[, 1],
               Endo = scale(cs[, "Endothelial"])[, 1])
round(summary(glm(meta ~ STING,                 data = d, family = binomial))$coefficients, 3)
round(summary(glm(meta ~ STING + Tcell,         data = d, family = binomial))$coefficients, 3)
round(summary(glm(meta ~ STING + Tcell + Endo,  data = d, family = binomial))$coefficients, 3)
# 266. 同时放入巨噬细胞：看 STING 和巨噬细胞哪个更"领先"
round(summary(glm(meta ~ STING + Macro, data = cbind(d, Macro = scale(cs[, "Macrophage"])[, 1]),
                  family = binomial))$coefficients, 3)

# 267. 保存第十课结果
fwrite(data.table(sample = colnames(z_all), meta = yes, STING = sting, cs), "results/gse21257_immune_scores.csv")
# ===== 第十二课：单细胞验证队列（GSE162454） =====

# 288. 列出 GEO 上 GSE162454 的补充文件

library(data.table)
v_dir = "data_raw/scRNA_val"
dir.create(v_dir, showWarnings = FALSE)
v_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162454/suppl/"
v_tar = file.path(v_dir, "GSE162454_RAW.tar")

if (!file.exists(v_tar)) download.file(paste0(v_url,"GSE162454_RAW.tar"),v_tar,mode="wb")
untar(v_tar,exdir=v_dir)
dir.create("data_raw/spatial",showWarnings=FALSE)
sp_tar = "data_raw/spatial/GSE293065_RAW.tar"
if (!file.exists(sp_tar)) download.file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE293nnn/GSE293065/suppl/GSE293065_RAW.tar",sp_tar,mode="wb")

# ===== 第十二课：单细胞验证（GSE162454）+ 空间数据准备 =====

# 300. 设置工作目录、加载包、定义文件夹

library(data.table); library(Seurat)
v_dir  = "data_raw/scRNA_val"
sp_dir = "data_raw/spatial"
file.size(file.path(sp_dir, "GSE293065_RAW.tar"))

# 299. 解压空间数据，看文件结构（只显示前 60 个）
untar(file.path(sp_dir, "GSE293065_RAW.tar"), exdir = sp_dir)
sp_files = list.files(sp_dir, recursive = TRUE)
length(sp_files)
head(sp_files, 60)

# 293. 找出单细胞验证队列 6 个样本的文件名前缀
v_pre = sub("_matrix.mtx.gz$", "", list.files(v_dir, pattern = "_matrix.mtx.gz$"))
v_pre

# 294. 逐个读入，建 Seurat 对象，合并
v_list = lapply(v_pre, function(p) {
  m = ReadMtx(mtx      = file.path(v_dir, paste0(p, "_matrix.mtx.gz")),
              cells    = file.path(v_dir, paste0(p, "_barcodes.tsv.gz")),
              features = file.path(v_dir, paste0(p, "_features.tsv.gz")))
  o = CreateSeuratObject(m, min.cells = 3, min.features = 200)
  o$patient = sub(".*_(OS_[0-9]+)$", "\\1", p)
  o
})
vs = merge(v_list[[1]], v_list[-1], add.cell.ids = sub(".*_(OS_[0-9]+)$", "\\1", v_pre))
rm(v_list); gc()
table(vs$patient)

# 295. 质控：和发现队列完全相同的标准
vs[["percent.mt"]] = PercentageFeatureSet(vs, pattern = "^MT-")
vq = as.data.table(vs@meta.data)
vq[, f_hi := 10^(median(log10(nFeature_RNA)) + 3 * mad(log10(nFeature_RNA))), by = patient]
vq[, keep := nFeature_RNA >= 300 & nFeature_RNA <= f_hi & percent.mt < 20]
vq[, .(f_hi = round(f_hi[1]), before = .N, after = sum(keep),
       kept = paste0(round(100 * mean(keep), 1), "%")), by = patient]
vs = vs[, vq$keep]
ncol(vs)
# 301. 去双细胞（按病人分别检测，要几分钟）
library(scDblFinder)
vs  = JoinLayers(vs)
sce = as.SingleCellExperiment(vs)
set.seed(123)
sce = scDblFinder(sce, samples = "patient")
vs$dbl = sce$scDblFinder.class
rm(sce); gc()
table(vs$patient, vs$dbl)
vs = subset(vs, dbl == "singlet")
ncol(vs)

# 302. 标准化 → 高变基因 → 缩放 → PCA
vs = NormalizeData(vs)
vs = FindVariableFeatures(vs, nfeatures = 2000)
vs = ScaleData(vs)
vs = RunPCA(vs, npcs = 30)

# 303. Harmony 按病人整合，然后聚类和 UMAP
library(harmony)
vs = RunHarmony(vs, group.by.vars = "patient")
vs = FindNeighbors(vs, reduction = "harmony", dims = 1:30)
vs = FindClusters(vs, resolution = 0.5)
vs = RunUMAP(vs, reduction = "harmony", dims = 1:30)

# 304. 用和发现队列完全相同的标志基因画气泡图
markers = list(
  Osteoblastic   = c("RUNX2", "ALPL", "IBSP", "COL1A1"),
  Chondroblastic = c("SOX9", "ACAN", "COL2A1"),
  Osteoclast     = c("ACP5", "CTSK", "MMP9"),
  Myeloid        = c("CD74", "LYZ", "CD68", "CD14"),
  T_NK           = c("CD3E", "IL7R", "NKG7", "GNLY"),
  B_Plasma       = c("MS4A1", "MZB1", "JCHAIN"),
  Fibroblast     = c("DCN", "LUM"),
  MSC            = c("CXCL12", "SFRP2", "MME"),
  Endothelial    = c("PECAM1", "VWF", "EGFL7"),
  Pericyte       = c("RGS5", "ACTA2"),
  Proliferating  = c("MKI67", "TOP2A"))
p_v = DotPlot(vs, features = markers, group.by = "seurat_clusters") + RotatedAxis()
ggplot2::ggsave("results/scRNA/val_dotplot_markers.pdf", p_v, width = 18, height = 7)
p_v

# 305. UMAP（按聚类、按病人），并保存对象
p1 = DimPlot(vs, group.by = "seurat_clusters", label = TRUE) + NoLegend()
p2 = DimPlot(vs, group.by = "patient")
p1 + p2
saveRDS(vs, "data_proc/sc_val_harmony.rds")
# 306. 每个群自动找最特异的基因（每群抽 500 个细胞，要几分钟）
set.seed(123)
vs_ds = subset(vs, downsample = 500)
Idents(vs_ds) = "seurat_clusters"
vmk   = FindAllMarkers(vs_ds, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5)
vtop5 = as.data.table(vmk)[order(cluster, -avg_log2FC)][, head(.SD, 5), by = cluster]
vtop5[, .(genes = paste(gene, collapse = ", ")), by = cluster]
rm(vs_ds); gc()
# 307. 把 26 个群对应到细胞类型
vanno = c("0" = "Myeloid", "3" = "Myeloid", "9" = "Myeloid", "14" = "Myeloid",
          "4" = "Osteoclast",
          "2" = "T_NK", "6" = "T_NK", "19" = "T_NK",
          "13" = "B_Plasma", "18" = "B_Plasma", "24" = "Mast",
          "10" = "OS_Chondroblastic",
          "11" = "Endothelial", "17" = "Pericyte", "23" = "Fibroblast_MSC")
os_cl = c("1", "5", "7", "8", "12", "15", "16", "20", "21", "22", "25")
vanno[os_cl] = "OS_Osteoblastic"
vs$celltype = unname(vanno[as.character(vs$seurat_clusters)])
table(vs$celltype, useNA = "ifany")

# 308. 带细胞类型标签的 UMAP，保存对象
p_vct = DimPlot(vs, group.by = "celltype", label = TRUE, repel = TRUE) + NoLegend()
ggplot2::ggsave("results/scRNA/val_umap_celltype.pdf", p_vct, width = 8, height = 7)
p_vct
saveRDS(vs, "data_proc/sc_val_annotated.rds")

# 309. 四层锰基因集（STING 基因的名字先确认是 TMEM173 还是 STING1）
c("TMEM173", "STING1", "ARG1") %in% rownames(vs)
sting_name = ifelse("STING1" %in% rownames(vs), "STING1", "TMEM173")
mn_sets = list(
  T1_Transport     = c("SLC39A8", "SLC39A14", "SLC30A10", "SLC11A2", "ATP2C1", "ATP13A1", "TMEM165", "TFRC"),
  T2_Enzyme        = c("SOD2", "ARG2", "GLUL", "PC", "PPM1A", "PPM1B"),
  T3_Glycosylation = c("B4GALT1", "GALNT1", "GALNT2", "XYLT1", "B3GAT3", "MGAT1"),
  T4_STING         = c("CGAS", sting_name, "TBK1", "IRF3", "IFNB1", "CXCL10", "ISG15"))
mn_sets = lapply(mn_sets, intersect, rownames(vs))
lengths(mn_sets)

# 310. 计算四层评分（和发现队列同样的方法）
vs = AddModuleScore(vs, features = mn_sets, name = "Tier")

# 311. 按病人取平均（伪批量），再做和第 185 步完全相同的 7 组配对比较
vmd = as.data.table(vs@meta.data)
vpb = vmd[, .(n = .N, T1_Transport = mean(Tier1), T2_Enzyme = mean(Tier2),
              T3_Glyco = mean(Tier3), T4_STING = mean(Tier4)), by = .(patient, celltype)][n >= 20]
vlong = melt(vpb, id.vars = c("patient", "celltype", "n"), variable.name = "tier", value.name = "score")
vwide = dcast(vlong, patient + tier ~ celltype, value.var = "score")
comps = data.table(
  tier = c("T1_Transport", "T1_Transport",      "T2_Enzyme", "T3_Glyco",       "T4_STING",    "T4_STING", "T4_STING"),
  cell = c("Osteoclast",   "OS_Chondroblastic", "Myeloid",   "Fibroblast_MSC", "Endothelial", "Pericyte", "T_NK"))
comps[, c("n_pt", "n_consistent", "median_diff", "p") := {
  d  = vwide[tier == .BY$tier]; x = d[[cell]]; y = d[["OS_Osteoblastic"]]
  ok = !is.na(x) & !is.na(y)
  list(sum(ok), sum(x[ok] > y[ok]), round(median(x[ok] - y[ok]), 3),
       if (sum(ok) >= 2) wilcox.test(x[ok], y[ok], paired = TRUE)$p.value else NA_real_)
}, by = .(tier, cell)]
comps[, p := signif(p, 3)]
comps
fwrite(comps, "results/scRNA/val_pseudobulk_paired_tests.csv")
# 312. 合并发现队列和验证队列：符号检验（方向一致的病人数 / 总病人数）
disc = fread("results/scRNA/pseudobulk_paired_tests.csv")[, .(tier, cell, n_disc = n_pt, k_disc = n_consistent)]
val  = fread("results/scRNA/val_pseudobulk_paired_tests.csv")[, .(tier, cell, n_val = n_pt, k_val = n_consistent)]
both = merge(disc, val, by = c("tier", "cell"))
both[, `:=`(n_all = n_disc + n_val, k_all = k_disc + k_val)]
both[, p_sign := signif(mapply(function(k, n) binom.test(k, n, 0.5)$p.value, k_all, n_all), 3)]
both[, p_sign_BH := signif(p.adjust(p_sign, "BH"), 3)]
both
fwrite(both, "results/scRNA/discovery_validation_combined.csv")
# ===== 第十三课：空间转录组（GSE293065） =====

# 313. 下载样本信息（series matrix），核对 26 张切片的样本编号
sp_mx = file.path(sp_dir, "GSE293065_series_matrix.txt.gz")
system2("curl", c("-L", "-o", sp_mx,
                      "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE293nnn/GSE293065/matrix/GSE293065_series_matrix.txt.gz"))
spl = readLines(gzfile(sp_mx))
grep("^!Sample_title|^!Sample_characteristics_ch1|^!Sample_source_name", spl, value = TRUE)

# 315. 把每个样本的文件整理成 Seurat 需要的文件夹结构（样本名/spatial/...），并解压
sp_pre = sub("_filtered_feature_bc_matrix.h5$", "", list.files(sp_dir, pattern = "_filtered_feature_bc_matrix.h5$"))
for (p in sp_pre) {
  d = file.path(sp_dir, "samples", p); dir.create(file.path(d, "spatial"), recursive = TRUE, showWarnings = FALSE)
  file.copy(file.path(sp_dir, paste0(p, "_filtered_feature_bc_matrix.h5")), file.path(d, "filtered_feature_bc_matrix.h5"))
  for (f in c("tissue_lowres_image.png", "tissue_hires_image.png", "scalefactors_json.json",
              "tissue_positions.csv", "tissue_positions_list.csv")) {
    src = file.path(sp_dir, paste0(p, "_", f, ".gz"))
    if (file.exists(src)) R.utils::gunzip(src, destname = file.path(d, "spatial", f), remove = FALSE, overwrite = TRUE)
  }
}
length(sp_pre)
list.files(file.path(sp_dir, "samples", sp_pre[1]), recursive = TRUE)

# 316. 试读第一个样本，画每个点的 UMI 数
library(Seurat)
st1 = Load10X_Spatial(file.path(sp_dir, "samples", sp_pre[1]))
dim(st1)
SpatialFeaturePlot(st1, features = "nCount_Spatial")
st_meta = data.table(title  = gsub('"', "", strsplit(grep("^!Sample_title", spl, value = TRUE), "\t")[[1]][-1]),
                     tissue = gsub('"|tissue: ', "", strsplit(grep("^!Sample_characteristics_ch1", spl, value = TRUE)[1], "\t")[[1]][-1]))
st_meta[, group   := fifelse(grepl("^PT", title), "Primary", fifelse(grepl("^LR", title), "Local_relapse", "Metastasis"))]
st_meta[, prefix  := sp_pre[match(title, sub("^GSM[0-9]+_", "", sp_pre))]]

st_meta[, patient := paste0("P", gsub("[^0-9]", "", sub("^GSM[0-9]+_", "", prefix)))]
stopifnot(!anyNA(st_meta$prefix), uniqueN(st_meta$patient)==19L)

# 318. 定义细胞类型标志基因和锰四层基因（与单细胞相同；STING 用新名字）
cell_sets = list(OS_Osteoblastic = c("RUNX2", "ALPL", "IBSP", "COL1A1"),
                 Osteoclast      = c("ACP5", "CTSK", "MMP9", "DCSTAMP"),
                 Myeloid         = c("CD74", "LYZ", "CD68", "CD14"),
                 T_NK            = c("CD3E", "CD2", "NKG7", "GNLY"),
                 Fibroblast      = c("DCN", "LUM", "CXCL12", "SFRP2"),
                 Endothelial     = c("PECAM1", "VWF", "CDH5", "EGFL7"))
mn_sets = list(T1_Transport = c("SLC39A8", "SLC39A14", "SLC30A10", "SLC11A2", "ATP2C1", "ATP13A1", "TMEM165", "TFRC"),
               T2_Enzyme    = c("SOD2", "ARG2", "GLUL", "PC", "PPM1A", "PPM1B"),
               T3_Glyco     = c("B4GALT1", "GALNT1", "GALNT2", "XYLT1", "B3GAT3", "MGAT1"),
               T4_STING     = c("CGAS", "STING1", "TMEM173", "TBK1", "IRF3", "IFNB1", "CXCL10", "ISG15"))
pairs = data.table(cell = c("Osteoclast",   "Osteoclast", "Myeloid",   "Fibroblast", "T_NK",     "Endothelial"),
                   mn   = c("T1_Transport", "aVb3",       "T2_Enzyme", "T3_Glyco",   "T4_STING", "T4_STING"))

# 319. 每个样本：读入 → 标准化 → 打分 → 算预设的 6 对相关（要 10–20 分钟）
score_one = function(p) {
  st   = Load10X_Spatial(file.path(sp_dir, "samples", p))
  st   = NormalizeData(st)
  sets = lapply(c(cell_sets, mn_sets), intersect, rownames(st))
  st   = AddModuleScore(st, features = sets, name = "S")
  sc   = as.data.table(st@meta.data[, paste0("S", seq_along(sets))]); setnames(sc, names(sets))
  ex   = GetAssayData(st, layer = "data")
  sc[, aVb3 := colMeans(as.matrix(ex[intersect(c("ITGAV", "ITGB3"), rownames(ex)), , drop = FALSE]))]
  out  = copy(pairs)
  out[, rho := mapply(function(a, b) cor(sc[[a]], sc[[b]], method = "spearman"), cell, mn)]
  out[, `:=`(prefix = p, n_spots = ncol(st))]
  out
}
sp_cor = rbindlist(lapply(st_meta$prefix, score_one))
sp_cor = merge(sp_cor, st_meta[, .(prefix, title, patient, group)], by = "prefix")
fwrite(sp_cor, "results/spatial_within_sample_cor.csv")
sp_pt = sp_cor[, .(rho = mean(rho)), by = .(patient, cell, mn)]
sp_pt[, .(n_pt = .N, n_pos = sum(rho > 0), median_rho = round(median(rho), 2),
          p_sign = signif(binom.test(sum(rho > 0), .N, 0.5)$p.value, 3)), by = .(cell, mn)]
sapply(c(cell_sets, mn_sets), function(g) length(intersect(g, rownames(st1))))
# 322. 重跑：每个样本算所有"细胞类型 × 锰层级"的相关（用于特异性对照）
all_pairs = CJ(cell = names(cell_sets), mn = c(names(mn_sets), "aVb3"))
pairs = all_pairs
sp_all = rbindlist(lapply(st_meta$prefix, score_one))
sp_all = merge(sp_all, st_meta[, .(prefix, patient, group)], by = "prefix")
fwrite(sp_all, "results/spatial_all_pairs_cor.csv")
# ===== 第十四课：药物靶点 =====

# 335. 预设靶点清单（全部来自本研究的发现）
targets = data.table(
  gene = c("SOD2", "GLUL", "ARG2",
           "CGAS", "STING1", "TBK1", "IRF3",
           "ITGAV", "ITGB3", "ITGB1", "ITGA10",
           "MIF", "CD74", "PPIA", "BSG", "SPP1", "CD44", "SEMA4D", "PLXNB1",
           "SLC39A8", "SLC39A14", "SLC11A2", "TFRC",
           "NOD2", "CSF1R"),
  module = c(rep("Mn_enzyme_myeloid", 3), rep("STING_pathway", 4), rep("Integrin", 4),
             rep("Cell_communication", 8), rep("Mn_transporter", 4), rep("Macrophage_activation", 2)))
targets[, .N, by = module]

# 336. 写好 DGIdb 的查询内容（GraphQL 格式），存成文件
dir.create("data_raw/drug", showWarnings = FALSE)
q = paste0('{"query":"{ genes(names: [', paste0('\\"', targets$gene, '\\"', collapse = ","),
           ']) { nodes { name interactions { drug { name approved } interactionScore ',
           'interactionTypes { type } sources { sourceDbName } } } } }"}')
writeLines(q, "data_raw/drug/dgidb_query.json")

# 337. 发送查询，保存结果
system2("curl", c("-s", "-X", "POST",
                      "-H", shQuote("Content-Type: application/json"),
                      "--data", "@data_raw/drug/dgidb_query.json",
                      "-o", "data_raw/drug/dgidb_result.json", "https://dgidb.org/api/graphql"))
file.size("data_raw/drug/dgidb_result.json")

# 338. 整理成表格：每行一个"基因–药物"组合
res   = jsonlite::fromJSON("data_raw/drug/dgidb_result.json", simplifyVector = FALSE)
nodes = res$data$genes$nodes
dgi = rbindlist(lapply(nodes, function(g) {
  if (length(g$interactions) == 0) return(NULL)
  rbindlist(lapply(g$interactions, function(it) data.table(
    gene     = g$name,
    drug     = it$drug$name,
    approved = isTRUE(it$drug$approved),
    score    = if (is.null(it$interactionScore)) NA_real_ else it$interactionScore,
    type     = paste(unique(sapply(it$interactionTypes, `[[`, "type")), collapse = ";"),
    n_source = length(it$sources))))
}))
dgi = merge(dgi, targets, by = "gene")
dgi[, .(n_drugs = uniqueN(drug), n_approved = uniqueN(drug[approved])), by = .(module, gene)][order(module, -n_drugs)]
fwrite(dgi, "results/drug/dgidb_interactions.csv")

# 339. 只看标明了作用类型的组合，每个靶点按相互作用评分取前 3 个药物
dgi_typed = dgi[type != ""]
dgi_typed[order(gene, -score)][, head(.SD, 3), by = gene][, .(module, gene, drug, type, approved, score = round(score, 2))]

# 340. 专门查和我们发现直接相关的几类药物
key = "MIFAMURTIDE|CILENGITIDE|MANGANESE|ADU-S100|MIW815|DIABZI|PEXIDARTINIB|DENOSUMAB|ZOLEDRON"
dgi[grepl(key, toupper(drug)), .(gene, drug, type, approved, n_source)]
# 341. 整理一张精简的"关键靶点–药物"补充表
key_tab = dgi[grepl(key, toupper(drug)) | (type != "" & gene %in% c("ARG2", "CD74", "MIF", "BSG", "SEMA4D", "TBK1", "CGAS")),
              .(drugs = paste(unique(drug), collapse = "; "),
                types = paste(unique(type[type != ""]), collapse = "; "),
                any_approved = any(approved)), by = .(module, gene)]
key_tab
fwrite(key_tab, "results/drug/key_target_drug_table.csv")

# 342. 发现队列：25 个靶点在各类细胞中的表达（STING1 在这批数据里叫 TMEM173）
sc_tme  = readRDS("data_proc/sc_tme_scored.rds")
tg_disc = sub("^STING1$", "TMEM173", targets$gene)
tg_disc = intersect(tg_disc, rownames(sc_tme))
p_t1 = DotPlot(sc_tme, features = tg_disc, group.by = "celltype") + RotatedAxis() + ggplot2::ggtitle("Discovery (GSE152048)")
ggplot2::ggsave("results/drug/target_dotplot_discovery.pdf", p_t1, width = 12, height = 5)
rm(sc_tme); gc()

# 343. 验证队列：同样的靶点
vs = readRDS("data_proc/sc_val_annotated.rds")
tg_val = intersect(sub("^STING1$", ifelse("STING1" %in% rownames(vs), "STING1", "TMEM173"), targets$gene), rownames(vs))
p_t2 = DotPlot(vs, features = tg_val, group.by = "celltype") + RotatedAxis() + ggplot2::ggtitle("Validation (GSE162454)")
ggplot2::ggsave("results/drug/target_dotplot_validation.pdf", p_t2, width = 12, height = 5)
print(p_t1)
print(p_t2)
# 344. 在 ClinicalTrials.gov 查骨肉瘤相关的试验：按药物/靶点分别检索
ct_q = c(mifamurtide = "mifamurtide OR MTP-PE", pexidartinib = "pexidartinib OR CSF1R",
         cilengitide = "cilengitide OR integrin", sting = "STING agonist",
         manganese = "manganese", zoledronic = "zoledronic acid", denosumab = "denosumab")
ct = rbindlist(lapply(names(ct_q), function(k) {
  url = paste0("https://clinicaltrials.gov/api/v2/studies?format=json&pageSize=100",
               "&query.cond=osteosarcoma&query.intr=", URLencode(ct_q[[k]], reserved = TRUE),
               "&fields=NCTId,BriefTitle,Phase,OverallStatus,StartDate")
  f = file.path("data_raw/drug", paste0("ct_", k, ".json"))
  system2("curl", c("-s", "-o", f, shQuote(url)))
  s = jsonlite::fromJSON(f)$studies
  if (length(s) == 0) return(data.table(query = k, n = 0))
  data.table(query  = k,
             nct    = s$protocolSection$identificationModule$nctId,
             title  = s$protocolSection$identificationModule$briefTitle,
             phase  = sapply(s$protocolSection$designModule$phases, paste, collapse = "/"),
             status = s$protocolSection$statusModule$overallStatus)
}), fill = TRUE)

# 345. 每类药物有几个骨肉瘤试验
ct[!is.na(nct), .N, by = query]
fwrite(ct, "results/drug/clinicaltrials_osteosarcoma.csv")
# 346. 查看每个试验的标题、分期、状态
ct[!is.na(nct), .(query, nct, phase, status, title)]
# 347. 人工标注相关性，保存最终版本
rel = c(NCT03737435 = "Yes", NCT00631631 = "Yes", NCT04383288 = "Check", NCT07787429 = "Yes",
        NCT03643133 = "Yes", NCT02441309 = "Yes", NCT01194284 = "Check", NCT04571229 = "Yes",
        NCT01459484 = "Check", NCT05093322 = "Yes_CSF1R_surufatinib",
        NCT02517918 = "Check", NCT05400603 = "No_gdT_expansion", NCT00691236 = "Yes", NCT03932071 = "Yes",
        NCT00742924 = "Yes", NCT00470223 = "Yes", NCT02508038 = "No_transplant",
        NCT00987636 = "No_Ewing", NCT06625190 = "No_transplant", NCT02470091 = "Yes")
ct[, relevant := rel[nct]]
ct[!is.na(nct), .N, by = .(query, relevant)][order(query)]
fwrite(ct, "results/drug/clinicaltrials_osteosarcoma.csv")
# 355. 重建 GSE21257 表达矩阵（nuID → 基因名），并保存
library(lumiHumanAll.db); library(survival)
mx  = readLines(gzfile("data_raw/gse21257/GSE21257_series_matrix.txt.gz"))
b   = grep("^!series_matrix_table_begin", mx); e = grep("^!series_matrix_table_end", mx)
ex  = fread(text = mx[(b + 1):(e - 1)])
sym = AnnotationDbi::mapIds(lumiHumanAll.db, keys = ex$ID_REF, column = "SYMBOL",
                            keytype = "PROBEID", multiVals = "first")
g21 = fread("data_proc/gse21257_clin_scores.csv")
ann = data.table(ID_REF = names(sym), gene = unname(sym))[!is.na(gene)]
ex2 = merge(ann, ex, by = "ID_REF")
ex2[, avg := rowMeans(.SD), .SDcols = g21$sample]
ex2 = ex2[order(-avg)][!duplicated(gene)]
mat21 = as.matrix(ex2[, g21$sample, with = FALSE]); rownames(mat21) = ex2$gene
saveRDS(mat21, "data_proc/gse21257_expr.rds")
dim(mat21)

# 356. 重新抽 1000 次随机基因集，保存零分布（STING–转移、T3 糖基化–生存）
z_all = t(scale(t(mat21))); z_all = z_all[complete.cases(z_all), ]
yes = g21$meta_any == "Yes"; tm = g21$os_mon; ev = g21$OS
p_meta = function(s) wilcox.test(s[yes], s[!yes])$p.value
p_cox  = function(s) summary(coxph(Surv(tm, ev) ~ scale(s)))$coefficients[5]
sting_g = intersect(c("CGAS", "STING1", "TBK1", "IRF3", "IFNB1", "CXCL10", "ISG15"), rownames(z_all))
glyc_g  = intersect(c("B4GALT1", "GALNT1", "GALNT2", "XYLT1", "B3GAT3", "MGAT1"), rownames(z_all))
set.seed(123); B = 1000
null_meta = replicate(B, p_meta(colMeans(z_all[sample(nrow(z_all), length(sting_g)), ])))
null_cox  = replicate(B, p_cox( colMeans(z_all[sample(nrow(z_all), length(glyc_g)),  ])))
obs = c(STING_meta = p_meta(colMeans(z_all[sting_g, ])), Glyco_cox = p_cox(colMeans(z_all[glyc_g, ])))
emp = c(STING_meta = mean(null_meta <= obs[1]), Glyco_cox = mean(null_cox <= obs[2]))
rbind(observed_P = signif(obs, 3), empirical_P = emp)
saveRDS(list(null_meta = null_meta, null_cox = null_cox, obs = obs, emp = emp), "results/random_null_gse21257.rds")

# 378. 定义 JTM 尺寸常量与导出函数 ==============================
W_FULL    = 176                                          # 整版宽度 mm
W_HALF    = 85                                           # 半版宽度 mm
final_dir = "results/figures/final"
save_jtm  = function(p, name, h, w = W_FULL) {
  ggsave(file.path(final_dir, paste0(name, ".tiff")), p, width = w, height = h,
         units = "mm", dpi = 300, compression = "lzw")
  ggsave(file.path(final_dir, paste0(name, ".pdf")),  p, width = w, height = h,
         units = "mm", device = cairo_pdf)                 # cairo_pdf 会嵌入字体
}

# 379. 定义全文统一主题（最小 8 pt） ==============================
theme_jtm = function() {
  theme_classic(base_size = 8, base_family = "Arial") +
    theme(axis.text        = element_text(size = 8, colour = "black"),
          axis.title       = element_text(size = 9),
          legend.text      = element_text(size = 8),
          legend.title     = element_text(size = 8),
          strip.text       = element_text(size = 8, face = "bold"),
          strip.background = element_blank(),
          plot.title       = element_text(size = 9, face = "bold"),
          axis.line        = element_line(linewidth = 0.3),
          axis.ticks       = element_line(linewidth = 0.3),
          plot.tag         = element_text(size = 12, face = "bold"))
}
theme_set(theme_jtm())

# 380. 定义细胞类型标签（去下划线） ==============================
ct_lab = c(OS_Osteoblastic   = "Osteoblastic OS",  OS_Chondroblastic = "Chondroblastic OS",
           Fibroblast_MSC    = "Fibroblast/MSC",   Myeloid           = "Myeloid",
           Osteoclast        = "Osteoclast",       Endothelial       = "Endothelial",
           Pericyte          = "Pericyte",         T_NK              = "T/NK",
           B_Plasma          = "B/plasma",         Mast              = "Mast",
           Lung_epithelial   = "Lung epithelial",  Myocyte           = "Myocyte")
tier_lab = c(T1_Transport = "T1 transport",  T2_Enzyme = "T2 Mn enzymes",
             T3_Glyco     = "T3 glycosylation", T4_STING = "T4 cGAS–STING")

# 381. 定义细胞类型统一配色（色盲友好） ==============================
ct_col = c("Osteoblastic OS"   = "#3B75AF", "Chondroblastic OS" = "#8FB8DE",
           "Fibroblast/MSC"    = "#E69F00", "Myeloid"           = "#009E73",
           "Osteoclast"        = "#CC79A7", "Endothelial"       = "#D55E00",
           "Pericyte"          = "#B8860B", "T/NK"              = "#7B3294",
           "B/plasma"          = "#C2A5CF", "Mast"              = "#999999",
           "Lung epithelial"   = "#66C2A5", "Myocyte"           = "#A6761D")

# 382. 测试主题和字体 ==============================
p_test = ggplot(data.frame(x = names(ct_col), y = 1), aes(x, y, fill = x)) +
  geom_col() + scale_fill_manual(values = ct_col) +
  labs(title = "Test: Arial 8 pt", x = NULL, y = "Value") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
save_jtm(p_test, "test_theme", h = 70, w = W_HALF)
# 383. 调整 Myocyte 配色，与 Pericyte 区分 ==============================
ct_col["Myocyte"] = "#4D4D4D"
# 384. 读入单细胞对象并查看元数据 ==============================
library(Seurat)
library(data.table)
library(ggrepel)
sc   = readRDS("data_proc/sc_tme_scored.rds")
meta = sc@meta.data
print(colnames(meta))
print(table(meta$celltype))
print(Reductions(sc))

# 385. 重画 Fig 2A：UMAP（统一标签与配色） ==============================
sc$ct       = factor(unname(ct_lab[as.character(sc$celltype)]), levels = names(ct_col))
print(sum(is.na(sc$ct)))                                   # 应为 0                                 # 应为 0
umap        = as.data.table(Embeddings(sc, "umap"))
setnames(umap, c("UMAP1", "UMAP2"))
umap$ct     = sc$ct
lab_pos     = umap[, .(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2)), by = ct]
p2a = ggplot(umap, aes(UMAP1, UMAP2, colour = ct)) +
  ggrastr::rasterise(geom_point(size = 0.05, stroke = 0), dpi = 300) +
  geom_text_repel(data = lab_pos, aes(label = ct), colour = "black",
                  size = 8 / .pt, min.segment.length = 0, seed = 1) +
  scale_colour_manual(values = ct_col) +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme(legend.position = "none")
save_jtm(p2a, "preview_Fig2A", h = 85, w = W_HALF)

# 386. 重画 Fig 2C：四层锰基因点图 ==============================
mn_genes = list(
  "T1 transport"     = c("SLC39A8", "SLC39A14", "SLC30A10", "SLC11A2", "ATP2C1", "ATP13A1", "TMEM165", "TFRC"),
  "T2 Mn enzymes"    = c("SOD2", "ARG2", "GLUL", "PC", "PPM1A", "PPM1B"),
  "T3 glycosylation" = c("B4GALT1", "GALNT1", "GALNT2", "XYLT1", "B3GAT3", "MGAT1"),
  "T4 cGAS–STING"    = c("CGAS", "TBK1", "IRF3", "IFNB1", "CXCL10", "ISG15"))
p2c = DotPlot(sc, features = mn_genes, group.by = "ct",
              cols = c("grey85", "#3B75AF"), dot.scale = 3.5) +
  theme_jtm() +
  theme(axis.text.x     = element_text(angle = 45, hjust = 1, face = "italic"),
        legend.position = "right") +
  labs(x = NULL, y = NULL)
save_jtm(p2c, "preview_Fig2C", h = 75)
# 387. 微调 Fig 2A：去掉标签指示线 ==============================
p2a = ggplot(umap, aes(UMAP1, UMAP2, colour = ct)) +
  ggrastr::rasterise(geom_point(size = 0.05, stroke = 0), dpi = 300) +
  geom_text_repel(data = lab_pos, aes(label = ct), colour = "black",
                  size = 8 / .pt, min.segment.length = Inf, seed = 1) +
  scale_colour_manual(values = ct_col) +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme(legend.position = "none")
save_jtm(p2a, "preview_Fig2A", h = 85, w = W_HALF)

# 388. 微调 Fig 2C：图例移到底部并改标题 ==============================
p2c = p2c +
  guides(colour = guide_colourbar(title = "Scaled mean expression", title.position = "top",
                                  barwidth = unit(25, "mm"), barheight = unit(2.5, "mm")),
         size   = guide_legend(title = "% expressing", title.position = "top")) +
  theme(legend.position = "bottom",
        legend.box      = "horizontal",
        legend.margin   = margin(0, 0, 0, 0))
save_jtm(p2c, "preview_Fig2C", h = 80)
# 389. 整理评分数据（统一标签与顺序） ==============================
tiers    = c("Tier1", "Tier2", "Tier3", "Tier4")
tier_nm  = c(Tier1 = "T1 transport", Tier2 = "T2 Mn enzymes",
             Tier3 = "T3 glycosylation", Tier4 = "T4 cGAS–STING")
ct_order = c("Myeloid", "Endothelial", "Pericyte", "Osteoclast", "Fibroblast/MSC",
             "T/NK", "Chondroblastic OS", "Osteoblastic OS")
les_lab  = c(Primary = "Primary", Primary_or_Recurrent = "Primary or recurrent",
             Recurrent = "Recurrent", Lung_metastasis = "Lung metastasis")
les_col  = c("Primary" = "#0072B2", "Primary or recurrent" = "#56B4E9",
             "Recurrent" = "#E69F00", "Lung metastasis" = "#CC79A7")
dt       = as.data.table(sc@meta.data)[, c("patient", "lesion", "ct", tiers), with = FALSE]
long     = melt(dt, measure.vars = tiers, variable.name = "tier", value.name = "score")
long[, tier := factor(tier_nm[as.character(tier)], levels = tier_nm)]
long[, ct   := factor(as.character(ct), levels = rev(ct_order))]

# 390. 重画 Fig 2B：各细胞类型平均评分热图 ==============================
hm = long[, .(m = mean(score)), by = .(ct, tier)]
hm[, z := (m - mean(m)) / sd(m), by = tier]
p2b = ggplot(hm, aes(tier, ct, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", z)), size = 8 / .pt) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "z-score\n(within tier)") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.line   = element_blank(),
        axis.ticks  = element_blank())
save_jtm(p2b, "preview_Fig2B", h = 85, w = W_HALF)

# 391. 重画 Fig 2D：伪批量（每位病人）评分箱线图 ==============================
pb = long[, .(score = mean(score), n = .N), by = .(patient, lesion, ct, tier)][n >= 20]
pb[, lesion := factor(les_lab[as.character(lesion)], levels = les_lab)]
print(pb[tier == "T1 transport", .N, by = ct][order(ct)])   # 每种细胞纳入的病人数
p2d = ggplot(pb, aes(score, ct)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3, width = 0.6, fill = NA) +
  geom_point(aes(colour = lesion), size = 0.8,
             position = position_jitter(height = 0.15, seed = 1)) +
  facet_wrap(~ tier, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = les_col, name = "Lesion") +
  labs(x = "Mean module score per patient", y = NULL) +
  theme(legend.position    = "bottom",
        panel.grid.major.x = element_line(linewidth = 0.2, colour = "grey90"))
save_jtm(p2d, "preview_Fig2D", h = 70)

# 392. 拼合并导出 Fig 2 ==============================
fig2 = (p2a | p2b) / p2c / p2d +
  plot_layout(heights = c(1.1, 1, 1)) +
  plot_annotation(tag_levels = "A")
save_jtm(fig2, "Figure2", h = 220)
# 393. 修正 Fig 2：A 取消对齐，D 减少刻度 ==============================
p2d = p2d + scale_x_continuous(breaks = scales::breaks_pretty(n = 3))
fig2 = (free(p2a) | p2b) / p2c / p2d +
  plot_layout(heights = c(1.1, 1, 1)) +
  plot_annotation(tag_levels = "A")
save_jtm(fig2, "Figure2", h = 220)
# 394. 保存 Fig 2 绘图数据（替代保存图对象） ==============================
f_rds = "results/figures/final/fig2_data.rds"
saveRDS(list(umap = umap, lab_pos = lab_pos, hm = hm, pb = pb, dot = p2c$data), f_rds)
print(round(file.size(f_rds) / 1024^2, 1))                 # 文件大小 MB
# 395. 查看 Fig 3 所需数据 ==============================
sc_val = readRDS("data_proc/sc_val_annotated.rds")
print(table(sc_val$celltype))
print(Reductions(sc_val))
conc = fread("results/scRNA/discovery_validation_combined.csv")
print(colnames(conc))
print(conc)
# 396. 定义 UMAP 绘图函数（Fig 2A / 3A 共用） ==============================
plot_umap = function(obj) {
  d   = as.data.table(Embeddings(obj, "umap"))
  setnames(d, c("UMAP1", "UMAP2"))
  d$ct = obj$ct
  lab = d[, .(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2)), by = ct]
  ggplot(d, aes(UMAP1, UMAP2, colour = ct)) +
    ggrastr::rasterise(geom_point(size = 0.05, stroke = 0), dpi = 300) +
    geom_text_repel(data = lab, aes(label = ct), colour = "black",
                    size = 8 / .pt, min.segment.length = Inf, seed = 1) +
    scale_colour_manual(values = ct_col) +
    labs(x = "UMAP 1", y = "UMAP 2") +
    theme(legend.position = "none")
}

# 397. 重画 Fig 3A：验证队列 UMAP ==============================
sc_val$ct = factor(unname(ct_lab[as.character(sc_val$celltype)]), levels = names(ct_col))
print(sum(is.na(sc_val$ct)))                               # 应为 0
p3a = plot_umap(sc_val)

# 398. 整理一致性数据 ==============================
tier_short = c(T1_Transport = "Mn transport", T2_Enzyme = "Mn enzymes",
               T3_Glyco     = "Mn glycosylation", T4_STING = "cGAS–STING")
fmt_p      = function(p) ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p))
conc[, lab := paste0(ct_lab[cell], " — ", tier_short[tier])]
conc       = conc[order(p_sign_BH, -k_all / n_all)]
conc[, lab := factor(lab, levels = rev(lab))]
bar        = rbind(conc[, .(lab, cohort = "Discovery (n = 11)",  k = k_disc, n = n_disc)],
                   conc[, .(lab, cohort = "Validation (n = 6)",  k = k_val,  n = n_val)])
bar[, prop   := k / n]
bar[, cohort := factor(cohort, levels = c("Validation (n = 6)", "Discovery (n = 11)"))]

# 399. 重画 Fig 3B：两队列方向一致性条形图 ==============================
p3b = ggplot(bar, aes(prop, lab, fill = cohort)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = paste0(k, "/", n)), position = position_dodge(width = 0.75),
            hjust = 1.15, size = 8 / .pt, colour = "white") +
  geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_text(data = conc, inherit.aes = FALSE, hjust = 0, size = 8 / .pt,
            aes(x = 1.04, y = lab, label = paste0(k_all, "/", n_all, "   ", fmt_p(p_sign_BH)))) +
  annotate("text", x = 1.04, y = Inf, label = "Pooled   BH P", hjust = 0, vjust = -0.6,
           size = 8 / .pt, fontface = "bold") +
  scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  scale_fill_manual(values = c("Discovery (n = 11)" = "grey30", "Validation (n = 6)" = "grey65"),
                    breaks = c("Discovery (n = 11)", "Validation (n = 6)"), name = NULL) +
  coord_cartesian(xlim = c(0, 1), clip = "off") +
  labs(x = "Patients with concordant direction\n(vs osteoblastic OS cells)", y = NULL) +
  theme(legend.position = "bottom",
        plot.margin     = margin(15, 75, 5, 5))

# 400. 拼合并导出 Fig 3 ==============================
fig3 = (free(p3a) | p3b) +
  plot_layout(widths = c(0.8, 1.2)) +
  plot_annotation(tag_levels = "A")
save_jtm(fig3, "Figure3", h = 95)
saveRDS(list(conc = conc, bar = bar), "results/figures/final/fig3_data.rds")
# 403. UMAP 标签加白色描边 ==============================
plot_umap = function(obj) {
  d   = as.data.table(Embeddings(obj, "umap"))
  setnames(d, c("UMAP1", "UMAP2"))
  d$ct = obj$ct
  lab = d[, .(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2)), by = ct]
  ggplot(d, aes(UMAP1, UMAP2, colour = ct)) +
    ggrastr::rasterise(geom_point(size = 0.05, stroke = 0), dpi = 300) +
    geom_text_repel(data = lab, aes(label = ct), colour = "black",
                    bg.colour = "white", bg.r = 0.15,
                    size = 8 / .pt, min.segment.length = Inf, seed = 1) +
    scale_colour_manual(values = ct_col) +
    labs(x = "UMAP 1", y = "UMAP 2") +
    theme(legend.position = "none")
}

# 404. 重新导出 Fig 3（加宽 A） ==============================
p3a  = plot_umap(sc_val)
fig3 = (free(p3a) | p3b) +
  plot_layout(widths = c(1.5, 1)) +
  plot_annotation(tag_levels = "A")
save_jtm(fig3, "Figure3", h = 95)

