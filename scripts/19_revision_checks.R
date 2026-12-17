# Run after the relevant sections of 00. Plot helpers are defined here.
library(Seurat)
library(grid)
library(ggrastr)
library(survival)

library(ggplot2)
library(patchwork)
library(data.table)
library(ggrepel)

W_FULL    = 176
W_HALF    = 85
final_dir = "results/figures/final"
dir.create(final_dir, showWarnings = FALSE, recursive = TRUE)

save_jtm = function(p, name, h, w = W_FULL) {
  ggsave(file.path(final_dir, paste0(name, ".tiff")), p, width = w, height = h,
         units = "mm", dpi = 300, device = ragg::agg_tiff, compression = "lzw")
  ggsave(file.path(final_dir, paste0(name, ".pdf")),  p, width = w, height = h,
         units = "mm", device = cairo_pdf)
}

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

ct_lab = c(OS_Osteoblastic   = "Osteoblastic OS",  OS_Chondroblastic = "Chondroblastic OS",
           Fibroblast_MSC    = "Fibroblast/MSC",   Myeloid           = "Myeloid",
           Osteoclast        = "Osteoclast",       Endothelial       = "Endothelial",
           Pericyte          = "Pericyte",         T_NK              = "T/NK",
           B_Plasma          = "B/plasma",         Mast              = "Mast",
           Lung_epithelial   = "Lung epithelial",  Myocyte           = "Myocyte")
tier_lab = c(T1_Transport = "T1 transport",     T2_Enzyme = "T2 Mn enzymes",
             T3_Glyco     = "T3 glycosylation", T4_STING  = "T4 cGAS–STING")

ct_col = c("Osteoblastic OS"   = "#3B75AF", "Chondroblastic OS" = "#8FB8DE",
           "Fibroblast/MSC"    = "#E69F00", "Myeloid"           = "#009E73",
           "Osteoclast"        = "#CC79A7", "Endothelial"       = "#D55E00",
           "Pericyte"          = "#B8860B", "T/NK"              = "#7B3294",
           "B/plasma"          = "#C2A5CF", "Mast"              = "#999999",
           "Lung epithelial"   = "#66C2A5", "Myocyte"           = "#4D4D4D")

fmt_p = function(p) ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p))

plot_umap = function(obj) {
  d   = as.data.table(Seurat::Embeddings(obj, "umap"))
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
library(CellChat)
# 408. 读入 CellChat 对象并提取通讯表 ==============================
cellchat = readRDS("data_proc/cellchat.rds")
cc_df    = as.data.table(subsetCommunication(cellchat))
print(dim(cc_df))
print(colnames(cc_df))
print(levels(cellchat@idents))

# 409. 查看关键配体–受体对 ==============================
key = cc_df[grepl("MIF|^COL|SPP1|ITGA10|CD74", interaction_name)]
print(key[order(-prob)][1:40, .(source, target, interaction_name_2, prob, pval)])

# 410. 查看细胞间通讯数量与强度矩阵 ==============================
print(round(cellchat@net$count, 0))
print(round(cellchat@net$weight, 2))
# 419. 定义细胞顺序与矩阵转换函数 ==============================
ct_order = c("Myeloid", "Endothelial", "Pericyte", "Osteoclast", "Fibroblast/MSC",
             "T/NK", "Chondroblastic OS", "Osteoblastic OS")
mat_long = function(m) {
  d = as.data.table(as.table(m))
  setnames(d, c("source", "target", "value"))
  d[, source := factor(unname(ct_lab[source]), levels = rev(ct_order))]
  d[, target := factor(unname(ct_lab[target]), levels = ct_order)]
  d
}
plot_mat = function(d, title) {
  ggplot(d, aes(target, source, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    scale_fill_gradient(low = "white", high = "#B2182B", name = "Strength") +
    labs(x = "Receiver", y = "Sender", title = title) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.line   = element_blank(),
          axis.ticks  = element_blank())
}

# 420. 重画 Fig 4A：全部通讯强度 ==============================
p4a = plot_mat(mat_long(cellchat@net$weight), "All interactions")

# 421. 重画 Fig 4B：整合素通讯强度 ==============================
itg = cc_df[grepl("ITG", receptor), .(value = sum(prob)), by = .(source, target)]
itg = merge(CJ(source = levels(cellchat@idents), target = levels(cellchat@idents)),
            itg, by = c("source", "target"), all.x = TRUE)
itg[is.na(value), value := 0]
itg[, source := factor(unname(ct_lab[source]), levels = rev(ct_order))]
itg[, target := factor(unname(ct_lab[target]), levels = ct_order)]
p4b = plot_mat(itg, "Integrin receptors") +
  theme(axis.text.y = element_blank(), axis.title.y = element_blank())

# 422. 重画 Fig 4C：精选配体–受体气泡图 ==============================
pairs = c("MIF - (CD74+CXCR4)",      "MIF - (CD74+CD44)",       "APP - CD74",
          "COL1A1 - (ITGA10+ITGB1)", "COL1A2 - (ITGA10+ITGB1)", "COL1A1 - (ITGA1+ITGB1)",
          "COL1A1 - (ITGA11+ITGB1)", "SPP1 - (ITGAV+ITGB1)",    "SPP1 - (ITGA5+ITGB1)",
          "SPP1 - CD44")
sel = cc_df[trimws(interaction_name_2) %in% pairs]
sel[, pair := factor(trimws(interaction_name_2), levels = rev(pairs))]
sel[, link := paste0(ct_lab[as.character(source)], " → ", ct_lab[as.character(target)])]
must      = c("Chondroblastic OS → Myeloid", "Endothelial → Myeloid",
              "Fibroblast/MSC → Chondroblastic OS", "Osteoclast → Osteoclast")
ranked    = sel[, .(s = sum(prob)), by = link][order(-s), link]
top_links = unique(c(must, ranked))[1:14]
print(top_links)
sel = sel[link %in% top_links]
sel[, link := factor(link, levels = top_links)]
p4c = ggplot(sel, aes(link, pair)) +
  geom_point(aes(size = prob, colour = prob)) +
  scale_colour_gradient(low = "#9ECAE1", high = "#08306B", name = "Communication\nprobability") +
  scale_size_continuous(range = c(1, 4), guide = "none") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x      = element_text(angle = 45, hjust = 1),
        panel.grid.major = element_line(linewidth = 0.2, colour = "grey92"))

# 423. 重画 Fig 4D：受体表达点图 ==============================
sc    = readRDS("data_proc/sc_tme_scored.rds")
sc$ct = factor(unname(ct_lab[as.character(sc$celltype)]), levels = rev(ct_order))
rec   = c("CD74", "CXCR4", "CD44", "ITGB1", "ITGA1", "ITGA10", "ITGA11", "ITGA5", "ITGAV", "ITGB3")
p4d = Seurat::DotPlot(sc, features = rec, group.by = "ct",
                      cols = c("grey85", "#3B75AF"), dot.scale = 3.5) +
  theme_jtm() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic")) +
  guides(colour = guide_colourbar(title = "Scaled mean\nexpression"),
         size   = guide_legend(title = "% expressing")) +
  labs(x = NULL, y = NULL)

# 424. 拼合并导出
file.info(file.path(final_dir, "Figure4.tiff"))[, c("size", "mtime")]
sapply(c("p4a", "p4b", "p4c", "sc", "p4d", "fig4"), exists)
# 424. 拼合并导出 Fig 4 ==============================
fig4 = (p4a | p4b) / p4c / p4d +
  plot_layout(heights = c(1, 1.1, 0.8)) +
  plot_annotation(tag_levels = "A")
save_jtm(fig4, "Figure4", h = 220)
saveRDS(list(weight = cellchat@net$weight, itg = itg, sel = sel),
        "results/figures/final/fig4_data.rds")
file.info(file.path(final_dir, "Figure4.tiff"))[, c("size", "mtime")]
# 425. 修正 Fig 4D 图例为横向并排 ==============================
p4d = p4d +
  guides(colour = guide_colourbar(title = "Scaled mean expression", title.position = "top",
                                  direction = "horizontal",
                                  barwidth = unit(22, "mm"), barheight = unit(2.5, "mm")),
         size   = guide_legend(title = "% expressing", title.position = "top", nrow = 1)) +
  theme(legend.position = "right",
        legend.box      = "vertical",
        legend.margin   = margin(0, 0, 0, 0))

fig4 = (p4a | p4b) / p4c / p4d +
  plot_layout(heights = c(1, 1.1, 0.85)) +
  plot_annotation(tag_levels = "A")
save_jtm(fig4, "Figure4", h = 225)
sp_cor = fread("results/spatial_within_sample_cor.csv")
sp_all = fread("results/spatial_all_pairs_cor.csv")

for (d in list(sp_cor,sp_all)) {
  d[, patient := paste0("P", gsub("[^0-9]", "", sub("^GSM[0-9]+_", "", prefix)))]
  stopifnot(uniqueN(d$patient)==19L)
}
sa_pt = sp_all[, .(rho=mean(rho)), by=.(patient,cell,mn)]

# 428. 空间数据的标签对照 ==============================
sp_cell_lab = c(ct_lab, Fibroblast = "Fibroblast/MSC", Tumour = "Tumor", Tumor = "Tumor")
mn_lab      = c(T1_Transport = "Mn transport", T2_Enzyme = "Mn enzymes",
                T3_Glyco     = "Mn glycosylation", T4_STING = "cGAS–STING", aVb3 = "αvβ3 integrin")
fix_lab     = function(x, map) ifelse(x %in% names(map), map[x], gsub("_", " ", x))
print(unique(sp_all$cell)); print(unique(sp_all$mn))

# 429. 重画 Fig 5B：组织内相关系数中位数热图 ==============================
hm5 = sa_pt[, .(rho = median(rho)), by = .(cell, mn)]
hm5[, cell := fix_lab(cell, sp_cell_lab)]
hm5[, mn   := factor(fix_lab(mn, mn_lab), levels = mn_lab)]
# 430. 重画 Fig 5C：每位病人的组织内相关系数 ==============================
pc = sp_cor[, .(rho = mean(rho)), by = .(patient, cell, mn)]
pc[, lab := paste0(fix_lab(cell, sp_cell_lab), " — ", fix_lab(mn, mn_lab))]
pos = pc[, .(k = sum(rho > 0), n = .N, med = median(rho)), by = lab][order(-med)]
pc[, lab := factor(lab, levels = rev(pos$lab))]
pos[, lab := factor(lab, levels = rev(pos$lab))]
print(pos)
# 435. 定义空间基因集并读入代表性样本 ==============================
library(Seurat)
sp_dir    = "data_raw/spatial"
cell_sets = list(OS_Osteoblastic = c("RUNX2", "ALPL", "IBSP", "COL1A1"),
                 Osteoclast      = c("ACP5", "CTSK", "MMP9", "DCSTAMP"),
                 Myeloid         = c("CD74", "LYZ", "CD68", "CD14"))
t2_genes  = c("SOD2", "ARG2", "GLUL", "PC", "PPM1A", "PPM1B")
rep_cand  = sp_all[cell == "Myeloid" & mn == "T2_Enzyme" & n_spots > 1000]
rep_cand[, dist := abs(rho - median(rho))]
rep_p     = rep_cand[order(dist)][1, prefix]
print(rep_cand[order(dist)][1:3, .(prefix, rho, n_spots)])
st        = NormalizeData(Load10X_Spatial(file.path(sp_dir, "samples", rep_p)))

# 436. 计算五个展示评分并做邻域平滑 ==============================
show_sets = list(Tumor = cell_sets$OS_Osteoblastic, Myeloid = cell_sets$Myeloid,
                 T2    = t2_genes,                   Osteoclast = cell_sets$Osteoclast)
show_sets = lapply(show_sets, intersect, rownames(st))
st        = AddModuleScore(st, features = show_sets, name = "Show")
ex        = GetAssayData(st, layer = "data")
sc5       = data.table(Tumor      = st$Show1, Myeloid = st$Show2,
                       T2         = st$Show3, Osteoclast = st$Show4,
                       aVb3       = colMeans(as.matrix(ex[intersect(c("ITGAV", "ITGB3"), rownames(ex)), , drop = FALSE])))
coords    = GetTissueCoordinates(st)[colnames(st), ]
D         = as.matrix(dist(coords[, c("x", "y")]))
nn        = t(apply(D, 1, function(r) order(r)[1:7]))
rm(D); gc()
smooth    = function(v) rowMeans(matrix(v[nn], nrow = nrow(nn)))
sc5       = sc5[, lapply(.SD, smooth)]
sc5[, `:=`(x = coords$x, y = coords$y)]

stopifnot(all(pos$n==19L))
saveRDS(list(sc5=sc5,rep_p=rep_p,hm5=hm5,pc=pc,pos=pos),"results/figures/final/fig5_data_19pt.rds")

imm  = fread("results/gse21257_immune_scores.csv")
tclin = fread("data_proc/target_clin_scores.csv")
gclin = fread("data_proc/gse21257_clin_scores.csv")
null = readRDS("results/random_null_gse21257.rds")
rnd  = fread("results/random_geneset_gse21257.csv")
for (d in list(imm, tclin, gclin, rnd)) { print(colnames(d)); print(head(d, 2)) }
str(null, max.level = 1)


# 450. 重新计算 TARGET 的免疫细胞评分 ==============================
texpr = readRDS("data_proc/target_expr.rds")
print(dim(texpr)); print(class(texpr))
imm_sets = list(T_cell      = c("CD3D", "CD3E", "CD3G", "CD2", "CD5", "LCK"),
                CD8_T       = c("CD8A", "CD8B"),
                Macrophage  = c("CD68", "CD163", "CD14", "C1QA", "C1QB"),
                Endothelial = c("VWF", "PECAM1", "CDH5", "EMCN"),
                Osteoclast  = c("ACP5", "CTSK", "MMP9"))
tx    = as.matrix(texpr)
z_t   = t(scale(t(tx)))
cs_t  = sapply(imm_sets, function(g) colMeans(z_t[intersect(g, rownames(z_t)), , drop = FALSE]))
sting_t = tclin$T4_STING[match(colnames(tx), tclin$sample)]
print(sum(!is.na(sting_t)))                                # 应为 88

# 451. 两个队列的 STING–细胞相关系数（核对原图） ==============================
cor_t = apply(cs_t, 2, cor, y = sting_t, method = "spearman", use = "complete.obs")
cor_g = sapply(names(imm_sets), function(k) cor(imm$STING, imm[[k]], method = "spearman"))
print(round(rbind(TARGET = cor_t, GSE21257 = cor_g), 2))

# 452. 逻辑回归：转移 ~ STING（± 免疫细胞） ==============================
d6  = imm[, .(meta  = as.integer(meta),
              STING = scale(STING)[, 1],
              Tcell = scale(T_cell)[, 1],
              Mac   = scale(Macrophage)[, 1])]
fit = function(f, model) {
  m  = glm(f, data = d6, family = binomial)
  ci = confint.default(m)
  data.table(model = model, term = names(coef(m))[-1],
             OR = exp(coef(m)[-1]), lo = exp(ci[-1, 1]), hi = exp(ci[-1, 2]),
             p  = summary(m)$coefficients[-1, 4])
}
lr = rbind(fit(meta ~ STING,         "STING alone"),
           fit(meta ~ STING + Tcell, "STING + T cells"),
           fit(meta ~ STING + Mac,   "STING + macrophages"))
print(lr); print(table(imm$meta))
# 453. 重画 Fig 6A：STING 与免疫细胞评分相关性热图 ==============================
imm_lab = c(T_cell = "T cells", CD8_T = "CD8+ T cells", Macrophage = "Macrophages",
            Endothelial = "Endothelial cells", Osteoclast = "Osteoclasts")
coh_lab = c(TARGET = "TARGET-OS\n(RNA-seq, n = 88)", GSE21257 = "GSE21257\n(array, n = 53)")
h6 = rbind(data.table(cohort = "TARGET",   cell = names(cor_t), rho = cor_t),
           data.table(cohort = "GSE21257", cell = names(cor_g), rho = cor_g))
h6[, cohort := factor(coh_lab[cohort], levels = coh_lab)]
h6[, cell   := factor(imm_lab[cell],   levels = rev(imm_lab))]
p6a = ggplot(h6, aes(cohort, cell, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 8 / .pt) +
  scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, 0.8),
                      guide = guide_colourbar(title = "Spearman ρ with\nSTING score",
                                              barheight = unit(25, "mm"), barwidth = unit(2.5, "mm"))) +
  labs(x = NULL, y = NULL) +
  theme(axis.line = element_blank(), axis.ticks = element_blank())

# 454. 重画 Fig 6B：转移的逻辑回归森林图 ==============================
term_lab = c(STING = "STING score", Tcell = "T-cell score", Mac = "Macrophage score")
mod_lv   = c("STING alone", "STING + T cells", "STING + macrophages")
lr[, y    := match(model, mod_lv) + ifelse(term == "STING", -0.15, 0.15)]
lr[, term := factor(term_lab[term], levels = term_lab)]
p6b = ggplot(lr, aes(OR, y, colour = term)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4) +
  geom_point(size = 1.6) +
  scale_x_log10(breaks = c(0.1, 0.3, 1, 2)) +
  scale_y_reverse(breaks = 1:3, labels = mod_lv) +
  scale_colour_manual(values = c("STING score" = "black", "T-cell score" = "grey55",
                                 "Macrophage score" = "#009E73"), name = NULL) +
  labs(x = "OR for metastasis per SD (log scale)", y = NULL,
       title = "GSE21257: metastasis (34 vs 19)") +
  theme(legend.position = "bottom")

# 455. 重画 Fig 6C：随机基因集零分布 ==============================
fmt_p2 = function(p) formatC(signif(p, 2), format = "fg")
test_lab = c(STING_meta = "STING score vs metastasis",
             Glyco_cox  = "Mn glycosylation vs overall survival")
nd = rbind(data.table(test = test_lab["STING_meta"], lp = -log10(null$null_meta)),
           data.table(test = test_lab["Glyco_cox"],  lp = -log10(null$null_cox)))
od = data.table(test = test_lab[names(null$obs)], lp = -log10(null$obs),
                lab  = paste0("Observed P = ", fmt_p2(null$obs),
                              "\nEmpirical P = ", fmt_p2(null$emp)))
nd[, test := factor(test, levels = test_lab)]
od[, test := factor(test, levels = test_lab)]
p6c = ggplot(nd, aes(lp)) +
  geom_histogram(bins = 40, fill = "grey75", colour = NA) +
  geom_vline(data = od, aes(xintercept = lp), colour = "#B2182B", linewidth = 0.6) +
  geom_text(data = od, aes(x = lp, y = Inf, label = lab), hjust = -0.05, vjust = 1.3,
            size = 8 / .pt, colour = "#B2182B", lineheight = 0.9) +
  facet_wrap(~ test, nrow = 1, scales = "free") +
  labs(x = expression(-log[10](P) ~ "of 1,000 random gene sets of equal size"), y = "Count")

# 456. 拼合并导出 Fig 6 ==============================
fig6 = (p6a | p6b) / p6c +
  plot_layout(heights = c(1, 0.9)) +
  plot_annotation(tag_levels = "A")
fig6[[1]] = NULL
fig6 = ((p6a | p6b) + plot_layout(widths = c(0.8, 1.2))) / p6c +
  plot_layout(heights = c(1, 0.9)) +
  plot_annotation(tag_levels = "A")
save_jtm(fig6, "Figure6", h = 150)
saveRDS(list(h6 = h6, lr = lr, nd = nd, od = od),
        "results/figures/final/fig6_data.rds")
# 457. 修正 Fig 6A：队列名称分三行 ==============================
coh_lab3 = c("TARGET-OS\n(RNA-seq,\nn = 88)", "GSE21257\n(array,\nn = 53)")
h6[, cohort := factor(coh_lab3[as.integer(cohort)], levels = coh_lab3)]
p6a = p6a %+% h6

# 458. 重画 Fig 6B：标准森林图（每行一个系数） ==============================
row_lab = c("STING alone|STING score"              = "STING (alone)",
            "STING + T cells|STING score"          = "STING (+ T cells)",
            "STING + T cells|T-cell score"         = "T cells",
            "STING + macrophages|STING score"      = "STING (+ macrophages)",
            "STING + macrophages|Macrophage score" = "Macrophages")
lr[, row := factor(row_lab[paste(model, term, sep = "|")], levels = rev(row_lab))]
lr[, txt := sprintf("%.2f (%.2f–%.2f)", OR, lo, hi)]
p6b = ggplot(lr, aes(OR, row, colour = term)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4) +
  geom_point(size = 1.6) +
  geom_text(aes(x = Inf, label = txt), hjust = -0.1, size = 8 / .pt, colour = "black") +
  annotate("text", x = Inf, y = Inf, label = "OR (95% CI)", hjust = -0.1, vjust = -0.6,
           size = 8 / .pt, fontface = "bold") +
  scale_x_log10(breaks = c(0.1, 0.3, 1, 2)) +
  scale_colour_manual(values = c("STING score" = "black", "T-cell score" = "grey55",
                                 "Macrophage score" = "#009E73")) +
  coord_cartesian(clip = "off") +
  labs(x = "OR for metastasis per SD (log scale)", y = NULL,
       title = "GSE21257: metastasis (34 vs 19)") +
  theme(legend.position = "none", plot.margin = margin(15, 70, 5, 5))

# 459. 修正 Fig 6C：P 值文字放在竖线左侧 ==============================
p6c = ggplot(nd, aes(lp)) +
  geom_histogram(bins = 40, fill = "grey75", colour = NA) +
  geom_vline(data = od, aes(xintercept = lp), colour = "#B2182B", linewidth = 0.6) +
  geom_text(data = od, aes(x = lp, y = Inf, label = lab), hjust = 1.05, vjust = 1.3,
            size = 8 / .pt, colour = "#B2182B", lineheight = 0.9) +
  facet_wrap(~ test, nrow = 1, scales = "free") +
  labs(x = expression(-log[10](P) ~ "of 1,000 random gene sets of equal size"), y = "Count")

# 460. 重新拼合并导出 Fig 6 ==============================
fig6 = ((p6a | p6b) + plot_layout(widths = c(1, 1.3))) / p6c +
  plot_layout(heights = c(1, 0.9)) +
  plot_annotation(tag_levels = "A")
save_jtm(fig6, "Figure6", h = 150)
saveRDS(list(h6 = h6, lr = lr, nd = nd, od = od),
        "results/figures/final/fig6_data.rds")
# 461. 修正 Fig 6A 横轴标签 ==============================
coh_lab4 = c("TARGET-OS\n(n = 88)", "GSE21257\n(n = 53)")
h6[, cohort := factor(coh_lab4[as.integer(cohort)], levels = coh_lab4)]
p6a = p6a %+% h6

# 462. 修正 Fig 6B 标题位置 ==============================
p6b = p6b + theme(plot.title.position = "plot")

# 463. 修正 Fig 6C：左格文字放右侧，右格放左侧 ==============================
od[, hj := ifelse(test == test_lab["STING_meta"], -0.05, 1.05)]
p6c = ggplot(nd, aes(lp)) +
  geom_histogram(bins = 40, fill = "grey75", colour = NA) +
  geom_vline(data = od, aes(xintercept = lp), colour = "#B2182B", linewidth = 0.6) +
  geom_text(data = od, aes(x = lp, y = Inf, label = lab, hjust = hj), vjust = 1.3,
            size = 8 / .pt, colour = "#B2182B", lineheight = 0.9) +
  facet_wrap(~ test, nrow = 1, scales = "free") +
  labs(x = expression(-log[10](P) ~ "of 1,000 random gene sets of equal size"), y = "Count")

# 464. 重新拼合并导出 Fig 6 ==============================
fig6 = ((p6a | p6b) + plot_layout(widths = c(1.2, 1))) / p6c +
  plot_layout(heights = c(1, 0.9)) +
  plot_annotation(tag_levels = "A")
save_jtm(fig6, "Figure6", h = 150)
saveRDS(list(h6 = h6, lr = lr, nd = nd, od = od),
        "results/figures/final/fig6_data.rds")
# 465. Fig 6A 图例移到下方 ==============================
p6a = p6a +
  guides(fill = guide_colourbar(title = "Spearman ρ with STING score", title.position = "top",
                                direction = "horizontal",
                                barwidth = unit(30, "mm"), barheight = unit(2.5, "mm"))) +
  theme(legend.position = "bottom")

# 466. Fig 6C 左格横轴延长，给文字留空间 ==============================
blank = data.table(test = factor(test_lab["STING_meta"], levels = test_lab), lp = 5.5)
p6c   = p6c + geom_blank(data = blank)

# 467. 重新拼合并导出 Fig 6 ==============================
fig6 = ((p6a | p6b) + plot_layout(widths = c(1, 1.2))) / p6c +
  plot_layout(heights = c(1, 0.9)) +
  plot_annotation(tag_levels = "A")
save_jtm(fig6, "Figure6", h = 150)
saveRDS(list(h6 = h6, lr = lr, nd = nd, od = od),
        "results/figures/final/fig6_data.rds")
trials = fread("results/drug/clinicaltrials_osteosarcoma.csv")
print(colnames(trials))
print(table(trials$relevant, useNA = "ifany"))
print(trials[relevant != "Yes" & relevant != "No", 1:4])
# 469. 用 ClinicalTrials.gov API 核实 4 个待定试验 ==============================
library(jsonlite)
chk_ids = c("NCT04383288", "NCT01194284", "NCT01459484", "NCT02517918")
get_trial = function(id) {
  f = tempfile(fileext = ".json")
  system2("curl", c("-s", "-o", f,
                        paste0("https://clinicaltrials.gov/api/v2/studies/", id)))
  j  = fromJSON(f, simplifyVector = TRUE)
  ps = j$protocolSection
  data.table(nct        = id,
             type       = ps$designModule$studyType,
             phase      = paste(ps$designModule$phases, collapse = "/"),
             status     = ps$statusModule$overallStatus,
             conditions = paste(ps$conditionsModule$conditions, collapse = "; "),
             interventions = paste(ps$armsInterventionsModule$interventions$name, collapse = "; "))
}
chk = rbindlist(lapply(chk_ids, get_trial), fill = TRUE)
print(chk[, .(nct, type, phase, status)])
for (i in seq_len(nrow(chk))) {
  cat("\n====", chk$nct[i], "====\n")
  cat("Conditions:   ", chk$conditions[i], "\n")
  cat("Interventions:", chk$interventions[i], "\n")
}
# 470. 更新待定试验，并复查所有"Yes"试验的研究类型 ==============================
trials[nct %in% c("NCT01459484", "NCT02517918"), relevant := "Yes"]
trials[nct %in% c("NCT04383288", "NCT01194284"), relevant := "No_observational"]
yes_ids = trials[grepl("^Yes", relevant), unique(nct)]
yes_chk = rbindlist(lapply(yes_ids, get_trial), fill = TRUE)
print(yes_chk[, .(nct, type, phase)])
obs_ids = yes_chk[type != "INTERVENTIONAL", nct]
trials[nct %in% obs_ids, relevant := "No_observational"]
fwrite(trials, "results/drug/clinicaltrials_osteosarcoma_verified.csv")

# 471. 统计各类药物的骨肉瘤干预性试验数 ==============================
drug_lab = c(mifamurtide = "Mifamurtide (NOD2; macrophage activation)",
             zoledronic  = "Zoledronic acid (osteoclast)",
             denosumab   = "Denosumab (RANKL; osteoclast)",
             pexidartinib = "CSF1R inhibitor (surufatinib)",
             manganese   = "Manganese",
             sting       = "STING agonists",
             cilengitide = "Integrin αvβ3 inhibitor")
cnt = trials[, .(n = uniqueN(nct[grepl("^Yes", relevant)])), by = query]
cnt[, drug := drug_lab[query]]
print(cnt)
# 472. 重画 Fig 7B：骨肉瘤干预性试验数（按靶细胞着色） ==============================
cnt[, compartment := fcase(query %in% c("mifamurtide", "pexidartinib"), "Myeloid",
                           query %in% c("zoledronic", "denosumab", "cilengitide"), "Osteoclast",
                           query %in% c("sting", "manganese"), "Endothelial")]
cnt[, drug := factor(drug, levels = cnt[order(n, decreasing = FALSE), drug])]
p7b = ggplot(cnt, aes(n, drug, fill = compartment)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = n), hjust = -0.4, size = 8 / .pt) +
  scale_fill_manual(values = c(Myeloid = "#009E73", Osteoclast = "#CC79A7", Endothelial = "#D55E00"),
                    name = "Target compartment") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15)), breaks = 0:5) +
  labs(x = "Interventional osteosarcoma trials (ClinicalTrials.gov)", y = NULL) +
  theme(legend.position = "bottom")

# 473. 重画 Fig 7A：可成药靶点在各细胞中的表达 ==============================
sc    = readRDS("data_proc/sc_tme_scored.rds")
ct_order = c("Myeloid", "Endothelial", "Pericyte", "Osteoclast", "Fibroblast/MSC",
             "T/NK", "Chondroblastic OS", "Osteoblastic OS")
sc$ct = factor(unname(ct_lab[as.character(sc$celltype)]), levels = rev(ct_order))
tg = list("Myeloid-directed"    = c("NOD2", "CSF1R", "CD74", "MIF"),
          "Osteoclast-directed" = c("TNFRSF11A", "FDPS", "ITGAV", "ITGB3"),
          "cGAS–STING"          = c("CGAS", "TMEM173", "STING1", "TBK1", "IRF3"),
          "Mn enzymes"          = c("SOD2", "GLUL", "ARG2"))
tg = lapply(tg, intersect, rownames(sc))
print(tg)
p7a = Seurat::DotPlot(sc, features = tg, group.by = "ct",
                      cols = c("grey85", "#3B75AF"), dot.scale = 3.5) +
  theme_jtm() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic")) +
  guides(colour = guide_colourbar(title = "Scaled mean\nexpression"),
         size   = guide_legend(title = "% expressing")) +
  labs(x = NULL, y = NULL)

# 474. 拼合并导出 Fig 7 ==============================
fig7 = p7a / p7b +
  plot_layout(heights = c(1.2, 0.8)) +
  plot_annotation(tag_levels = "A")
save_jtm(fig7, "Figure7", h = 150)
saveRDS(list(cnt = cnt, tg = tg), "results/figures/final/fig7_data.rds")
rm(sc); gc()
# 475. 修正 Fig 7A 分组标题与 STING 基因名 ==============================
p7a$data$feature.groups = factor(p7a$data$feature.groups, levels = names(tg),
                                 labels = c("Myeloid", "Osteoclast", "cGAS–STING", "Mn enzymes"))
p7a = p7a + scale_x_discrete(labels = function(x) sub("TMEM173", "STING1", x))

# 476. 重新拼合并导出 Fig 7，然后释放内存 ==============================
fig7 = p7a / p7b +
  plot_layout(heights = c(1.2, 0.8)) +
  plot_annotation(tag_levels = "A")
save_jtm(fig7, "Figure7", h = 150)
rm(p7a, fig7); gc()
sc    = readRDS("data_proc/sc_tme_scored.rds")
sc$ct = factor(unname(ct_lab[as.character(sc$celltype)]), levels = names(ct_col))
f2    = readRDS("results/figures/final/fig2_data.rds")
mn_genes = list(
  "T1 transport"     = c("SLC39A8", "SLC39A14", "SLC30A10", "SLC11A2", "ATP2C1", "ATP13A1", "TMEM165", "TFRC"),
  "T2 Mn enzymes"    = c("SOD2", "ARG2", "GLUL", "PC", "PPM1A", "PPM1B"),
  "T3 glycosylation" = c("B4GALT1", "GALNT1", "GALNT2", "XYLT1", "B3GAT3", "MGAT1"),
  "T4 cGAS–STING"    = c("CGAS", "TMEM173", "TBK1", "IRF3", "IFNB1", "CXCL10", "ISG15"))
p2a = plot_umap(sc)
p2b = ggplot(f2$hm, aes(tier, ct, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", z)), size = 8 / .pt) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "z-score\n(within tier)") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank())
ct_order = c("Myeloid", "Endothelial", "Pericyte", "Osteoclast", "Fibroblast/MSC",
             "T/NK", "Chondroblastic OS", "Osteoblastic OS")
sc    = readRDS("data_proc/sc_tme_scored.rds")
sc$ct = factor(unname(ct_lab[as.character(sc$celltype)]), levels = rev(ct_order))
p2a   = plot_umap(sc)
p2c   = DotPlot(sc, features = mn_genes, group.by = "ct", cols = c("grey85", "#3B75AF"), dot.scale = 3.5) +
  theme_jtm() +
  scale_x_discrete(labels = function(x) sub("TMEM173", "STING1", x)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"),
        legend.position = "bottom", legend.box = "horizontal", legend.margin = margin(0, 0, 0, 0)) +
  guides(colour = guide_colourbar(title = "Scaled mean expression", title.position = "top",
                                  barwidth = unit(25, "mm"), barheight = unit(2.5, "mm")),
         size   = guide_legend(title = "% expressing", title.position = "top")) +
  labs(x = NULL, y = NULL)
# D 面板：去掉按病灶类型的着色
p2d = ggplot(f2$pb, aes(score, ct)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3, width = 0.6, fill = NA) +
  geom_point(size = 0.8, colour = "#3B75AF", alpha = 0.8,
             position = position_jitter(height = 0.15, seed = 1)) +
  facet_wrap(~ tier, nrow = 1, scales = "free_x") +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  labs(x = "Mean module score per patient", y = NULL) +
  theme(panel.grid.major.x = element_line(linewidth = 0.2, colour = "grey90"),
        panel.spacing.x = unit(4, "mm"))
fig2 = (free(p2a) | p2b) / p2c / p2d +
  plot_layout(heights = c(1.1, 1, 1)) +
  plot_annotation(tag_levels = "A")
save_jtm(fig2, "Figure2", h = 220)

# 523. 读取 TARGET 评分和临床数据，确认列名 =====================
bk = fread("data_proc/target_clin_scores.csv")
names(bk)

# 524. 找出四个锰评分的列名 ====================================
tiers = grep("^T[0-9]", names(bk), value = TRUE)
tiers

# 525. 单因素 Cox 回归（和原来第 1187–1196 行相同） ============
library(survival)
cox_one = function(tier, time, event) {
  d = bk[!is.na(get(time)) & !is.na(get(event))]
  f = as.formula(paste0("Surv(", time, ", ", event, ") ~ scale(", tier, ")"))
  s = summary(coxph(f, data = d))
  data.table(tier, endpoint = event, n = nrow(d), events = sum(d[[event]]),
             HR = round(s$conf.int[1], 2), lo = round(s$conf.int[3], 2),
             hi = round(s$conf.int[4], 2), p = signif(s$coefficients[5], 3))
}
tg_cox = rbindlist(c(lapply(tiers, cox_one, time = "os_days",  event = "OS"),
                     lapply(tiers, cox_one, time = "efs_days", event = "EFS")))
tg_cox

# 526. 保存结果 ================================================
fwrite(tg_cox, "results/target_cox_tiers.csv")
# 528. 加载作图主题和包 ========================================

library(survival)
library(ggplot2)
library(data.table)

# 529. 读取 TARGET 结果和 GSE21257 数据 ========================
tg  = fread("results/target_cox_tiers.csv")
g21 = fread("data_proc/gse21257_clin_scores.csv")
tiers = c("T1_Transport", "T2_Enzyme", "T3_Glycosylation", "T4_STING")

# 530. GSE21257 单因素 Cox 回归（总生存） ======================
cox_g = function(tier) {
  f = as.formula(paste0("Surv(os_mon, OS) ~ scale(", tier, ")"))
  s = summary(coxph(f, data = g21))
  data.table(tier, endpoint = "OS", n = s$n, events = s$nevent,
             HR = s$conf.int[1], lo = s$conf.int[3], hi = s$conf.int[4],
             p  = s$coefficients[5])
}
g_cox = rbindlist(lapply(tiers, cox_g))
g_cox

# 531. 合并两个队列并加标签 ====================================
tg[, cohort := "TARGET-OS"]
g_cox[, cohort := "GSE21257"]
fs4 = rbind(tg, g_cox, fill = TRUE)
nm  = c(T1_Transport = "Mn transport", T2_Enzyme = "Mn-dependent enzymes",
        T3_Glycosylation = "Mn glycosylation", T4_STING = "cGAS\u2013STING")
fs4[, tier_name := factor(nm[tier], levels = rev(nm))]
fs4[, ep_name   := ifelse(endpoint == "OS", "overall survival", "event-free survival")]
fs4[, panel     := sprintf("%s: %s\n(n = %d, %d events)", cohort, ep_name, n, events)]
fs4[, panel     := factor(panel, levels = unique(panel[order(cohort != "TARGET-OS", endpoint != "OS")]))]
fs4[, sig       := p < 0.05]
fs4[, lbl       := sprintf("%.2f (%.2f\u2013%.2f), P = %s", HR, lo, hi,
                           ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))]
fs4[, .(panel, tier_name, lbl)]

# 532. 画森林图 ================================================
p_s4 = ggplot(fs4, aes(x = HR, y = tier_name)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.4, colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, linewidth = 0.5) +
  geom_point(aes(fill = sig), shape = 21, size = 2, stroke = 0.5) +
  geom_text(aes(x = 3.2, label = lbl), hjust = 0, size = 8 / .pt) +
  scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = "#C0392B"), guide = "none") +
  scale_x_log10(limits = c(0.4, 12), breaks = c(0.5, 1, 2)) +
  facet_wrap(~ panel, nrow = 1) +
  labs(x = "Hazard ratio per SD (log scale)", y = NULL) +
  theme_jtm() +
  theme(strip.background = element_blank(),
        strip.text       = element_text(size = 8, face = "bold"))
p_s4

# 533. 保存图和作图数据 ========================================
save_jtm(p_s4, "FigS4_survival_forest", h = 65)
saveRDS(fs4, "results/figures/final/figS4_data.rds", compress = "xz")
# 534. 修改森林图：数字放在区间上方，收窄 x 轴 =================
p_s4 = ggplot(fs4, aes(x = HR, y = tier_name)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.4, colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.15, linewidth = 0.5) +
  geom_point(aes(fill = sig), shape = 21, size = 2, stroke = 0.5) +
  geom_text(aes(x = 1.06, label = lbl), nudge_y = 0.33, size = 8 / .pt) +
  scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = "#C0392B"), guide = "none") +
  scale_x_log10(limits = c(0.4, 2.8), breaks = c(0.5, 1, 2)) +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.8))) +
  facet_wrap(~ panel, nrow = 1) +
  labs(x = "Hazard ratio per SD (log scale)", y = NULL) +
  theme_jtm() +
  theme(strip.background = element_blank(),
        strip.text       = element_text(size = 8, face = "bold"))

# 535. 保存并打开 PDF 检查实际效果 =============================
save_jtm(p_s4, "FigS4_survival_forest", h = 75)
saveRDS(fs4, "results/figures/final/figS4_data.rds", compress = "xz")

# 539. 给数字加白色底，避免虚线穿过文字 ========================
p_s4 = p_s4 + NULL
p_s4$layers[[4]] = NULL
p_s4 = p_s4 +
  geom_label(aes(x = 1.06, label = lbl), nudge_y = 0.33, size = 8 / .pt,
             fill = "white", label.size = 0, label.r = unit(0, "pt"),
             label.padding = unit(0.6, "pt"))

# 540. 保存并打开 PDF ==========================================
save_jtm(p_s4, "FigS4_survival_forest", h = 75)
saveRDS(fs4, "results/figures/final/figS4_data.rds", compress = "xz")

# 582. 检查对象和列名（先运行，确认名字） ======================
library(Seurat); library(data.table)
sc_tme = readRDS("data_proc/sc_tme_scored.rds")
colnames(sc_tme@meta.data)          # 找到病人列和细胞类型列的名字
table(sc_tme$celltype)

mn_sets = list(
  T1_Transport     = c("SLC39A8", "SLC39A14", "SLC30A10", "SLC11A2", "ATP2C1", "ATP13A1", "TMEM165", "TFRC"),
  T2_Enzyme        = c("SOD2", "ARG1", "ARG2", "GLUL", "PC", "PPM1A", "PPM1B"),
  T3_Glycosylation = c("B4GALT1", "GALNT1", "GALNT2", "XYLT1", "B3GAT3", "MGAT1"),
  T4_STING         = c("CGAS", "STING1", "TBK1", "IRF3", "IFNB1", "CXCL10", "ISG15")
)
mn_sets$T4_STING  = c("CGAS", "TMEM173", "TBK1", "IRF3", "IFNB1", "CXCL10", "ISG15")
mn_sets$T2_Enzyme = setdiff(mn_sets$T2_Enzyme, "ARG1")

tier_sets = mn_sets

# 583. 设定列名 ============================================
table(sc_tme$celltype)       # 确认细胞类型的原始名字
pt_col = "patient"           # ← 若第 582 步显示病人列不叫 patient，这里改掉
ct_col = "celltype"
ref_ct = "OS_Osteoblastic"

# 584. 做伪批量矩阵：每个“病人 × 细胞类型”取平均表达 ======
sc_tme$pb = paste(sc_tme[[pt_col]][, 1], sc_tme[[ct_col]][, 1], sep = "__")
pb = AverageExpression(sc_tme, group.by = "pb", assays = "RNA",
                       layer = "data")$RNA
pb = as.matrix(pb)
pb = pb[rowSums(pb > 0) >= 3, ]            # 去掉几乎不表达的基因
z  = t(scale(t(log1p(pb))))                # 每个基因标准化
z[is.na(z)] = 0
# 584b. 按 "--" 拆分，并把细胞类型名里的 "-" 改回 "_" ============
info = data.table(pb = colnames(z))
info[, c("pt", "ct") := tstrsplit(gsub("__", "--", pb, fixed = TRUE), "--", fixed = TRUE)]
info[, ct := gsub("-", "_", ct)]
head(info)
table(info$ct)          # 应该看到 OS_Osteoblastic、Fibroblast_MSC、T_NK 等原始名字
rm(sc_tme); gc()

# 585. 计算“某类细胞 − 肿瘤细胞”的配对差值中位数 ==============
pair_diff = function(genes, target_ct) {
  g  = intersect(genes, rownames(z))
  sc = colMeans(z[g, , drop = FALSE])
  d  = data.table(info, score = sc)
  w  = dcast(d[ct %in% c(target_ct, ref_ct)], pt ~ ct, value.var = "score")
  w  = na.omit(w)
  median(w[[target_ct]] - w[[ref_ct]])
}

# 586. 按平均表达量把基因分成 20 档，用于抽“表达量匹配”的随机基因
avg_expr = rowMeans(log1p(pb))
bins     = cut(rank(avg_expr), 20, labels = FALSE)
names(bins) = names(avg_expr)
draw_matched = function(genes) {
  g = intersect(genes, names(bins))
  unlist(lapply(g, function(x) sample(names(bins)[bins == bins[x]], 1)))
}

# 587. 对每个比较做 1000 次随机抽样 =========================
tests = data.table(
  tier = c("T1_Transport", "T2_Enzyme", "T3_Glycosylation",
           "T4_STING", "T4_STING", "T4_STING", "T1_Transport"),
  ct   = c("Osteoclast", "Myeloid", "Fibroblast_MSC",
           "Endothelial", "Pericyte", "T_NK", "OS_Chondroblastic"))
set.seed(123)
# 592. 统计每位病人每类细胞的细胞数，只保留 ≥ 20 个的组合 =======
sc_tme = readRDS("data_proc/sc_tme_scored.rds")
cnt = data.table(pt = as.character(sc_tme[[pt_col]][, 1]),
                 ct = as.character(sc_tme$celltype))[, .N, by = .(pt, ct)]
rm(sc_tme); gc()
keep = cnt[N >= 20, paste(pt, ct)]

info = info[paste(pt, ct) %in% keep]
z    = z[, info$pb]
table(info$ct)          # 检查每类细胞剩下的病人数

# 593. 用同样门槛重新做随机基因集对照 =======================
set.seed(123)
res20 = tests[, {
  obs  = pair_diff(tier_sets[[tier]], ct)
  null = replicate(1000, pair_diff(draw_matched(tier_sets[[tier]]), ct))
  .(observed = round(obs, 3),
    null_median = round(median(null), 3),
    p_empirical = (sum(null >= obs) + 1) / 1001)
}, by = .(tier, ct)]
res20[, p_BH := round(p.adjust(p_empirical, "BH"), 3)]
res20
fwrite(res20, "results/scRNA/random_geneset_control_min20.csv")
