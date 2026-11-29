# 06_Bcell_subtype_marker_review.R
# Purpose: B-cell subtype marker inspection
# Source: 2nd test(1).R; original lines 947–1059; adapted lines 951–1063.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

### B细胞注释
b_clusters <- c(
  "0","2","7","9","15","16","19","23","29","31",
  "35","38","39","42","55","57","61","66","76"
)

DefaultAssay(obj.all) <- "ADT"
Idents(obj.all) <- "seurat_clusters"

b_adt_markers <- c(
  "Hu.CD19",
  "Hu.IgD",
  "Hu.CD27",
  "Hu.CD38-HIT2"
)

DotPlot(
  obj.all,
  features = b_adt_markers,
  idents = b_clusters,
  group.by = "seurat_clusters",
  dot.scale = 8
) +
  RotatedAxis()
DefaultAssay(obj.all) <- "RNA"
Idents(obj.all) <- "seurat_clusters"

author_B_markers <- c(
  # naive-related
  "IGHD",
  "IGHM",
  "FCER2",
  
  # memory / activated-related
  "BHLHE40",
  "TNFRSF13B",
  "FCRL4",
  "FCRL5",
  
  # GC / proliferation-related
  "SERPINA9",
  "AICDA",
  "MKI67",
  
  # plasmablast / plasma-related
  "PRDM1",
  "JCHAIN"
)

DotPlot(
  obj.all,
  features = author_B_markers,
  idents = b_clusters,
  group.by = "seurat_clusters",
  dot.scale = 8
) +
  RotatedAxis()
# 亚群42/61的细致确认
DefaultAssay(obj.all) <- "RNA"

DotPlot(
  obj.all,
  features = c(
    # GC
    "BCL6",
    "RGS13",
    "MEF2B",
    "AICDA",
    "SERPINA9",
    
    # PB
    "PRDM1",
    "JCHAIN",
    "MZB1",
    "XBP1",
    "SDC1",
    
    # Memory
    "TNFRSF13B",
    "FCRL4",
    "FCRL5"
  ),
  idents = c(
    "42", "61",
    
    # controls
    "19",   # Memory
    "55",   # GC
    "38"    # PB
  ),
  dot.scale = 8
) +
  RotatedAxis()
#42 BCL6明显，RGS13有，SERPINA9 有一点 
#Memory 那套 TNFRSF13B/FCRL4/FCRL5 基本没有
#PB 那套 PRDM1/JCHAIN/MZB1/XBP1/SDC1 也基本没有
# 更像是 B_GC

# Cluster 61：非常像 GC → PB transitional
##GC一侧：BCL6 有，RGS13 非常强，MEF2B 非常强，SERPINA9 很强
##PB一侧：PRDM1 有，JCHAIN 有，MZB1 有，XBP1 有
##与38 PB reference相比，而 61 没有那么完整，尤其 SDC1 基本没有；反而 GC marker 比 38 强得多。



## 最终B细胞亚群细分
B_Naive <- c(0, 2, 9, 29, 31, 35, 76)
B_Mem <- c(7, 16, 19)
B_GC <- c(15, 23, 39, 42, 55, 57, 61)
B_PB <- c(38, 66)



