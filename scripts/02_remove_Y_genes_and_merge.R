# 02_remove_Y_genes_and_merge.R
# Purpose: Y-linked gene removal and merge
# Source: 2nd test(1).R; original lines 114–233; adapted lines 118–237.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

library(EnsDb.Hsapiens.v86)
# 加载 EnsDb.Hsapiens.v86
# 这个数据库提供 human genome annotation，
# 后面用它获取 Y chromosome 上的 gene names。
y.info <- genes(
  EnsDb.Hsapiens.v86,
  filter = SeqNameFilter("Y"),
  return.type = "DataFrame"
)

y.genes <- unique(y.info$gene_name)

y.genes <- y.genes[ #不是 NA 的 gene name 和 不是空字符串的 gene name
  !is.na(y.genes) &
    y.genes != ""
]

length(y.genes)
sort(y.genes) #把名字按字母排序打印出来

# rownames(obj[["RNA"]])：
# 当前 Seurat object RNA assay 中实际存在的 genes
#
# intersect(..., y.genes)：
# 找出既存在于当前数据中、又属于 Y chromosome 的 genes
y.present.list <- lapply(
  obj.list,
  function(obj) {
    intersect(
      rownames(obj[["RNA"]]), #拿出 Seurat object 里的 RNA assay，看 RNA assay 里面有哪些 gene
      y.genes
    )
  }
)

for (i in seq_along(obj.list)) {# 有几个苏拉对象，就返回1-n，从1循环一直执行n循环
  
  obj <- obj.list[[i]] #取第一个obj
  
  # 取 RNA counts
  rna.counts <- GetAssayData(#把这个样本 RNA assay 的 raw counts matrix 拿出来
    obj,
    assay = "RNA",
    slot = "counts"
  )
  
  # 当前样本真正存在的 Y genes
  y.present <- intersect(
    rownames(rna.counts), #rna.counts就是我们的细胞基因矩阵
    y.genes
  )
  
  message(
    names(obj.list)[i],
    ": removing ",
    length(y.present),
    " Y chromosome genes"
  )
  
  print(sort(y.present))
  
  # 删除 Y genes
  rna.counts <- rna.counts[
    !rownames(rna.counts) %in% y.present, #每一个 gene，是不是属于 Y gene？不是的留下来计入最终表
    ,
    drop = FALSE #防止当矩阵只剩一行/一列的时候，R 自作聪明把 matrix 降维成 vector
  ]
  
  # 用过滤后的 counts 重建 RNA assay
  #把 obj 原来的 RNA assay 替换成这个新的 RNA assay
  obj[["RNA"]] <- CreateAssayObject(#用已经删除 Y gene 的 rna.counts，创建一个新的 RNA assay
    counts = rna.counts
  )
  #我们从objlist拉出来的临时量称为obj但是与原来list内的真正obj相互独立，所以要把他放回去
  obj.list[[i]] <- obj
}

#再检查
#删除之前，每个样本原来有多少个 Y genes？
sapply(y.present.list, length)
#删除之后，还有没有 Y genes 残留？
sapply(
  obj.list,
  function(obj) {
    length(
      intersect(
        rownames(obj[["RNA"]]),
        y.genes
      )
    )
  }
)
#每个样本还剩多少 cells？
sapply(obj.list, ncol)
#六个样本总共有多少 cells？
sum(sapply(obj.list, ncol))
#看看 RNA assay 是什么类型
class(obj.list[[1]][["RNA"]])

# 所有样本的 cells 全部在一个 Seurat object 里
obj.all <- merge(
  x = obj.list[[1]],
  y = obj.list[2:6],
  # 给每个细胞 barcode 前面加上样本名，
  # 避免不同样本中出现相同 barcode 后混淆
  # 例如：
  # AAAC... 可能变成 S03_AAAC...
  add.cell.ids = names(obj.list),
  project = "Tonsil_CITEseq"
)

#融合后检查
# 1. 总细胞数
ncol(obj.all)
# 2. 每个样本细胞数
table(obj.all$sample)
# 3. assay 是否都还在
Assays(obj.all)


