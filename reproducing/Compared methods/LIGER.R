library(rliger)
library(Seurat)
library(SeuratWrappers)

batch_info<-read.delim("/home/jhpeng/pjh/Compare/hum_immune/Raw/meta_data.csv",header=TRUE)
data<-read.delim("/home/jhpeng/pjh/Compare/hum_immune/Raw/data.csv",header=TRUE)

t1 = Sys.time()

row.names(data)<-batch_info$barcodes
row.names(batch_info)<-batch_info$barcodes

test_data=CreateSeuratObject(counts=t(data),meta.data=batch_info)

test_data <- ScaleData(test_data, split.by = "dataset", do.center = FALSE)
test_data <- RunOptimizeALS(test_data, k = 20, lambda = 5, split.by = "dataset")
test_data2 <- RunQuantileNorm(test_data, split.by = "dataset")

d=test_data2@reductions[["iNMF"]]@cell.embeddings
m=test_data2@meta.data

t2 = Sys.time()

t=as.numeric(difftime(t2,t1,units='secs'))

print(t)

write.table(data.matrix(d), file = "/home/jhpeng/pjh/Compare/hum_immune/LIGER/LIGER.csv", sep = "\t", quote = F)
write.table(m, file = "/home/jhpeng/pjh/Compare/hum_immune/LIGER/meta_data_liger.csv", sep = "\t", quote = F)

