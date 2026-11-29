library(Seurat)


batch_info<-read.delim("/home/jhpeng/pjh/Compare/hum_immune/Raw/meta_data.csv",header=TRUE)
data<-read.delim("/home/jhpeng/pjh/Compare/hum_immune/Raw/data.csv",header=TRUE)

t1 = Sys.time()

row.names(data)<-batch_info$barcodes
row.names(batch_info)<-batch_info$barcodes

test_data=CreateSeuratObject(counts=t(data),meta.data=batch_info)

test_data.list <- SplitObject(test_data, split.by = "dataset")

immune.anchors <- FindIntegrationAnchors(object.list = test_data.list, dims=1:20)

immune.combined <- IntegrateData(anchorset = immune.anchors, dims=1:20)

DefaultAssay(immune.combined) <- "integrated"

d=immune.combined@assays[["integrated"]]@data
m=immune.combined@meta.data

t2 = Sys.time()

t=as.numeric(difftime(t2,t1,units='secs'))

print(t)

write.table(t(data.matrix(d)), file = "/home/jhpeng/pjh/Compare/hum_immune/Seurat/Seurat.csv", sep = "\t", quote = F)
write.table(m, file = "/home/jhpeng/pjh/Compare/hum_immune/Seurat/meta_data_seurat.csv", sep = "\t", quote = F)