library(batchelor)

batch_info<-read.delim("/mnt/disk2/ARCHIVE/jhpeng/pjh/Compare/multiomics/fastMNN/meta_data_MNN-based.csv",header=TRUE)
data<-read.delim("/mnt/disk2/ARCHIVE/jhpeng/pjh/Compare/multiomics/fastMNN/data_MNN-based.csv",header=TRUE)

t1 = Sys.time()

#mnncount <- fastMNN(data.matrix(t(data)),batch=batch_info$Batch)
mnncount <- fastMNN(data.matrix(t(data)),batch=batch_info$dataset)
#mnncount <- fastMNN(data.matrix(t(data)),batch=batch_info$Method)

corrected_data=reducedDim(mnncount, "corrected")


t2 = Sys.time()

t=as.numeric(difftime(t2,t1,units='secs'))

print(t)

write.table(corrected_data, file = "/mnt/disk2/ARCHIVE/jhpeng/pjh/Compare/multiomics/fastMNN/fastMNN_MNN-correct.csv", sep = "\t", quote = F)