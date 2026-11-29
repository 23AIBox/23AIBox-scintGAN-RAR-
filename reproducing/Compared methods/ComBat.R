library(sva)

batch_info<-read.delim("/home/jhpeng/pjh/Compare/hum_immune/Raw/meta_data.csv",header=TRUE)
data<-read.delim("/home/jhpeng/pjh/Compare/hum_immune/Raw/data.csv",header=TRUE)

t1 = Sys.time()
#combat_edata <- ComBat(dat = t(data), batch = batch_info$Batch)
combat_edata <- ComBat(dat = t(data), batch = batch_info$dataset)
#combat_edata <- ComBat(dat = t(data), batch = batch_info$Method)
t2 = Sys.time()

t=as.numeric(difftime(t2,t1,units='secs'))

print(t)

write.table(t(combat_edata), file = "/home/jhpeng/pjh/Compare/hum_immune/ComBat/ComBat.csv", sep = "\t", quote = F)