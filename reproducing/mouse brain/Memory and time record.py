import psutil
import os
import time

#sample_size = ['10k','50k','100k','200k','500k']
sample_size = ['1M']
method_name = ['harmony','bbknn','scanorama','scvi']
#method_name = ['ComBat','fastMNN','LIGER','Seurat_v3']
path = '/mnt/5468c/jjpeng/yg/batch_effect/'
#path = '/mnt/5468c/jjpeng/yg/scVSGAN/'

for method in method_name:
    for size in sample_size:
        script_path = path+'Python/test_'+method+'.py'
        output = path+'Python/pythonHVGsMT/'+method+'_HVGs_'+size+'.log'
        command = 'nohup python '+script_path+' > '+output+' 2>&1 & echo $!'
        print(command)
        
        pid = int(os.popen(command).read())
        print(pid)
        print(method+'_'+size)
        proc = psutil.Process(pid)
        m_max = proc.memory_info().rss/1024/1024/1024
        print(m_max)
        while proc.is_running():
            if m_max < proc.memory_info().rss/1024/1024/1024:
                m_max = proc.memory_info().rss/1024/1024/1024
                print(m_max)
            time.sleep(2)
        
        