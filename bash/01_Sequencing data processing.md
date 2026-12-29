```shell
#!/bin/bash
#PBS -N import
#PBS -l nodes=1:ppn=48
#PBS -q workq
#PBS -e import.e
#PBS -o import.o
source /public2/yz25/miniforge3/etc/profile.d/conda.sh
conda activate qiime2

qiime tools import \
    --type 'SampleData[PairedEndSequencesWithQuality]' \
    --input-path /public4/yz25/zhili/baimaike/data/work/script/manifest \
    --output-path /public4/yz25/zhili/baimaike/data/work/result/lung.qza \
    --input-format PairedEndFastqManifestPhred33V2


#!/bin/bash
#PBS -N cutadapt
#PBS -l nodes=1:ppn=48
#PBS -q workq
#PBS -e cut.e
#PBS -o cut.o


source /public2/yz25/miniforge3/etc/profile.d/conda.sh
conda activate qiime2

qiime cutadapt trim-paired \
	--i-demultiplexed-sequences /public4/yz25/zhili/baimaike/data/work/result/lung.qza \
	--p-front-f GTGCCAGCMGCCGCGGTAA \
	--p-front-r GGACTACHVGGGTWTCTAAT \
	--o-trimmed-sequences /public4/yz25/zhili/baimaike/data/work/result/lung_clean.qza

#!/bin/bash
#PBS -N dada2
#PBS -l nodes=1:ppn=48
#PBS -q workq
#PBS -e dada2.e
#PBS -o dada2.o
source /public2/yz25/miniforge3/etc/profile.d/conda.sh
conda activate qiime2

qiime dada2 denoise-paired \
	--i-demultiplexed-seqs /public4/yz25/zhili/baimaike/data/work/result/lung_clean.qza \
	--p-trim-left-f 0 \
	--p-trim-left-r 0 \
	--p-trunc-len-f 0 \
	--p-trunc-len-r 0 \
	--o-table /public4/yz25/zhili/baimaike/data/work/result/lung.table.qza \
	--o-representative-sequences /public4/yz25/zhili/baimaike/data/work/result/lung.rep-seqs.qza \
	--o-denoising-stats /public4/yz25/zhili/baimaike/data/work/result/lung.denoising-stats.qza

#!/bin/bash
#PBS -N tax
#PBS -l nodes=1:ppn=48
#PBS -q workq
#PBS -e tax.e
#PBS -o tax.o

source /public2/yz25/miniforge3/etc/profile.d/conda.sh
conda activate qiime2

qiime feature-classifier classify-sklearn \
	--i-classifier /publicgp/yz25/16s/CAP_BAL/silva-138-99-nb-weighted-classifier.qza \
	--i-reads /public4/yz25/zhili/baimaike/data/work/result/lung.rep-seqs.qza \
	--o-classification /public4/yz25/zhili/baimaike/data/work/result/lung.taxonomy.qza
```

