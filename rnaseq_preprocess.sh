conda install -c bioconda sra-tools=3.2.0 #安装SRA Toolkit
prefetch SRR....#从NCBI SRA数据库获取RNA-seq文件
fasterq-dump --split-files SRR....#讲SRA转换为FASTQ文件
gzip SRR....#对得到的FASTQ文件进行压缩
conda install -c bioconda fastq#安装fastq为质量控制做准备
fastp \
-i SRR...._1.fastq.gz \          # 双端测序的 R1 文件
-I SRR...._2.fastq.gz \          # R2 文件
-o SRR...._1.clean.fastq.gz \    # 输出过滤后的 R1
-O SRR...._2.clean.fastq.gz \    # 输出过滤后的 R2
--detect_adapter_for_pe \            # 自动检测双端接头序列（fastp默认行为，可省略）
--trim_poly_g \                      # 去除测序常见的 polyG 尾巴（如 NextSeq 平台）
--qualified_quality_phred 20 \       # 质量阈值 Q20，低于此值的碱基会被视为不合格
--length_required 30 \               # 最短保留长度，过滤后短于 30bp 的 reads 会被丢弃
-h SRR...._fastp.html            # 输出 HTML 格式的质量报告
# 3.0 创建工作目录
mkdir -p ~/Supplemental_files/reference
mkdir -p ~/Supplemental_files/annotation
cd ~/Supplemental_files/reference

# 下载基因组 FASTA
wget https://ftp.ensembl.org/pub/release-110/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
gunzip Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
# 解压后得到：Homo_sapiens.GRCh38.dna.primary_assembly.fa

# 下载基因注释 GTF（推荐使用 GENCODE，更通用）
cd ~/Supplemental_files/annotation
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.annotation.gtf.gz
gunzip gencode.v38.annotation.gtf.gz
# 若仍想用 Ensembl GTF（不推荐改名成 gencode）：
# wget https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.gtf.gz
# gunzip Homo_sapiens.GRCh38.110.gtf.gz
# 保留原名即可

# 下载 RepeatMasker 的 Alu 重复区域（用于后续过滤）
wget http://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz
gunzip rmsk.txt.gz
# 提取 Alu 序列并排序（列6=chr,7=start,8=end,12=repName）
# 注意：先查看文件头确认列顺序，下面的 awk 基于 UCSC 标准格式
awk '$12 ~ /Alu/ {print $6"\t"$7"\t"$8"\t"$12}' rmsk.txt | sort -k1,1 -k2,2n > hg38_Alu.sorted.bed
# 可选：删除原始大文件节约空间
rm rmsk.txt

#  下载 NCBI 基因信息（可选，用于功能注释）
wget https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz
wget https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_info.gz
gunzip gene2go.gz gene_info.gz
# 提取人类（物种ID 9606）数据
awk -F"\t" '$1==9606' gene2go > gene2go_human.txt
awk -F"\t" '$1==9606' gene_info > Homo_sapiens.gene_info

# 确保 hisat2 已安装（可用 conda install -c bioconda hisat2）
#  进入参考基因组目录
cd ~/Supplemental_files/reference

# 构建索引（输入是刚解压的 .fa 文件）
hisat2-build Homo_sapiens.GRCh38.dna.primary_assembly.fa genome_index
# 生成一系列文件：genome_index.1.ht2, genome_index.2.ht2, ..

# 双端比对（使用4个CPU核心）
# 注意：-x 指定索引前缀（之前 hisat2-build 生成的 genome_index）
#      -1 -2 指定双端清洁 FASTQ
#      -S 输出 SAM 文件
hisat2 -p 4 \
    -x ~/Supplemental_files/reference/genome_index \
    -1 SRR.._1.clean.fastq.gz \
    -2 SRR.._2.clean.fastq.gz \
    -S SRR...sam


# ============================================
# BAM 文件处理（SAM → 排序 BAM → 索引）
# ============================================

# 安装 samtools
conda install -c bioconda samtools

#  SAM 转 BAM 并排序（-@ 4 使用4线程）
samtools sort -@ 4 -o SRR...sorted.bam SRR...sam

# 构建 BAM 索引（生成 .bai 文件）
samtools index SRR...sorted.bam

# （可选）删除中间 SAM 文件节省空间
rm SRR...sam SRR37043570.sam

# ============================================
# PCR 重复标记（使用 Picard）
# ============================================

# 安装 Picard
conda install -c bioconda picard

# 标记重复并生成去重 BAM
#     I= 输入排序后的 BAM
#     O= 输出去重后的 BAM
#     M= 重复统计文件
#     CREATE_INDEX=true 自动建立索引
picard MarkDuplicates \
    I=SRR...sorted.bam \
    O=SRR...dedup.bam \
    M=dedup_metrics_SRR...txt \
    CREATE_INDEX=true

picard MarkDuplicates \
    I=SRR...sorted.bam \
    O=SRR...dedup.bam \
    M=dedup_metrics_SRR...txt \
    CREATE_INDEX=true

# 此时生成 SRR...dedup.bam + .bai 以及对应的统计文件

# ============================================
# RNA-seq 特定处理：SplitNCigarReads (GATK4)
# ============================================

# 安装 GATK4
conda install -c bioconda gatk4

# 准备参考基因组索引（如果之前未做）
cd ~/Supplemental_files/reference

# 建立 .fai 索引（samtools faidx）
samtools faidx Homo_sapiens.GRCh38.dna.primary_assembly.fa

# 建立序列字典（.dict）
gatk CreateSequenceDictionary -R Homo_sapiens.GRCh38.dna.primary_assembly.fa

# 返回工作目录（假设你之前在处理 BAM 的目录）
cd -

# 执行 SplitNCigarReads
# 作用：将 BAM 中跨越剪接位点的 reads（含 N 的 CIGAR）切割成单独的比对块
#      这是 RNA 编辑检测前的重要步骤，避免剪接区域错误识别为编辑事件
gatk SplitNCigarReads \
    -R ~/Supplemental_files/reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa \
    -I SRR...dedup.bam \
    -O SRR...final.bam

gatk SplitNCigarReads \
    -R ~/Supplemental_files/reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa \
    -I SRR...dedup.bam \
    -O SRR...final.bam

# 对最终 BAM 建立索引
samtools index SRR...final.bam
samtools index SRR...final.bam

# 最终得到的文件：
# SRR...final.bam 及 .bai
# SRR...final.bam 及 .bai
# 这些 BAM 可直接用于 REDItools3 / RED-ML / rnaEditr 分析