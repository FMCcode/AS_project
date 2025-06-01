
## 1. MOTU
motus profile -f $input/${sample}_1.fastq.gz -r $input/${sample}_2.fastq.gz \
	-t 8  -g 2 -c \
	-o $output/${sample}.motu.count \
	-n $sample
	
## 2. Metaphlan4
metaphlan $input/${sample}_1.fastq.gz,$input/${sample}_2.fastq.gz \ 
	--bowtie2db ${metaphlanDB} \
	--index ${metaphlanVersion} \
	--bowtie2out $output/${sample}.metaphlan4.bowtieout \
	--input_type fastq \
	-o $output/${sample}.metaphlan4.count
