

## clean data using kneaddata
kneaddata   -i $input/${sample}.fastq.gz \
	-o $output/${sample} \
	-db $hg38dir \
	--cat-final-output \
	--output-prefix ${sample} \
	-t 8 --run-fastqc-start --run-fastqc-end \
	--trimmomatic $trimmomaticDir



