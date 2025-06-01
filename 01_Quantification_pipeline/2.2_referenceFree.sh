
## 1. assemble contigs using SOAPdenovo
SOAPdenovo-127mer all -s ${inputContig} \
	-K 73 \
	-o ${output} \
	-p 8 -D 1 -M 3 -L 145 -F -u

## 2. binning 
metaWRAP binning  -a $input/${sample}_contigs.fa \
	-o $output/$sample/ \ 
	-t 8 --metabat2  \
	$input/${sample}_1.fastq.gz  $input/${sample}_2.fastq.gz

## 3. checkM
checkm lineage_wf $input/${bin}.fa \
	${output} \
	-t 8 -x fa \
	--tab_table -f  ${outfileNameFormate} 

## 4. drep
dRep dereplicate ${output} \
	-g  $input/${bins}.fa \ 
	-sa 0.99 -p 8  -comp 50 -con 10 \
	--genomeInfo ${checkMRes}

## 5.1 annotation using gtdb
gtdbtk classify_wf --cpus 1 \
	--extension fa \
	--genome_dir ${inputBins} \
	--out_dir $outputdir --skip_ani_screen

## 5.2 annotation using fastANI
fastANI --minFrag 0 \
	--ql ${inputBinsList} \
	--rl ${NCBIDatabaseList} \
	-o ${output}

## 6.1 Ditasic index
kallisto index -i $index  $input/*  --make-unique

## 6.2.1 Ditasic mapping
cd $output
ditasic_mapping.py -i $index -l 100 $inputpath/path.txt ${sample}.fastq.gz

## 6.2.2 Ditasic matrix parallel
cd $output
ditasic_matrix.py  -i $index -l 100 $inputpath/path.txt

## 6.3 Ditasic abund
ditasic  -r $inputpath/path.txt \
	-a $output/similarity_matrix.npy \
	-x $output/${sample}_mapped_counts.npy \
	-n $output/${sample}_total.npy \
	-o $output/${sample}_abund.txt



