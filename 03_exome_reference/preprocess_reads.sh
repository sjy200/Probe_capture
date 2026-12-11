#!/bin/bash


# A script to preprocess transcriptomes of non-model organisms from Short Read Archive

# Simply run with command:
# nohup preprocess_reads.sh PE_List.txt SE_List.txt Local_Folder &

# PE_List.txt contains paired-end SRR accessions to be downloaded from NCBI SRA databse, for example:
#	ERR1437553	Proasellus_ebrensis
#	SRR3089132	Halocaridina_rubra
#	SRR3089133	Halocaridina_rubra
# SE_List.txt contains single-end SRR accessions to be downloaded from NCBI SRA databse, for example:
#	SRR3608368	Fenneropenaeus_merguiensis
#	SRR3615406	Fenneropenaeus_merguiensis
# Local_Folder contains *.fastq.gz supplied by user, for example: 
#	ABC.fastq.gz
#	DEF_1.fastq.gz
#	DEF_2.fastq.gz  
#	......

# Folder of codes files and tools: 
TRIMMOMATIC="$(realpath -m -- "${TRIMMOMATIC_DIR:-tools/trimmomatic-0.39-2}")"
ADAPTER="$(realpath -m -- "${TRIMMOMATIC_ADAPTER:-adapters/BGIseq-PE.fa}")"
KRAKENDB="$(realpath -m -- "${KRAKEN2_DB:-kraken2_db}")"
# Other parameters
dump_THREADS=5;	#specify the threads for parallel-fastq-dump, default = 5
THREADS=64	#specify the threads for fastqc, Trimmomatic and Kraken, default = 12
MEMORY=100G;	#specify the maximum memory allocation pool for a Java Virtual Machine (JVM), default = 24G


# ****************Sort local *.fastq.gz files**************************
ls $3 | grep "gz" | sed -e "s/.fq.gz//" -e "s/.fastq.gz//" -e "s/_1//" -e "s/_2//" | sort > local_fastq.txt
cat local_fastq.txt | uniq -d >> $1
cat local_fastq.txt | uniq -u >> $2
cat local_fastq.txt | uniq | while read i; do 
	mkdir $i; 
	mv $3/$i* $i; 
	rename "s/fq/fastq/" $i/$i*;
	echo "Written 1000000 spots for $i" > $i/$i.download.log; 
done
rm local_fastq.txt



# ****************Download raw reads from SRA and process the data for PE**************************
# To download the raw sequence file, SRA Toolkit must be installed, 
# which could be downloaded from https://www.ncbi.nlm.nih.gov/sra/docs/toolkitsoft/. 
# And add SRA toolkit and parallel-fastq-dump into your $PATH. 

# Note: Downloading with "fastq-dump" is slow, it is recommended to use "parallel-fastq-dump" to download the target sra file. 
# Parallel-fastq-dump could be downloaded from https://github.com/rvalieris/parallel-fastq-dump/. 
# Parallel-fastq-dump speeds up the process by dividing the work into multiple threads.

sed -i '/^\s*$/d' $1;
cut -f 1 $1 | while read i; do 
	echo "Downloading $i with parallel-fastq-dump ......";
	# Check whether raw sequence files exists
	if [ -f $i/$i"_1.fastq.gz" -a -f $i/$i"_2.fastq.gz" ] && [ -f $i/$i.download.log ]; then
		echo " $i raw sequence files exist, skipping......";
	else
		#Download .sra file and convert it to .fastq file with parallel-fastq-dump
		parallel-fastq-dump --sra-id $i --threads $dump_THREADS \
		    --defline-seq '@$ac.$sn/$ri' --split-3 --gzip &> $i.download.log;
#		$SRAtoolkit/fastq-dump --defline-seq '@$ac.$sn/$ri' --split-3 --gzip $i &> $i.download.log;
# The --split-3 option separates paired-end mates and unpaired reads into three files.
# The --defline-seq option defines FASTQ sequence identifiers.
# In @$ac.$sn/$ri, ac is the SRA accession, sn the spot name and ri the read number.
# Redirect the command output to the download log.
		mkdir -p $i;
		mv $i*.fastq.gz $i;
		mv $i.download.log $i;
		echo " $i has been successfully downloaded."; 
	fi

	# enter new folder
	cd $i;

	# Check whether raw sequence files are completely downloaded.
	if grep -q -P "Written \d+ spots for $i" $i.download.log; then
		echo "Checking $i raw sequence quality with FastQC ......";
		# Check whether FastQC analysis has been done for raw sequences
		if [ -f $i"_FastQC_raw"/$i.fastqc.log ] && grep \
		-q -P "Analysis complete for $i" $i"_FastQC_raw"/$i.fastqc.log; then 
			echo " FastQC analysis has been completed for $i, skipping......";
		else
			# Check sequence quality of raw data with FastQC.
			mkdir -p $i"_FastQC_raw";
			for file in $i*.fastq.gz; do 
				fastqc -t $THREADS $file &>> $i.fastqc.log;
				mv $i*fastqc* $i"_FastQC_raw";
				if grep -q -P "Analysis complete for $file" $i"_FastQC_raw"/$i.fastqc.log; then
					echo " FastQC analysis is successfully completed for $file."; 
				else 
					echo " Error: FastQC error occurs on $file. "
					echo "        Please find error message in $i.fastqc.log.";
					break 2;
				fi
			done
		fi
		
		# Check whether Trimmomatic analysis has been done
		echo "Trimming adapters with Trimmomatic ......";
		if [ -f $i"_Trimmomatic"/$i.trimmomatic.log ] && grep \
		-q -P "TrimmomaticPE: Completed successfully" $i"_Trimmomatic"/$i.trimmomatic.log; then
			echo " Trimming for $i has been done, skipping......";
		else
			# Trim .fastq file with Trimmomatic
			java -Xmx$MEMORY -jar $TRIMMOMATIC/trimmomatic.jar PE -threads $THREADS -phred33 \
			    $i"_1.fastq.gz" $i"_2.fastq.gz" $i"_trimmomatic_1.fastq.gz" $i"_trimmomatic_unpaired_1.fastq.gz" \
			    $i"_trimmomatic_2.fastq.gz" $i"_trimmomatic_unpaired_2.fastq.gz" \
			    ILLUMINACLIP:$ADAPTER:2:20:6 \
			    LEADING:5 TRAILING:5 SLIDINGWINDOW:4:20 MINLEN:50 &> $i.trimmomatic.log;
			mkdir -p $i"_Trimmomatic";
			mv $i*"trimmomatic"* $i"_Trimmomatic";
			if grep -q -P "TrimmomaticPE: Completed successfully" $i"_Trimmomatic"/$i.trimmomatic.log; then
				echo " Trimming for $i is completed.";
			else
				echo " Error: Trimming for $i is unsuccessful! "
				echo "        Please find error message in $i"_Trimmomatic"/$i.trimmomatic.log.";
				break;
			fi
		fi
		
		# Check whether Kraken filtering has been done.
		echo "Filtering contaminants with Kraken ......";
		if [ -f $i"_Kraken_raw"/$i.kraken.log ] && grep -q -v -i "error" $i"_Kraken_raw"/$i.kraken.log; then
			echo " Kraken filtering for $i has been done, skipping......";
		else
			# Identify contamination and filter contanminants with Kraken
			for file in $i"_Trimmomatic"/$i"_trimmomatic_1.fastq.gz" $i"_Trimmomatic"/$i"_trimmomatic_2.fastq.gz"; do 
				kraken2 --db $KRAKENDB --threads $THREADS \
				    --gzip-compressed --output $i"_kraken.out" $file \
				    --classified-out $(basename $file .fastq.gz)"_kraken".classified.fastq \
				    --unclassified-out $(basename $file .fastq.gz)"_kraken".unclassified.fastq &>> $i.kraken.log;
				#kraken-report --db $KRAKENDB $i"_kraken.out" >$i"_kraken".report ;
			done
			for file in $i"_trimmomatic_"*"_kraken."*.fastq; do 
				gzip $file;
			done
			mkdir -p $i"_Kraken_raw"; 
			mv $i*"_kraken"*.* $i"_Kraken_raw";
			mv $i.kraken.log $i"_Kraken_raw";
			if grep -q -v -i "error" $i"_Kraken_raw"/$i.kraken.log; then
				echo " Kraken filtering for $i is completed.";
			else
				echo " Error: Kraken filtering for $i is unsuccessful! "
				echo "        Please find error message in $i"_Kraken_raw"/$i.kraken.log."; 
				break;
			fi
		fi
		
		# match up paired-end reads after Kraken filtering and make links to *_trimmomatic_kraken_paired_*.fastq.gz.
		echo "Matching up paired-end reads of $i with pairfq ......";
		if [ -f $i"_processed_1.fastq.gz" ] && [ -f $i"_processed_2.fastq.gz" ]; then
			echo " Matching up paired-end reads of $i is finished, and the link files exist, skipping......";
		else
			# Match up paired-end reads with pairfq
			pairfq makepairs --stats --compress gzip \
			    -f $i"_Kraken_raw"/$i"_trimmomatic_1_kraken.unclassified.fastq.gz" \
			    -r $i"_Kraken_raw"/$i"_trimmomatic_2_kraken.unclassified.fastq.gz" \
			    -fp $i"_trimmomatic_kraken_paired_1.fastq.gz" \
			    -fs $i"_trimmomatic_kraken_unpaired_1.fastq.gz" \
			    -rp $i"_trimmomatic_kraken_paired_2.fastq.gz" \
			    -rs $i"_trimmomatic_kraken_unpaired_2.fastq.gz"  &> $i.pairfq.log;
			mkdir -p $i"_Pairfq_pair";
			mv $i*"trimmomatic"* $i"_Pairfq_pair";
			mv *pairfq.log $i"_Pairfq_pair";
			echo " Done"
			# make links to *_trimmomatic_kraken_paired_*.fastq.gz
			echo " making links to paired fastq file ......";
			ln -s $i"_Pairfq_pair"/$i"_trimmomatic_kraken_paired_1.fastq.gz" $i"_processed_1.fastq.gz";
			ln -s $i"_Pairfq_pair"/$i"_trimmomatic_kraken_paired_2.fastq.gz" $i"_processed_2.fastq.gz";
		fi
		
		# Check whether FastQC analysis has been done for processed reads
		echo "Checking the sequence quality of $i trimmed by Trimmomatic and Kraken with FastQC ......";
		if [ -f $i"_FastQC_processed"/$i.fastqc.log ] && grep \
		-q -P "Analysis complete for" $i"_FastQC_processed"/$i.fastqc.log; then 
			echo " FastQC analysis has been completed for $i trimmed by Trimmomatic and Kraken, skipping......";
		else
			# Check sequence quality of processed reads with FastQC
			mkdir -p $i"_FastQC_processed";
			for file in $i"_processed_"*.fastq.gz; do 
				fastqc -t $THREADS $file &>> $i.fastqc.log;
				mv $i*fastqc* $i"_FastQC_processed";
				if grep -q -P "Analysis complete for "$file $i"_FastQC_processed"/$i.fastqc.log; then
					echo " FastQC analysis is successfully completed for $file."; 
				else 
					echo " Error: FastQC error occurs on $file. "
					echo "        Please find error message in $i.fastqc.log.";
					break 2;
				fi
			done
		fi
	else 
		echo "Error: $i can not be downloaded from SRA. "
		echo "       Please find error message in $i.download.log.";
	fi

	# enter parent folder
	cd ../
	echo
done
echo "Done for PE";
echo


# ****************Download raw reads from SRA and preprocess the data for SE**************************
sed -i '/^\s*$/d' $2;
cut -f 1 $2 | while read i; do 
	echo "Downloading $i with parallel-fastq-dump ......";
	# Check whether raw sequence files exists
	if [ -f $i/$i.fastq.gz ] && [ -f $i/$i.download.log ]; then
		echo " $i raw sequence files exist, skipping ......";
	else
		parallel-fastq-dump --sra-id $i --threads $dump_THREADS \
		    --defline-seq '@$ac.$sn/$ri' --split-3 --gzip &> $i.download.log;
		mkdir -p $i;
		mv $i.fastq.gz $i;
		mv $i.download.log $i;
		echo " $i has been successfully downloaded.";
	fi

	# enter new folder
	cd $i;

	# Check whether raw sequence files are completely downloaded.
	if grep -q -P "Written \d+ spots for $i" $i.download.log; then
		# Check whether FastQC analysis has been done for raw sequences
		echo "Check raw sequence quality with FastQC ......";
		if [ -f $i"_FastQC_raw"/$i.fastqc.log ] && \
		grep -q -P "Analysis complete for $i" $i"_FastQC_raw"/$i.fastqc.log; then 
			echo " FastQC analysis has been completed for $i, skipping......";
		else
			# Check sequence quality of raw data with FastQC.
			mkdir -p $i"_FastQC_raw";
			for file in $i.fastq.gz; do 
				fastqc -t $THREADS $file &>> $i.fastqc.log;
				mv $i*fastqc* $i"_FastQC_raw";
				if grep -q -P "Analysis complete for $file" $i"_FastQC_raw"/$i.fastqc.log; then
					echo " FastQC analysis is successfully completed for $file."; 
				else 
					echo " Error: FastQC error occurs on $file. "
					echo "        Please find error message in $i.fastqc.log.";
					break 2;
				fi
			done
		fi
		
		# Check whether Trimmomatic analysis has been done
		echo "Trimming adapters with Trimmomatic ......";
		if [ -f $i"_Trimmomatic"/$i.trimmomatic.log ] && grep \
		-q -P "TrimmomaticSE: Completed successfully" $i"_Trimmomatic"/$i.trimmomatic.log; then
			echo " Trimming for $i has been done, skipping......";
		else
			# Trim .fastq file with Trimmomatic
			java -Xmx$MEMORY -jar $TRIMMOMATIC/trimmomatic.jar SE -threads $THREADS \
			    -phred33 $i.fastq.gz $i"_trimmomatic.fastq.gz"  \
			    ILLUMINACLIP:$ADAPTER:2:20:6 LEADING:5 TRAILING:5 \
			    SLIDINGWINDOW:4:20 MINLEN:50 &> $i.trimmomatic.log; 
			mkdir -p $i"_Trimmomatic";
			mv $i*"trimmomatic"* $i"_Trimmomatic";
			if grep -q -P "TrimmomaticSE: Completed successfully" $i"_Trimmomatic"/$i.trimmomatic.log; then
				echo " Trimming for $i is completed.";
			else
				echo " Error: Trimming for $i is unsuccessful! "
				echo "        Please find error message in $i"_Trimmomatic"/$i.trimmomatic.log.";
				break;
			fi
		fi
		
		# Check whether Kraken filtering has been done.
		echo "Filtering contaminants with Kraken ......";
		if [ -f $i"_Kraken_raw"/$i.kraken.log ] && grep -q -v -i "error" $i"_Kraken_raw"/$i.kraken.log; then
			echo " Kraken filtering for $i has been done, skipping......";
		else
			# Identify contamination and filter contanminants with Kraken
			for file in $i"_Trimmomatic"/$i"_trimmomatic.fastq.gz"; do 
				kraken2 --db $KRAKENDB --threads $THREADS  \
				    --gzip-compressed --output $i"_kraken.out" $file \
				    --classified-out $(basename $file .fastq.gz)"_kraken".classified.fastq \
				    --unclassified-out $(basename $file .fastq.gz)"_kraken".unclassified.fastq &>> $i.kraken.log;
				#kraken-report --db $KRAKENDB $i"_kraken.out" >$i"_kraken".report ;
			done
			for file in $i"_trimmomatic_kraken."*.fastq; do 
				gzip $file;
			done
			mkdir -p $i"_Kraken_raw"; 
			mv $i*"_kraken"*.* $i"_Kraken_raw";
			mv $i.kraken.log $i"_Kraken_raw";
			if grep -q -v -i "error" $i"_Kraken_raw"/$i.kraken.log; then
				echo " Kraken filtering for $i is completed.";
			else
				echo " Error: Kraken filtering for $i is unsuccessful! "
				echo "        Please find error message in $i"_Kraken_raw"/$i.kraken.log."; 
				break;
			fi
		fi
		
		# make links to *_trimmomatic_kraken_*.fastq.gz
		echo " making links to paired fastq file ......";
		ln -s -f $i"_Kraken_raw"/$i"_trimmomatic_kraken.unclassified.fastq.gz" $i"_processed.fastq.gz";
		
		# Check whether FastQC analysis has been done for processed reads
		echo "Checking the sequence quality of $i trimmed by Trimmomatic and Kraken with FastQC......";
		if [ -f $i"_FastQC_processed"/$i.fastqc.log ] && grep \
		-q -P "Analysis complete for" $i"_FastQC_processed"/$i.fastqc.log; then 
			echo "FastQC analysis has been completed for $i trimmed by Trimmomatic and Kraken, skipping......";
		else
			# Check sequence quality of processed reads with FastQC
			mkdir -p $i"_FastQC_processed";
			for file in $i"_processed".fastq.gz; do 
				fastqc -t $THREADS $file &>> $i.fastqc.log;
				mv $i*fastqc* $i"_FastQC_processed";
				if grep -q -P "Analysis complete for "$file $i"_FastQC_processed"/$i.fastqc.log; then
					echo " FastQC analysis is successfully completed for $file."; 
				else 
					echo " Error: FastQC error occurs on $file. "
					echo "        Please find error message in $i.fastqc.log.";
					break 2;
				fi
			done
		fi
	else 
		echo " Error: $i can not be downloaded from SRA. "
		echo "        Please find error message in $i.download.log.";
	fi

	# enter parent folder
	cd ../
	echo
done
echo "Done for SE";echo



# ****************Aggregate results across many samples into a single report.**************************
# To aggregate results, MultiQC must be installed, which could be downloaded from https://github.com/ewels/MultiQC/. 
# And add MultiQC into your $PATH. 


# Aggregate results of FastQC and Trimmomatic
echo "Aggregating results across many samples ......";
echo "Collecting results of FastQC and Trimmomatic with MultiQC ......";
multiqc .

# Aggregate results of Kraken for paired end reads
echo "Collecting results of Kraken for paired end reads ......";
echo "Result of treatment by kraken for paired end reads" > Kraken_results;
echo "ID	Input Read Pairs	Output Read Pairs	Both Surviving" >> Kraken_results;
cut -f 1 $1 | while read i; do
	INPUT=$(grep -o -E "Both Surviving: [0-9]*" $i/$i"_Trimmomatic"/$i.trimmomatic.log | cut -d ':' -f 2);
	OUTPUT=$(grep "Total forward paired reads" $i/$i"_Pairfq_pair"/$i.pairfq.log | cut -d ':' -f2 | grep -o "[0-9]+" -P);
	SURVIVING=$(echo "scale=4; $OUTPUT*100/$INPUT" |bc);
	echo -e $i"\t"$INPUT"\t"$OUTPUT"\t"$SURVIVING"%" >> Kraken_results;
done

# Aggregate results of Kraken for single end reads
echo "Collecting results of Kraken for single end reads ......";
echo >> Kraken_results;
echo "Result of treatment by kraken for single end reads" >> Kraken_results;
echo "ID	Input Reads	Output Reads	Surviving" >> Kraken_results;
cut -f 1 $2 | while read i; do
	INPUT=$(grep -o -E "Surviving: [0-9]*" $i/$i"_Trimmomatic"/$i.trimmomatic.log | cut -d ':' -f 2);
	OUTPUT=$(grep "sequences unclassified" $i/$i"_Kraken_raw"/$i.kraken.log | cut -d ' ' -f 3);
	SURVIVING=$(echo "scale=4; $OUTPUT*100/$INPUT" |bc);
	echo -e $i"\t"$INPUT"\t"$OUTPUT"\t"$SURVIVING"%" >> Kraken_results;
done

# Draw a histogram for the results of Kraken
echo "ID	Input	Output	Surviving" > bar_graph_input
grep -E '^[A-Z][A-Z][A-Z][0-9]*' Kraken_results | sed 's/ //' >> bar_graph_input
LINE=$( grep -E '^[A-Z][A-Z][A-Z][0-9]*' Kraken_results | wc -l )
Rscript "${QC_BAR_GRAPH_R:-$(dirname "$(readlink -f "$0")")/bar_graph.R}" bar_graph_input $LINE Kraken_results.svg
rm bar_graph_input

# Report folder
mkdir -p Report_preprocessing
mv Kraken_results Kraken_results.svg multiqc_report.html multiqc_data Report_preprocessing/
echo; echo "Done, the Aggregated data is in 'Report_preprocessing' folder."; echo



