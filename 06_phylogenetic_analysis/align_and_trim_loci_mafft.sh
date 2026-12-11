#!/usr/bin/env bash
# # Usage: align_and_trim_loci_mafft.sh <species_list>

min_sp=16
THREAD=120
FASconCAT="${FASCONCAT_HOME:-tools/FASconCAT-G}"

cd "${LOCUS_ROOT:-.}"

[[ -d  select_genes_32sp ]] || mkdir  select_genes_32sp
# for i in *.fas; do
    # seqkit grep -nrf "$1" "$i" > tmp
	# count=`grep -c ">" tmp`
	# if [ "$count" -ge "$min_sp" ] ; then
		# sed 's/\s.*$//' -i tmp
		# mv tmp select_genes_32sp/selected_${i}
	# fi
# done
# rm tmp
	
# # align
cd select_genes_32sp
[[ -d  alignment ]] || mkdir alignment
for i in selected*.fas; do
	echo "mafft --auto --localpair --maxiterate 1000 $i > alignment/$i 2> alignment/$i.mafft.log; echo \" $i done\"" >> mafft_commands
done
if [ -f mafft_commands ]; then
                cat mafft_commands | parallel --no-notice -j $THREAD    # Run mafft in parallel on multi-thread computer.
                rm -f mafft_commands
                echo " Done with MAFFT"
        else
                echo " MAFFT aligning have been done, skipping ......"
fi

# trim alignment
cd alignment
[[ -d  trimmed ]] || mkdir trimmed

# Check for locus FASTA files in the working directory.
if find . -maxdepth 1 -name "*.fas" -print -quit 2>/dev/null; then
    echo "Replacing N with - in sequences (excluding headers)..."
    # Replace N and n with gaps on sequence lines.
    # The pattern skips FASTA headers.
    # Replace all occurrences on each sequence line.
    find . -maxdepth 1 -name "*.fas" -exec sed -i '/^[^>]/s/N/-/g' {} +
    find . -maxdepth 1 -name "*.fas" -exec sed -i '/^[^>]/s/n/-/g' {} +
    # Send locus FASTA paths to GNU Parallel.
    find . -maxdepth 1 -name "*.fas" -print | \
        parallel --no-notice -j "$THREAD" '
            i="{}" ;
            # Use the file basename.
            filename=$(basename "$i") ;
            
            # Name the output after the input locus with a .trimal.fas suffix.
            out=$(echo "$filename" | sed "s/\.fas$/.trimal.fas/") ;
            
            # Run trimAl.
            trimal -in "$i" -out trimmed/"$out" -automated1 ; 
            echo " $filename done"
        '
    
    echo " Done with trimal"
else
    echo "No fas files found for trimal trimming, skipping ......"
fi

# Run trimming directly with GNU Parallel.

# # concatenate
# cd trimmed
# [[ -d  concatenated ]] || mkdir concatenated
# perl $FASconCAT/FASconCAT-G_v1.06.1.pl  -p -p -n -n -a -s -l &> FASconCAT.log;
# mv FAS* concatenated/
# mv FcC* concatenated/

# if [ -f FcC_supermatrix* ]; then echo "done concatenating"; fi

# # infer a concatenation-based species tree with 1000 ultrafast bootstrap and an edge-linked partition model
 # cd concatenated
 # [[ -d iqtree ]] || mkdir iqtree

# iqtree3 -s FcC_supermatrix.phy -T $THREAD --prefix iqtree_concat -B 1000 -m MFP+MERGE -Q FcC_supermatrix_partition.txt 
  
# infer the locus trees
#iqtree2 -s FcC_supermatrix.phy -S FcC_supermatrix_partition.txt --prefix iqtree_loci -T $THREAD

# compute gene concordance factors
##iqtree2 -t iqtree_concat.treefile --gcf iqtree_loci.treefile --prefix iqtree_concord -t $THREAD

# compute site concordance factor using likelihood with v2.2.2
##iqtree2 -te iqtree_concat.treefile -s FcC_supermatrix.phy --scfl 100 --prefix iqtree_concord2 -T $THREAD

echo "done running iqtree"
