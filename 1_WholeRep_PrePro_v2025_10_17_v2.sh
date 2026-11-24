#!/bin/bash

#### Version WholeRep_PrePro_v1_2025_7_4.sh
## Author Bharti Mittal_VIDO

#######  Whole Repertoire Data Initial Processing  ################################################################################################
## Outputs:
  # - Identifies AntiBody sequences
  # - Separates into Heavy & Light chains
  # - Identifies VDJ Framework & CDR sub-sequences (FR1-4, CDR1-3)
  # - Annotates with:
        # - Gene usage and distance from germline
        # - Isotype
        # - Ultralong or Standard CDRH3
        # - Metadata 

############ IMPORTANT NOTES ####################################################
# N.B.1. Remember to change species if not BOVINE:
  # for igblastn (Section 3.)
  # for igblastp (Section 6.)
# N.B.2. Provide species specific primers for Isotyping by Primer section
  # Section 7.
# N.B.3. Provide Metadata input 
  # Read in via -m and processed in Section 8.3


########### CODE ################################################################################################################################

###### 1. SETUP ========================================================================================================================
Usage () { echo "Usage: $0 <Options>
	Mandatory:
		-q PATH TO FILE - Where is/do you want the data? If -s is YES then the path to the fasta
		-r PATH TO READ FILE - Path to the pair of fastq files (optional if -s is YES)
	Optional:
		-s YES Input is fasta of sequences and so does not need QC and merge
		-m PATH TO METADATA (tab seperated. If none leave blank and will be ignored)
		-p YES Runs through the agrep isotype code block. Note that the correct primers will need to be inserted manually. If not used then will run through awk line which adds generic isotype entry to all records.
" ;
}
#Set the starting directory.
DIR=`pwd`

#Getopts for putting file path on command line
while getopts 'q:r:v:s:m:p:' opt ; do
  case $opt in
    q) FILE=$OPTARG ;;
    r) READPATH=$OPTARG ;;
    v) Analysis=$OPTARG ;;
    s) FASTAINPUT=$OPTARG ;;
    m) METADATA=$OPTARG ;;
    p) primersknown=$OPTARG ;;
  esac
done

echo "FILE="${FILE}
echo "READPATH="${READPATH}
echo "Analysis="${Analysis}
echo "FASTAINPUT="${FASTAINPUT}
echo "METADATA="${METADATA}
echo "primersknown="${primersknown}

#If file exists then start otherwise exit
if [ -n "$FILE" ]; then
  if [ -s ${FILE} ]; then
    echo "FILE exists"
    else
    echo "FILE does not exist or is zero"
    exit 1
  fi
fi

if [ -n "$FASTAINPUT" ]; then
  echo "Skipping initial cd"
  else
  cd ${FILE}
fi

#Sort out the file name varaible by removing the slashes and full path
file1=$(basename "$FILE")
file=${file1%%/*}
echo "file="${file}

#Set middle directory
readDIR=`pwd`

#Set working directory for this sample. If it already exists remove it and start again
SUBDIR=clusMSA_resultsALL_${file}_AA_${Analysis}
if [ -d ${SUBDIR} ] ; then
	rm -r ${SUBDIR}
        mkdir ${SUBDIR}
	cd    ${SUBDIR}
else
        mkdir ${SUBDIR}
        cd    ${SUBDIR}
fi

######## 2. QC TRIMMING AND READ MERGING =====================================================================================================

#if input is fasta and -s option has been used skip the QC and merge steps
if [ -n "$FASTAINPUT" ]; then
  echo "SKIPPING QC AND JOIN"
  cp ${FILE} Sequences.fasta
  cat Sequences.fasta | fasta-tabular > Sequences.tab
else
  ##Copy the read file to here (it makes cleaning up easier without the risk of deleting through symlinks)
  cp ${readDIR}/*R1*.fastq.gz ./
  cp ${readDIR}/*R2*.fastq.gz ./
  #Set up variables for the read files
  workDIR=`pwd`
  sub1=*R1*.fastq.gz
  sub2=*R2*.fastq.gz
  echo "sub1 is " ${sub1}
  echo "sub2 is " ${sub2}
  echo ${workDIR}

  # Work out number of reads 
  R1reads=`echo $(zcat ../${sub1} | wc -l)/4 | bc`
  AllReads=`echo "scale=5; "${R1reads}*2 | bc`
  
  ### 2.1 QC TRIMMING ------------------------------------------------------------------------------------------------------------------
  # trim_galore: trim low quality reads (phred >=30 = 99.9% correct), removes illumina/nextera etc. adapters, removes short reads (<20bp) - Babraham wrapper around cutadapt and fastqc
  echo "QC timming"
  echo "trim_galore QC trimming, adapter and short read filtering"
  trim_galore --paired --retain_unpaired -q 30 ${sub1} ${sub2}
  /mnt/lustre/RDS-live/mittal/miniconda3/bin/trim_galore \
    --paired \
    --retain_unpaired \
    -q 30 ${sub1} ${sub2}
    
  ### 2.2 MERGE ---------------------------------------------------------------------------------------------------------------------------- 
  # Merge overlapping reads with Fast Length Adjustment of SHort reads (flash) - John's Hopkins Center for Computational Biology (CCB)
  echo "FLASH merge read pairs"
  ##Merge overlapping reads
  /mnt/lustre/RDS-live/mittal/miniconda3/bin/flash -O -M 300 *R1*_val_1.fq.gz *R2*_val_2.fq.gz
  #Below used if wanting to look at unmerged reads, commented out for now
  /mnt/lustre/RDS-live/mittal/miniconda3/bin/flash -O -M 300 -To *R1*_val_1.fq.gz *R2*_val_2.fq.gz
  awk '{if ($5!="") {print $1"_"$2, $3, $5}}' out.readsAndPairs.tab | awk '{for (i=1; i<=NF; i++) {print $1, $i}}' |
  awk '{if ($1!=$2) {print $0}}' | awk '{print ">"$1"\n"$2}' > FILE_${file}_NONmerged

  ###Convert fastq files into fasta for running through BLAST, IgMAT.
  /mnt/lustre/RDS-live/mittal/miniconda3/bin/seqtk seq -A out.extendedFrags.fastq | fasta-tabular | awk '{OFS=""} {print ">"$1"-"$2"\n"$3}' > Sequences.fasta
  /mnt/lustre/RDS-live/mittal/miniconda3/bin/seqtk seq -A out.extendedFrags.fastq | fasta-tabular | awk '{OFS="\t" } {print $1"-"$2, $3}' > Sequences.tab
fi

###### 3. igBLASTn ANNOTATION ===========================================================================================
#### Run igBLASTn - Tool is from NCBI.
## !!!! N.B. Change the Species to the relevant one !!!!!!!!!!!!!!!!!!!!!!!
## Output:
  # Assigns Gene Usage data to sequences
  # Seperates the heavy and light chain nucleotide sequences
echo 'RUNNING IGBLASTN !'
# remove '?'s
sed -i 's/?/N/g' Sequences.fasta

###### igBLASTn ------------------------------------------------------------------------------------------------------------
    # ### Source conda then change to newest version (only need this if your BASE conda environment has igblast version <= 1.17 using an env with a newer version such as 1.22.0)
        # # in which case can either update base env or set up newer one in new env and use this code
    # source ~/bin/miniconda3/etc/profile.d/conda.sh
    # conda activate igblastn1_22_0
    # #----------------------------------------------
#### Run igblast -----------------------------------
# with C-region annotation from the latest versions of igblast (version >=1.18) 
igblastn -query Sequences.fasta \
  -outfmt "7 qseqid sseqid qstart pident qlen length mismatch bitscore evalue qseq sseq qend sstart send" \
  -out ${file}_contigs_IGBLASTn \
  -germline_db_V /mnt/lustre/RDS-live/mittal/ephemeral/spp_fasta_old/Bos/Bos_IMGT/nucl/Bos_V_nt_IMGT_21112019.fa \
  -germline_db_D /mnt/lustre/RDS-live/mittal/ephemeral/spp_fasta_old/Bos/Bos_IMGT/nucl/Bos_D_ntIMGT.fa \
  -germline_db_J /mnt/lustre/RDS-live/mittal/ephemeral/spp_fasta_old/Bos/Bos_IMGT/nucl/Bos_J_ntIMGT.fa \
  -c_region_db /mnt/lustre/RDS-live/mittal/ephemeral/spp_fasta_old/Bos/Bos_IMGT/nucl/Bos_C_ntIMGT.fa \
  -num_threads 1 \
  -num_alignments_V 5 \
  -num_alignments_D 5 \
  -num_alignments_J 5 \
  -num_alignments_C 5
    # ## Return to base conda environment -----------------
    # # (only need this if your base conda environment has igblast version <= 1.17)
    # conda deactivate
    # # ---------------------------------
##############################################################################################################


###### 4. Post igBlast processing ==========================================================================================================
echo -e "Start Post-igBlast processing\n"

#### print out the contig name, whether it was rev or for orientation and then remove the reverse annotation from the contig name to enable join
# (NB - need to be careful of Dgenes IGHD and C-region IGHD being confused - using position for now)
rm -f Vgenes Dgenes Jgenes Cgenes_with_underlines
awk '{if ($0~"Query" || $1~"IG" || $0~"# 0 hits found") {print $0}}' ${file}_contigs_IGBLASTn | paste -s -d' \n' |
  awk '
    $4~"V" && $4~"IG" {print $3, $4 >> "Vgenes"}
    $4~"D" && $4~"IG" {print $3, $4 >> "Dgenes"} $5~"D" && $5~"IG" {print $3, $5 >> "Dgenes"}
    $4~"J" && $4~"IG" {print $3, $4 >> "Jgenes"} $5~"J" && $5~"IG" {print $3, $5 >> "Jgenes"} $6~"J" && $6~"IG" {print $3, $6 >> "Jgenes"}
    $6~"IGHA" || $6~"IGHD" || $6~"IGHE" || $6~"IGHG" || $6~"IGHM" || $6~"IGKC" || $6~"IGLC" {print $3, $6 >> "Cgenes_with_underlines"}
    $7~"IGHA" || $7~"IGHD" || $7~"IGHE" || $7~"IGHG" || $7~"IGHM" || $7~"IGKC" || $7~"IGLC" {print $3, $7 >> "Cgenes_with_underlines"}
  '

#### Clean-up the C-gene Isotype annotation and add new column with summary C-region -------------------------------------------------------------------
# change * for - 
# change _ for - 
# Add column with simplified isotype (only name before the *)
# Columns: | SeqID | Full Cgene Annotation | Simplified Cgene Annotation | 
cat Cgenes_with_underlines | awk '{gsub("_", "-", $2); print $0}' |
  awk '{
    n=split($2,a,",")
    delete seen
    out=""
    for(i =1; i<=n; i++){
      split(a[i],b,"*")
      if(!(b[1] in seen)){
        seen[b[1]]=1
        out=out ? out "," b[1]:b[1]
      }
    }
    print $1,$2,out
    }' | 
    sed 's/*/-/g' > Cgenes

## Removes "reversed" annotation and adds mismatch info
cat ${file}_contigs_IGBLASTn | awk '{OFS="\t"} {if ($1=="V") {print $2, $8}}' | sed 's/reversed|//g' |
  awk '{FS = " "} {OFS = "\t"} {x=$1;$1="";a[x]=a[x]$0}END{for(x in a)print x,a[x]}' |
  awk '{print $1, $2}' | join -a1 -a2 -o 0,1.2,2.2 -e "WARNING" <(sort -k1,1 Vgenes) <(sort -k1,1 -) > V_temp
cat ${file}_contigs_IGBLASTn | awk '{OFS="\t"} {if ($1=="D") {print $2, $8}}' | sed 's/reversed|//g' |
  awk '{FS = " "} {OFS = "\t"} {x=$1;$1="";a[x]=a[x]$0}END{for(x in a)print x,a[x]}' |
  awk '{print $1, $2}' | join -a1 -a2 -o 0,1.2,2.2 -e "WARNING" <(sort -k1,1 Dgenes) <(sort -k1,1 -) > D_temp
cat ${file}_contigs_IGBLASTn | awk '{OFS="\t"} {if ($1=="J") {print $2, $8}}' | sed 's/reversed|//g' |
  awk '{FS = " "} {OFS = "\t"} {x=$1;$1="";a[x]=a[x]$0}END{for(x in a)print x,a[x]}' |
  awk '{print $1, $2}' | join -a1 -a2 -o 0,1.2,2.2 -e "WARNING" <(sort -k1,1 Jgenes) <(sort -k1,1 -) > J_temp
cat ${file}_contigs_IGBLASTn | awk '{OFS="\t"} {if ($1=="C") {print $2, $8}}' | sed 's/reversed|//g' |
  awk '{FS = " "} {OFS = "\t"} {x=$1;$1="";a[x]=a[x]$0}END{for(x in a)print x,a[x]}' |
  awk '{print $1, $2}' | join -a1 -a2 -o 0,1.2,2.2,1.3 -e "WARNING" <(sort -k1,1 Cgenes) <(sort -k1,1 -) > C_temp

#### GERMLINE GENES (with missmatch info) ----------------------------------------------------------------------------------
# Output Columns: |SeqID|Vgene|MissMatch|Dgene|MM|Jgene|MM|Cgene|MM|Cgene-Simplified|
join -a1 -a2 -o 0,1.2,1.3,2.2,2.3 -e "NoneAssigned" <(sort -k1,1 V_temp) <(sort -k1,1 D_temp) |
join -a1 -a2 -o 0,1.2,1.3,1.4,1.5,2.2,2.3 -e "NoneAssigned" <(sort -k1,1 -) <(sort -k1,1 J_temp) |
join -a1 -a2 -o 0,1.2,1.3,1.4,1.5,1.6,1.7,2.2,2.3,2.4 -e "NoneAssigned" <(sort -k1,1 -) <(sort -k1,1 C_temp) > ${file}_Germline_genes
## Gene Usage (without nissmatch info)
awk '{print $1, $2, $4, $6, $8, 10}' ${file}_Germline_genes > ${file}_geneusage

#### SEPARATE INTO HEAVY & LIGHT SEQEUNCES ------------------------------------------------------------------------------------
rm -f HEAVYids LIGHTids
# create HEAVYids and LIGHTids 
cat ${file}_Germline_genes | awk '{if ($2~"H") {print $1 >> "HEAVYids"} else if ($2~"L" || $2~"K") {print $1 >> "LIGHTids"}}' 
# make fastas of HEAVY and LIGHT sequences
join <(cat HEAVYids | sort | uniq | sort -k1,1) <(cat Sequences.fasta | fasta-tabular | sort -k1,1) | awk '{OFS=""} {print ">"$1"\n"$2}' > HEAVYchain.fasta
join <(cat LIGHTids | sort | uniq | sort -k1,1) <(cat Sequences.fasta | fasta-tabular | sort -k1,1) | awk '{OFS=""} {print ">"$1"\n"$2}' > LIGHTchain.fasta


## Load samtools

module load samtools/latest


###### 5. RUN igMAT ========================================================================================================================

# Run the heavy chain file first then the light chain file (Using printf to make a list file so no doubt which file is used)
printf "HEAVYchain.fasta\nLIGHTchain.fasta\n" > CHAINLIST

while read chainfile; do



  #### TRANSLATE to all 6 frame ORFs and filter out seqs with stop codons
  # N.B. 1. This translation step can generate some extra seqeunces that have no stop codon but are the wrong reading frame ! (- they should be filtered out by igMAT)
  # N.B. 2. This translation step can filter out sequences that have stop codons in all 6 reading frames !
  /mnt/lustre/RDS-live/mittal/miniconda3/bin/translate6frames.sh in=${chainfile} out=merged_translated_${chainfile%%.*}.fa
  cat merged_translated_${chainfile%%.*}.fa | fasta-tabular | grep -v '*' | awk '{print ">"$1"\n"$3}' > all.translated.filt_${chainfile%%.*}.fa

  ###### 5.1 Run IgMAT --------------------------------------------------------------------------
  # annotates the Ab regions. Output TSV of the full AA seq and the region AA breakdown.
  echo "RUNNING IgMAT"

  ### igMAT Code 
  /mnt/lustre/RDS-live/mittal/igmat/env/bin/igmat run \
    --bit_score_threshold 0 \
    --verbose \
    -p 1 \
    -i all.translated.filt_${chainfile%%.*}.fa \
    -an ${file}_All_Contigs_GREMLIN_${chainfile%%.*} \
    --log ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.log1 \
    -hp /mnt/lustre/RDS-live/jarman/bin/miniconda3/bin/ \
  > ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.log2
  
  ## N.B. In above call to igMAT, default model is IMGT
    #--model IMGT # This is the default so does not need to be added
    #--model cattle # available if a cattle model has been created
    # -an is name of fasta output (.fa) and bed output (.bed) and alignment (.align.fa) and framework structure (.log2) files
    # -hp path to hmmer file (needed for it to work)
  ## Above creates files:
    # ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.fa   ### Main Output - Sequences that ARE ANNOTATED & HAVE PASSED (see .log1 output), the name of this is given by -an and the output adds .fa
    # ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.bed  ## .bed file with Framework Regions - used to create the breakdown file: ${file}_All_Contigs_seq_breakdown_${chainfile%%.*}.fasta
    # ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.log1 # IDs of Annotation PASS ("annotated") sequences and FAIL ("failed") sequences
    # ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.align.fa # AA sequences with gaps
    # ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.log2 # Framework structure file (not used)


  ###### 6. POST-igMAT PROCESSING ==========================================================================================================================================
  
  #### 6.1 Create Sequences and VDJ Sub-Sequences Breakdown Basic File (Not annotated yet) ------------------------------------------------------------------------------
  ## add seqID_Framework tag to end of line - to use as the name to add to the Fasta header as well as the coordinates (with -name added to bedtools getfasta)
  awk '{FS=" "} {OFS="\t"} {print $1, $2, $3, $1 "_" $4}' ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.bed > ${file}_All_Contigs_GREMLIN_${chainfile%%.*}adjusted.bed
  ## make an index
  samtools faidx ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.fa
  ## get Fasta File for each Framework Breakdown SubSequence
  bedtools getfasta -fi ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.fa -bed ${file}_All_Contigs_GREMLIN_${chainfile%%.*}adjusted.bed -fo ${file}_All_Contigs_seq_breakdown_${chainfile%%.*}.fasta -name

  ## Remove the dupliated ID, the framework name and the coordinates
  cat ${file}_All_Contigs_seq_breakdown_${chainfile%%.*}.fasta | fasta-tabular | grep -F "_FR1" - | sed 's/_FR1\S*//g' > FR1_${chainfile%%.*}_temp &
  cat ${file}_All_Contigs_seq_breakdown_${chainfile%%.*}.fasta | fasta-tabular | grep -F "_FR2" - | sed 's/_FR2\S*//g' > FR2_${chainfile%%.*}_temp &
  cat ${file}_All_Contigs_seq_breakdown_${chainfile%%.*}.fasta | fasta-tabular | grep -F "_FR3" - | sed 's/_FR3\S*//g' > FR3_${chainfile%%.*}_temp &
  cat ${file}_All_Contigs_seq_breakdown_${chainfile%%.*}.fasta | fasta-tabular | grep -F "_FR4" - | sed 's/_FR4\S*//g' > FR4_${chainfile%%.*}_temp &
  cat ${file}_All_Contigs_seq_breakdown_${chainfile%%.*}.fasta | fasta-tabular | grep -F "_CDR1" - | sed 's/_CDR1\S*//g' > CDR1_${chainfile%%.*}_temp &
  cat ${file}_All_Contigs_seq_breakdown_${chainfile%%.*}.fasta | fasta-tabular | grep -F "_CDR2" - | sed 's/_CDR2\S*//g' > CDR2_${chainfile%%.*}_temp &
  cat ${file}_All_Contigs_seq_breakdown_${chainfile%%.*}.fasta | fasta-tabular | grep -F "_CDR3" - | sed 's/_CDR3\S*//g' > CDR3_${chainfile%%.*}_temp

  wait

  ## Join Framework Sequences into a FULL VDJ Sequence
  # Columns: |SeqID|fullVDJ|FR1|CDR1|FR2|CDR2|FR3|CDR3|FR4|
  join -a1 -a2 -o 0,1.2,2.2 -e "NoFR1" <(cat ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.fa | fasta-tabular | sort -k1,1) <(sort -k1,1 FR1_${chainfile%%.*}_temp) |
  join -a1 -a2 -o 0,1.2,1.3,2.2 -e "NoCDR1" <(sort -k1,1 -) <(sort -k1,1 CDR1_${chainfile%%.*}_temp) |
  join -a1 -a2 -o 0,1.2,1.3,1.4,2.2 -e "NoFR2" <(sort -k1,1 -) <(sort -k1,1 FR2_${chainfile%%.*}_temp) |
  join -a1 -a2 -o 0,1.2,1.3,1.4,1.5,2.2 -e "NoCDR2" <(sort -k1,1 -) <(sort -k1,1 CDR2_${chainfile%%.*}_temp) |
  join -a1 -a2 -o 0,1.2,1.3,1.4,1.5,1.6,2.2 -e "NoFR3" <(sort -k1,1 -) <(sort -k1,1 FR3_${chainfile%%.*}_temp) |
  join -a1 -a2 -o 0,1.2,1.3,1.4,1.5,1.6,1.7,2.2 -e "NoCDR3" <(sort -k1,1 -) <(sort -k1,1 CDR3_${chainfile%%.*}_temp) |
  join -a1 -a2 -o 0,1.2,1.3,1.4,1.5,1.6,1.7,1.8,2.2 -e "NoFR4" <(sort -k1,1 -) <(sort -k1,1 FR4_${chainfile%%.*}_temp) > ${file}_All_Contigs_AA_seqs_${chainfile%%.*}_temp

  ##### 6.2 Filter CDR3+ && FM4+ (and get CDR3 Sequences) =============================================================================================================
  # Get CDR3s from sequences Containging a CDR3 and FR4 present (CDR3+ && FR4+)
  # N.B. This is an important file as it is later used to filter file_S1_All_Contigs_AA_seqs_chain_temp to create the final main file: GeneUsageIsotypeMETA_chainAA
  awk '{OFS=""} {if ($0!~"NoFR4" && $0!~"NoCDR3") {print ">"$1"\n"$8}}' ${file}_All_Contigs_AA_seqs_${chainfile%%.*}_temp > ${file}_CDR3s_${chainfile%%.*}.fasta
  
  # Calculate number of non-truncated sequences (i.e. sequences that passed igMAT and are CDR3+ & FR4+)
  NONTRUNCATEDSEQS=`cat ${file}_CDR3s_${chainfile%%.*}.fasta | fasta-tabular | awk 'END {print NR}'`

  ###### 7. STAT LINE GENERATION ===================================================================================================================================
  
  ### Extract some sample specific stats (Depending on whether fastq or completed seqs in fasta are submitted) -----------------------------------------
  echo "Generate stat variables"
  if [ -n "$FASTAINPUT" ]; then
    PairCount=`echo $(cat Sequences.fasta | wc -l)/2 | bc`
    QCreadCountR1="NA"
    QCbaseCountR1="NA"
    QCreadCountR2="NA"
    QCbaseCountR2="NA"
    mergepairs="NA"
    mergepercent="NA"
    ChainPairCount=`echo $(cat ${chainfile} | wc -l)/2 | bc` 
    ChainPercent=`echo "scale=3; "${ChainPairCount}/${PairCount}*100 | bc`

  else

    PairCount=`echo $(zcat ../${sub1} | wc -l)/4 | bc`
    QCreadCountR1=`grep "Reads written (passing filters):" ${sub1}_trimming_report.txt | head -n 1 | awk '{print $5 $6}'`
    QCbaseCountR1=`grep "Total written (filtered):" ${sub1}_trimming_report.txt | head -n 1 | awk '{print $4 $6}'`
    QCreadCountR2=`grep "Reads written (passing filters):" ${sub2}_trimming_report.txt | head -n 1 | awk '{print $5 $6}'`
    QCbaseCountR2=`grep "Total written (filtered):" ${sub2}_trimming_report.txt | head -n 1 | awk '{print $4 $6}'`
    mergepairs=`echo $(cat out.extendedFrags.fastq | wc -l)/4 | bc` 
    mergepercent=`echo "scale=3; "${mergepairs}/${PairCount}*100 | bc`
    ChainPairCount=`echo $(cat ${chainfile} | wc -l)/2 | bc` 
  ChainPercent=`echo "scale=3; "${ChainPairCount}/${mergepairs}*100 | bc`

  fi

  GREMLINpass=`grep "annotated" ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.log1 | awk 'END {print NR}'`
  GREMLINpassPercent=`echo "scale=3; "${GREMLINpass}/${ChainPairCount}*100 | bc`
  GREMLINfail=`grep "failed" ${file}_All_Contigs_GREMLIN_${chainfile%%.*}.log1 | awk 'END {print NR}'`

  if [ ${GREMLINpass} -gt 0 ]; then
    NONTRUNCATEDpercentage=`echo "scale=3; "${NONTRUNCATEDSEQS}/${GREMLINpass}*100 | bc`
  else
    NONTRUNCATEDpercentage="NO_GREMLINpass"
  fi

  ### Generate STAT_LINE file with above varables -----------------------------------------------------------------
  echo "STAT file generation"
  # STAT LINE
  echo ${file} | awk -v name="$name" -v PairCount="$PairCount" -v QCreadCountR1="$QCreadCountR1" -v QCreadCountR2="$QCreadCountR2" -v QCbaseCountR1="$QCbaseCountR1" -v QCbaseCountR2="$QCbaseCountR2" -v mergepairs="$mergepairs" -v mergepercent="$mergepercent" -v ChainPairCount="$ChainPairCount" -v ChainPercent="$ChainPercent" -v GREMLINpass="$GREMLINpass" -v GREMLINpassPercent="$GREMLINpassPercent" -v GREMLINfail="$GREMLINfail" -v NONTRUNCATEDSEQS="$NONTRUNCATEDSEQS" -v NONTRUNCATEDpercentage="$NONTRUNCATEDpercentage" ' {OFS = "\t"} {print name, $1, PairCount, QCreadCountR1, QCreadCountR2, QCbaseCountR1, QCbaseCountR2, mergepairs, mergepercent, ChainPairCount, ChainPercent, GREMLINpass, GREMLINpassPercent, GREMLINfail, NONTRUNCATEDSEQS, NONTRUNCATEDpercentage}' > STAT_LINE_${file}_${chainfile%%.*}
  # STAT LINE Export (with header)
  echo -e "SampleName\tPairCount\tQCreadCountR1\tQCreadCountR2\tQCbaseCountR1\tQCbaseCountR2\tmergepairs\tmergepercent\tChainPairCount\tChainPercent\tGREMLINpass\tGREMLINpassPercent\tGREMLINfail\tNONTRUNCATEDSEQS\tNONTRUNCATEDpercentage" > stat_line_header
  cat stat_line_header STAT_LINE_${file}_${chainfile%%.*} > STAT_LINE_export_${file}_${chainfile%%.*}


done < CHAINLIST


###### 6. AA BLAST for addition into META ======================================================================================================================
# N.B. MJ: Running this for now but not going to incorporatae into final GeneUsageIsotypeMETA_<chain>AA file as Dan says it is not working and unnecessary
echo "AA BLASTING"
#Dan Comment: NEW; maybe try sorting VDJ out seperately and joining together. top 5 genes used

# Heavy chain igBLASTp
igblastp -query ${file}_All_Contigs_GREMLIN_HEAVYchain.fa \
  -germline_db_V /mnt/lustre/RDS-live/mittal/ephemeral/spp_fasta_old/Bos/Bos_IMGT/prot/Bos_V_IMGT.fa \
  -outfmt "7 qseqid sseqid qstart pident qlen length mismatch bitscore evalue qseq sseq qend sstart send" \
  -out ${file}_contigs_IGBLASTp1 \
  -num_threads 1 \
  -num_alignments_V 5

# Light chain igBLASTp 
igblastp -query ${file}_All_Contigs_GREMLIN_LIGHTchain.fa \
  -germline_db_V /mnt/lustre/RDS-live/mittal/ephemeral/spp_fasta_old/Bos/Bos_IMGT/prot/Bos_V_IMGT.fa \
  -outfmt "7 qseqid sseqid qstart pident qlen length mismatch bitscore evalue qseq sseq qend sstart send" \
  -out ${file}_contigs_IGBLASTp2 \
  -num_threads 1 \
  -num_alignments_V 5

cat ${file}_contigs_IGBLASTp1 ${file}_contigs_IGBLASTp2 > ${file}_contigs_IGBLASTp

# print out the contig name, whether it was rev or for orientation and then remove the reverse annotation from the contig name to enable join
awk '{OFS="\t"} {if ($1=="V") {print $2 "_" $3, $8}}' ${file}_contigs_IGBLASTp | join -a1 -o 0,2.2 -e "MISSING" <(sed 's/,/\t/'g ${file}_Germline_genes | awk '{print $1 "_" $2}' | 
  sort -k1,1) <(sort -k1,1) | sed 's/_/\t/g' > Vp_temp
cp Vp_temp ${file}_Germline_pgenes
awk '{print $1, $2, $3}' ${file}_Germline_pgenes > ${file}_pgeneusage


###### 7. ISOTYPING By PRIMER ==============================================================================================================================================
## N.B Provide species specific primers here
# N.B. Possibly adjust agrep missmatch number as IgM1 and igD-M2 are very similar and getting large numbers of mixed annotations 
echo "ISOTYPING BY PRIMER"

if [ -n "$primersknown" ]; then
  ##### Match for primers from Bharti via Theo via Danish - primers used in Immunogenetics lab Sept 2025
  # NB: GSP=Gene-specific-Primer, Bta=BosTaurus, rev=reversePrimer, rComp=reverseCompliment, bis=?
  echo "IgG"
  agrep -3 "GTAGACTTTCGGGGCTGTGGT" Sequences.tab | awk '{print $1, "IgG-GSP1bis-OH-rev"}' > IgG_rev_TEMP_ISO0 &
  agrep -3 "ACCACAGCCCCGAAAGTCTAC" Sequences.tab | awk '{print $1, "IgG-GSP1bis-OH-rComp"}' > IgG_rComp_TEMP_ISO0 &

  echo "IgM1"
  agrep -3 "GACTCTCGGGAGCGATTCAC" Sequences.tab | awk '{print $1, "IgM1-GSP1bis-OH-rev"}' > IgM1_rev_TEMP_ISO0 &
  agrep -3 "GTGAATCGCTCCCGAGAGTC" Sequences.tab | awk '{print $1, "IgM1-GSP1bis-OH-rComp"}' > IgM1_rComp_TEMP_ISO0 &

  echo "IgD/IgM2"
  # reverse primer sequence is "GACTCTCRGGTGTGATTCAC" Note the "R" which is an A or a G so a total of 4 sequences wih reverse complements
  agrep -3 "GACTCTCAGGTGTGATTCAC" Sequences.tab | awk '{print $1, "IgM2/D-GSP1bis-OH-rev-A"}' > IgD_IgM2_rev_A_TEMP_ISO0 &
  agrep -3 "GTGAATCACACCTGAGAGTC" Sequences.tab | awk '{print $1, "IgM2/D-GSP1bis-OH-rComp-T"}' > IgD_IgM2_rComp_T_TEMP_ISO0 &
  agrep -3 "GACTCTCGGGTGTGATTCAC" Sequences.tab | awk '{print $1, "IgM2/D-GSP1bis-OH-rev-G"}' > IgD_IgM2_rev_G_TEMP_ISO0 &
  agrep -3 "GTGAATCACACCCGAGAGTC" Sequences.tab | awk '{print $1, "IgM2/D-GSP1bis-OH-rComp-C"}' > IgD_IgM2_rComp_C_TEMP_ISO0 &

  echo "IgA"
  agrep -3 "CTGGGGCTGGTTTCACTCTC" Sequences.tab | awk '{print $1, "BtaIgA-CH1-P1-OH-rev"}' > IgA_rev_TEMP_ISO0 &
  agrep -3 "GAGAGTGAAACCAGCCCCAG" Sequences.tab | awk '{print $1, "BtaIgA-CH1-P1-OH-rComp"}' > IgA_rComp_TEMP_ISO0 &

  echo "IgL"
  agrep -3 "GCTGATGAGACACACCAGGG" Sequences.tab | awk '{print $1, "BtaLambda-GSP3-OH-rev"}' > IgL_rev_TEMP_ISO0 &
  agrep -3 "CCCTGGTGTGTCTCATCAGC" Sequences.tab | awk '{print $1, "BtaLambda-GSP3-OH-rComp"}' > IgL_rComp_TEMP_ISO0 &

  echo "IgK"
  agrep -3 "GAAGACGGATGGCTCAGCATCAGACC" Sequences.tab | awk '{print $1, "Kappa-GSP1-OH-rev"}' > IgK_rev_TEMP_ISO0 &
  agrep -3 "GGTCTGATGCTGAGCCATCCGTCTTC" Sequences.tab | awk '{print $1, "Kappa-GSP1-OH-rComp"}' > IgK_rComp_TEMP_ISO0 &

  # Waiting for background jobs above to finish
  wait
  
  
    
  ## combine reverse and reverseComplement primer matches from same isotyupe into one
  cat \
  IgG_rev_TEMP_ISO0 IgG_rComp_TEMP_ISO0 IgM1_rev_TEMP_ISO0 IgM1_rComp_TEMP_ISO0 \
    IgD_IgM2_rev_A_TEMP_ISO0 IgD_IgM2_rComp_T_TEMP_ISO0 IgD_IgM2_rev_G_TEMP_ISO0 IgD_IgM2_rComp_C_TEMP_ISO0 \
    IgA_rev_TEMP_ISO0 IgA_rComp_TEMP_ISO0 IgL_rev_TEMP_ISO0 IgL_rComp_TEMP_ISO0 IgK_rev_TEMP_ISO0 IgK_rComp_TEMP_ISO0 > TEMP_ISO_All

  ## Combine reverse and reverseComplement primer matches, uniq multiple seqIDs, group by isotype
  cat TEMP_ISO_All | awk '{if ($0~"IgG") {print $1, "PrimerIsotype-IgG"}}' | sort | uniq > TEMP_ISO_IgG &
  cat TEMP_ISO_All | awk '{if ($0~"IgM1") {print $1, "PrimerIsotype-IgM1"}}' | sort | uniq > TEMP_ISO_IgM1 &
  cat TEMP_ISO_All | awk '{if ($0~"IgM2/D") {print $1, "PrimerIsotype-IgD-M2"}}'| sort | uniq > TEMP_ISO_IgD-M2 &
  cat TEMP_ISO_All | awk '{if ($0~"IgA") {print $1, "PrimerIsotype-IgA"}}' | sort | uniq > TEMP_ISO_IgA &
  cat TEMP_ISO_All | awk '{if ($0~"Lambda") {print $1, "PrimerIsotype-IgL"}}' | sort | uniq > TEMP_ISO_IgL &
  cat TEMP_ISO_All | awk '{if ($0~"Kappa") {print $1, "PrimerIsotype-IgK"}}' | sort | uniq > TEMP_ISO_IgK &

  wait
  
  ## concatenate tmp isotypes - uniqued within each isotype (but not uniqued together as some seqs will be multi-annoated)
  cat TEMP_ISO_IgG TEMP_ISO_IgM1 TEMP_ISO_IgD-M2 TEMP_ISO_IgA TEMP_ISO_IgL TEMP_ISO_IgK > TEMP_ISO_ALL_uniqued

  ## collate multi-annotated seqs 
  cat TEMP_ISO_ALL_uniqued |
    awk '{
      if (!seen[$1]++) order[++count] = $1;
      if (!val_seen[$1,$2]++) {
        if (val[$1] == "")
          val[$1] = $2;
        else
          val[$1] = val[$1] "," $2;
      }
    }
    END {
      for (i = 1; i <= count; i++)
        print order[i], val[order[i]];
    }' > PRIMER_ISOTYPE_ANNOTATED

  ## if no primers provided, mark all as "PrimerNotSpecified"
  else
  echo "No Primers provided, assigning generic entry to all records"
  #Below is the bypass for the above isotype/primer code block. If know isotype or dont know primers add in what the isotype field should contain in the below awk command. 
  awk '{print $1, "PrimerNotSpecified"}' Sequences.tab > PRIMER_ISOTYPE_ANNOTATED

  ## Primer numbers:
  # cat PRIMER_ISOTYPE_ANNOTATED | awk '{print $2}' | sort | uniq -c | sort -hr 

fi


##### 8. GENERATE FINAL MAIN FILES:  ==================================================================================================
# Create: GeneUsageIsotypeMETA_HeavyAA.tab & GeneUsageIsotypeMETA_LightAA.tab
echo "GENERATE FINAL MAIN FILES: GeneUsageIsotypeMETA_HeavyAA.tab & GeneUsageIsotypeMETA_LightAA.tab"

### 8.1 Combine Germline genes (VDJ gene usage) and isotype ----------------------------------------------------------
sed -i 's/_/-/g' ${file}_Germline_genes
# Columns: |SeqID|Vgene|MM|Dgene|MM|Jgene|MM|Cgene(isotype)|MM|Cgene-simplified(isotype)|Vgene-AA|MM|primer-Isotype| 
join -a1 -a2 -o 0,1.2,1.3,1.4,1.5,1.6,1.7,1.8,1.9,1.10,2.2,2.3 -e NoGENE <(sort -k1,1 ${file}_Germline_genes) <( sort -k1,1 ${file}_Germline_pgenes) | 
join -a1 -a2 -o 0,1.2,1.3,1.4,1.5,1.6,1.7,1.8,1.9,1.10,1.11,1.12,2.2 -e NoISO <(sort -k1,1) <(sort -k1,1 PRIMER_ISOTYPE_ANNOTATED) | 
awk '{if ($13=="NoISO" && $2~"H") {print $1, $2, $3, $4, $5, $6, $7, $8, $9, $10,$11,$12,$13 "-IgH"} else if ($14=="NoISO" && $2~"L") \
{print $1, $2, $3, $4, $5, $6, $7, $8, $9, $10,$11,$12,$13  "-IgL"} else if ($14=="NoISO" && $2~"K") {print $1, $2, $3, $4, $5, $6, $7, $8, $9, $10,$11,$12,$13  "-IgK"} else {print $0}}' > GeneUsageIsotype.temp

#### 8.2 ULTRALONG Annotation ------------------------------------------------
# Define as ultralong if CDRH3 >=50 AA
# MJ comment: Note this is already filtered to sequences with CDR3+ and FM4+
# Columns: |SeqID|Vgene|MM|Dgene|MM|Jgene|MM|Cgene(isotype)|MM|Cgene-simplified(isotype)|Vgene-AA|MM|primer-Isotype|ULTRALONG|CDRH3_Length|
cat ${file}_CDR3s_HEAVYchain.fasta ${file}_CDR3s_LIGHTchain.fasta | fasta-tabular | 
awk '{if (length($2)>49) {print $1, "ULTRALONG", length($2)} else {print $1, "STANDARD", length($2)}}' | 
join -a2 <(sort -k1,1 GeneUsageIsotype.temp) <(sort -k1,1 -) > GeneUsageIsotype.tab

##### 8.3 METADATA addition ------------------------------------------------------------------------------------------------
# Columns: |SeqID|Vgene|MM|Dgene|MM|Jgene|MM|Cgene(isotype)|MM|Cgene-simplified(isotype)|Vgene-AA|MM|primer-Isotype|ULTRALONG|CDRH3_Length|...Plus x columns of Metadata ...
if [ -n "$METADATA" ]; then
  echo "META data specified"
  #Add META data to SeqID
  metadata=`echo ${file%%/*} | grep -Ff - ${METADATA}`
  awk -v meta="$metadata" '{FS=" "} {OFS="\t"} {print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,$13,$14,$15,meta}' GeneUsageIsotype.tab > GeneUsageIsotypeMETA.tab
  else 
  echo "NO META SPECIFIED"
  awk '{FS=" "} {OFS="\t"} {print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,$13,$14,$15}' GeneUsageIsotype.tab > GeneUsageIsotypeMETA.tab
fi

####### 9. FINAL OUTPUT ###########################################################################################################################################################################
## Generate a tab seperated file of each CDR3+/FR4+ sequence with all meta data and AA/NT Full & Framesork/CDR sequences. 
# File can then act as a source to pull from for fasta generation and down stream analysis:
## N.B. MetaData is last so can grab the VDJ and sequences with confidence but will have to alter field numbers of the metadata.
## N.B. Sequences are CDR3+ FR4+ filtered (because it is generated from ${file}_CDR3s_HEAVYchain.fasta from section 6.2 above

######## FINAL MASTER FILES -  ALL SEQUENCES ANNOTATED FILES =======================================================================================
# Columns: |SeqID|Vgene|mm|Dgene|mm|Jgene|mm|Cgene|mm|C-isotype|Vgene-iglastp|mm|

## HEAVY CHAIN --------------------------------------------------------------------------
# N.B. uses ${file}_CDR3s_HEAVYchain.fasta as bait so is filtered to CDR3+ FR4+
join -a2 <(sort -k1,1 GeneUsageIsotypeMETA.tab) <(cat ${file}_CDR3s_HEAVYchain.fasta | fasta-tabular | awk '{print $1}' | grep -wFf - ${file}_All_Contigs_AA_seqs_HEAVYchain_temp | sort -k1,1) |
  join -a1 <(sort -k1,1 -) <(sort -k1,1 Sequences.tab) > GeneUsageIsotypeMETA_HeavyAA.tab


## LIGHT CHAIN --------------------------------------------------------------------------
join -a2 <(sort -k1,1 GeneUsageIsotypeMETA.tab) <(cat ${file}_CDR3s_LIGHTchain.fasta | fasta-tabular | awk '{print $1}' | grep -wFf - ${file}_All_Contigs_AA_seqs_LIGHTchain_temp | sort -k1,1) |
 join -a1 <(sort -k1,1 -) <(sort -k1,1 Sequences.tab) > GeneUsageIsotypeMETA_LightAA.tab

#### END MAIN CODE
#### ##############################################################################################################################################################################################


    ## Optional - extra info about gene usage of Vgenes --------------------------------------------
    #Add in Vgene check here which includes the number of sequences for each sample that have 1,2,3,4,5 Vgenes assigned and maybe a seperate breakdown of Vgene combination counts per sample.
    #First the short summary. Generate a readable version and a plotable version
    awk '{print $2}' GeneUsageIsotypeMETA_HeavyAA.tab | sed 's/,/\t/g' | awk '{print NF}' | sort | uniq -c | awk -v file="$file" '{print file, $0}' > ${file}_VHgeneComboFrequency_TOPLOT
    awk '{print $2}' GeneUsageIsotypeMETA_LightAA.tab | sed 's/,/\t/g' | awk '{print NF}' | sort | uniq -c | awk -v file="$file" '{print file, $0}' > ${file}_VLgeneComboFrequency_TOPLOT
    awk '{print $2}' GeneUsageIsotypeMETA_HeavyAA.tab | sort | uniq -c | awk -v file="$file" '{print file, $0}' > ${file}_VHgeneCombiFrequency
    awk '{print $2}' GeneUsageIsotypeMETA_LightAA.tab | sort | uniq -c | awk -v file="$file" '{print file, $0}' > ${file}_VLgeneCombiFrequency




######################################################################################################################################################################################
#####################################################################################################################################################################################

######### 10. SAVE SPACE (SAVE THE PLANET!) ##########################################################################################
#### Compress large Files ========================================================================================
### Using zstandard (zstd) - can cat with "zstdcat file", can decompress with "zstd -d file" or "unzstd file"
  ### Compression levels are from 1 (least) to 19 (most), default is 3, usage "zstd -19 file"
  ## Took 18s to reduce 818MB file to 37M (22 fold decrease, using default compression level 3)
## Compress igBLAST output file (and remove the original file)
zstd --rm ${file}_contigs_IGBLASTn


##### Exit script ===================================================
exit



