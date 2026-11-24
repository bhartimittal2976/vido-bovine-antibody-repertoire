#!/bin/bash

#### Make Factor Lists (and counts, counts only for info)

### make Timepoint list (N.B. underscore ussed to stop double counting from sample index name and timepoint)

### Run from: /mnt/lustre/RDS-ephemeral/jarman/projects/IMBIN033_WholeRep_monovalent_OTur_Bos/MS3222625_600V3_130223/Analysis/Clustering

#### Heavy Chain ==============================================================================================


# Annotated Fasta File for clustering
fastaFile="/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/CDR3_Annotated4Clustering_HEAVY.fasta"


### Animal -------------------------------------------------------------------------
cat ${fastaFile} | fasta-tabular | tr '_' ' ' | awk '{print $4"_" $5}' | sort | uniq -c | sort -nr > Animal_counts
cat Animal_counts | awk '{print $2}' | sort > Animal_list


### Animal-Replicates -------------------------------------------------------------------------
cat ${fastaFile} | fasta-tabular | tr '_' ' ' | awk '{print $4"_" $5 "_"$7}' | sort | uniq -c | sort -nr > Animal-Replicate_counts
cat Animal-Replicate_counts | awk '{print $2}' | sort > Animal-Replicate_list


### Timepoints ---------------------------------------------------------------------
cat ${fastaFile} | fasta-tabular | tr '_' ' ' | awk '{print $6}' | sort | uniq -c | sort -nr > Timepoint_counts
cat Timepoint_counts | awk '{print $2}' | sort > Timepoint_list

### VHgenes ------------------------------------------------------------------------
cat ${fastaFile} | fasta-tabular | tr '_' ' ' | tr ','  '_' | awk '{print $10}' | tr '_' ' ' |  awk -v OFS='\n' '{$1=$1}1' | grep "IGHV" | sort | uniq -c | sort -nr > VHgene_counts
cat VHgene_counts | awk '{print $2}' | sort > VHgene_list

### Isotypes ----------------------------------------------------------------------
cat ${fastaFile} | fasta-tabular | tr '_' ' ' | tr ','  '_' | awk '{print $9}' |  sort | uniq -c | sort -nr > Isotype_counts
cat Isotype_counts | awk '{print $2}' | sort > Isotype_list

### Ultralong ---------------------------------------------------------------------
#cat ${fastaFile} | fasta-tabular | tr '_' ' ' | awk '{print $10}' | sort | uniq -c | sort -nr > cdrh3_length_counts
#cat cdrh3_length_counts | awk '{print $2}' | sort > cdrh3_length_list

### Animal-Timepoint ---------------------------------------------------------------------
cat ${fastaFile} | fasta-tabular | tr '_' ' ' | awk '{print $4"_" $5 "_"$6}' | sort | uniq -c | sort -nr > Animal-Timepoint_counts
cat Animal-Timepoint_counts | awk '{print $2}' | sort > Animal-Timepoint_list

### ### Animal-Tissue ---------------------------------------------------------------------
cat ${fastaFile} | fasta-tabular | tr '_' ' ' | awk '{print $4"_" $5 "_"$8}'  | sort | uniq -c | sort -nr > Animal-Tissue_counts
cat Animal-Tissue_counts | awk '{print $2}' | sort > Animal-Tissue_list

### ### Tissue-Timepoint ---------------------------------------------------------------------
cat ${fastaFile} | fasta-tabular | tr '_' ' ' | awk '{print $8"_" $6}'  | sort | uniq -c | sort -nr > Tissue-Timepoint_counts
cat Tissue-Timepoint_counts | awk '{print $2}' | sort > Tissue-Timepoint_list

### ### Tissue ---------------------------------------------------------------------
cat ${fastaFile} | fasta-tabular | tr '_' ' ' | awk '{print $8}'  | sort | uniq -c | sort -nr > Tissue_counts
cat Tissue_counts | awk '{print $2}' | sort > Tissue_list

### ### Animal-Tissue-Timepoint ---------------------------------------------------------------------
cat ${fastaFile} | fasta-tabular | tr '_' ' ' | awk '{print $4 "_"$5 "_"$8 "_"$6}'  | sort | uniq -c | sort -nr > Aminal_Tissue_Timepoint_counts
cat Aminal_Tissue_Timepoint_counts | awk '{print $2}' | sort > Aminal_Tissue_Timepoint_list

