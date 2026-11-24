#!/bin/bash

### Generate fasta files of CDR3 AA Sequences and FULL AA Sequences with Factor Annotation For Clustering and Clustering Breakdown
## Run from: "/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_81_wholerep_bRSV/analysis/Clustering"

# Variable assignment
sampleDir="/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025"
analysis="ANALYSIS1-09-12-2025"
chain="/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/HEAVY_LIGHT_list"
# mkdir fastas4Clustering_${analysis}/
if [[ ! -e fastas4Clustering_${analysis} ]]; then
    mkdir fastas4Clustering_${analysis}
elif [[ -d fastas4Clustering_${analysis} ]]; then
    echo "fastas4Clustering_${analysis} already exits - rename or remove it first" 1>&2
    exit 1
fi

# N.B. May well need to change the columns below to fit each analysis!

### Get Annotated fastas ===============================================================================================
## Output: >SampleID_Animal_Timepoint_Replicate_Isotype_Vgene_VgMM_Dgene_DgMM_Jgene_JgMM\nReadID
# CDR3 ------------------------------------------------------------------------------------------------
while read chain; do
  cat ${sampleDir}/ALL_SAMPLES_${analysis}/ALL_SAMPLES_GeneUsage_FrameworkSeqs_META_${chain}_Filtered_AFW_tab |
  awk '{FS=" "} {OFS="\t"} {print ">"$16 "_Animal-"$20 "_Timepoint-"$18 "_Replicate-"$22 "_Tissue-"$19 "_Isotype-"$13 "_"$2 "_"$3 "_"$4 "_"$5 "_"$6 "_"$7 "_14" "_15" "_"$1 "\n"$31}' > fastas4Clustering_${analysis}/CDR3_Annotated4Clustering_${chain}.fasta

  ## Remove Gates Data ++++++++++
  ##cat fastas4Clustering_${analysis}/CDR3_Annotated4Clustering_${chain}.fasta | fasta-tabular | grep -v "Gates" | awk '{print ">"$1"\n"$2}' > fastas4Clustering_${analysis}/CDR3_Annotated4Clustering_NoGates_${chain}.fasta
done < HEAVY_LIGHT_list


## Full VDJ Framework AA Sequence ----------------------------------------------------------------------
while read chain; do
  cat ${sampleDir}/ALL_SAMPLES_${analysis}/ALL_SAMPLES_GeneUsage_FrameworkSeqs_META_${chain}_Filtered_AFW_tab |
  awk '{FS=" "} {OFS="\t"} {print ">"$16 "_Animal-"$20 "_Timepoint-"$18 "_Replicate-"$22 "_Tissue-"$19 "_Isotype-"$13 "_"$2 "_"$3 "_"$4 "_"$5 "_"$6 "_"$7 "_14" "_15" "_"$1 "\n"$25}' > fastas4Clustering_${analysis}/FULL_VDJ_AA_Annotated4Clustering_${chain}.fasta
  ## Remove Gates Data ++++++++++
  #cat fastas4Clustering_${analysis}/FULL_VDJ_AA_Annotated4Clustering_${chain}.fasta | fasta-tabular | grep -v "Gates" | awk '{print ">"$1"\n"$2}' > fastas4Clustering_${analysis}/FULL_VDJ_AA_Annotated4Clustering_NoGates_${chain}.fasta

done < HEAVY_LIGHT_list

