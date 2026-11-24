#!/bin/bash

#### Gather All GeneUsage and Framework Seq data from All Samples into one file for each Chain ####

# Define the base path where sample data resides
samplePath="/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025"
cd ${samplePath}

# Define the analysis identifier
analysis="ANALYSIS1-09-12-2025"

# Define the output directory name
outputDir="ALL_SAMPLES_${analysis}"

# Create a directory for consolidated results, if it doesn't already exist
if [[ -d ${outputDir} ]]; then
    echo "${outputDir} already exists - rename or remove it first" 1>&2
    exit 1
elif [[ ! -e ${outputDir} ]]; then
    mkdir ${outputDir}
fi

# Remove any pre-existing consolidated files
rm -f ${outputDir}/ALL_SAMPLES_GeneUsage_FrameworkSeqs_META_HEAVY_tab
rm -f ${outputDir}/ALL_SAMPLES_GeneUsage_FrameworkSeqs_META_LIGHT_tab

## Process Heavy Chain files
echo "Processing Heavy Chain data..."
# Use an explicit check to ensure we only process directories that match the sample pattern
for file in *_S*; do
    # Skip if it's the output directory or not a directory
    if [[ "$file" == "$outputDir" ]] || [[ ! -d "$file" ]]; then
        continue
    fi

    echo "Processing directory: $file"
    cat ${samplePath}/${file}/clusMSA_resultsALL_${file}_AA_${analysis}/GeneUsageIsotypeMETA_HeavyAA.tab >> \
        ${outputDir}/ALL_SAMPLES_GeneUsage_FrameworkSeqs_META_HEAVY_tab
done

## Process Light Chain files
echo "Processing Light Chain data..."
for file in *_S*; do
    # Skip if it's the output directory or not a directory
    if [[ "$file" == "$outputDir" ]] || [[ ! -d "$file" ]]; then
        continue
    fi
    
    echo "Processing directory: $file"
    cat ${samplePath}/${file}/clusMSA_resultsALL_${file}_AA_${analysis}/GeneUsageIsotypeMETA_LightAA.tab >> \
        ${outputDir}/ALL_SAMPLES_GeneUsage_FrameworkSeqs_META_LIGHT_tab
done

# Filter files to remove lines containing "fastq.gz" and save as filtered outputs
echo "Filtering Heavy Chain data..."
awk '{if($16!~"fastq.gz") {print $0}}' \
    ${outputDir}/ALL_SAMPLES_GeneUsage_FrameworkSeqs_META_HEAVY_tab > \
    ${outputDir}/ALL_SAMPLES_GeneUsage_FrameworkSeqs_META_HEAVY_Filtered_tab

echo "Filtering Light Chain data..."
awk '{if($16!~"fastq.gz") {print $0}}' \
    ${outputDir}/ALL_SAMPLES_GeneUsage_FrameworkSeqs_META_LIGHT_tab > \
    ${outputDir}/ALL_SAMPLES_GeneUsage_FrameworkSeqs_META_LIGHT_Filtered_tab

echo "Processing completed successfully. Filtered files are saved in ${outputDir}/"
