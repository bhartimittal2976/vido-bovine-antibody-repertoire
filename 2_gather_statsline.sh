#!/bin/bash

### Aggregate STATS lines from ALL samples into 1 file --------------------------------------------------------------

analysis="ANALYSIS1-09-12-2025"

# Check and create the output directory
if [[ ! -e STATS_${analysis} ]]; then
    mkdir STATS_${analysis}
elif [[ -d STATS_${analysis} ]]; then
    echo "STATS_${analysis} already exists - rename or remove it first" 1>&2
    exit 1
fi

# Add the header to the stats file
echo -e "SampleName\tPairCount\tQCreadCountR1\tQCreadCountR2\tQCbaseCountR1\tQCbaseCountR2\tmergepairs\tmergepercent\tChainPairCount\tChainPercent\tGREMLINpass\tGREMLINpassPercent\tGREMLINfail\tNONTRUNCATEDSEQS\tNONTRUNCATEDpercentage" > STATS_${analysis}/stat_line_header

# Remove previous aggregated files if they exist
rm -f STATS_${analysis}/ALL_SAMPLES_STATS_LINES_HEAVY
rm -f STATS_${analysis}/ALL_SAMPLES_STATS_LINES_LIGHT

# Loop through samples with S1 to S82
for file in *_S{1..82}; do
  if [[ -d ${file} ]]; then  # Check if the directory exists
    echo "Processing ${file}..."

    # Append HEAVY chain data
    if [[ -f ${file}/clusMSA_resultsALL_${file}_AA_${analysis}/STAT_LINE_${file}_HEAVYchain ]]; then
      cat ${file}/clusMSA_resultsALL_${file}_AA_${analysis}/STAT_LINE_${file}_HEAVYchain | awk '{print "HEAVY", $0}' >> STATS_${analysis}/ALL_SAMPLES_STATS_LINES_HEAVY
    else
      echo "Warning: HEAVY chain file missing for ${file}" 1>&2
    fi

    # Append LIGHT chain data
    if [[ -f ${file}/clusMSA_resultsALL_${file}_AA_${analysis}/STAT_LINE_${file}_LIGHTchain ]]; then
      cat ${file}/clusMSA_resultsALL_${file}_AA_${analysis}/STAT_LINE_${file}_LIGHTchain | awk '{print "LIGHT", $0}' >> STATS_${analysis}/ALL_SAMPLES_STATS_LINES_LIGHT
    else
      echo "Warning: LIGHT chain file missing for ${file}" 1>&2
    fi
  else
    echo "Warning: Directory ${file} does not exist" 1>&2
  fi
done

# Combine header, HEAVY, and LIGHT chain data into a single file
cat STATS_${analysis}/stat_line_header STATS_${analysis}/ALL_SAMPLES_STATS_LINES_HEAVY STATS_${analysis}/ALL_SAMPLES_STATS_LINES_LIGHT > STATS_${analysis}/ALL_SAMPLES_STATS_LINES_BOTH

echo "Aggregation complete. Output saved in STATS_${analysis}/ALL_SAMPLES_STATS_LINES_BOTH"

