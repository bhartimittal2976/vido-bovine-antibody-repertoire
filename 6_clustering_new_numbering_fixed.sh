#!/bin/bash 
# Fasta input with Path 
pathFile=$1 
file=$(basename $pathFile) 
filename=${file%%.*} 
## Percent identity for clusters 
#identity=0.94 
analysis=$2 
identity=$3 
# Get just identity percentage without "0." as don't want to have this as an extension to the folderer 
pct="${identity##*.}" 
echo "Identity= ${identity}" 
start=`echo \
 awk '{print strftime("%d-%m-%y %H-%M-%S",systime());}'` 
echo "STARTtime1 clustering prep  ${start}" 
mkdir ClusterAnimal_${filename}_${analysis}_${pct}pct 
cd ClusterAnimal_${filename}_${analysis}_${pct}pct 
##Add size to fasta headers - as required by USEARCH abundance sort 
cat ${pathFile} | fasta-tabular | sort -k2 | awk '{count[$2]++} END {for (word in count) print word, count[word]}' > temp1_${filename} 
cat ${pathFile} | fasta-tabular | sort -k2 | awk '{print $2, $1}' > temp2_${filename} 
join <(sort -k1,1 temp2_${filename}) <(sort -k1,1 temp1_${filename}) | awk '{print $2, $1, $3}' | sort -k3nr | awk '{print ">"$1";size="$3"\n"$2}' > sequences.sizesorted_${filename} 
grep '>' sequences.sizesorted_${filename} | sed 's/>//g' > sequences.ids_${filename} 
stage2=`echo \
 awk '{print strftime("%d-%m-%y %H-%M-%S",systime());}'` 
echo "STARTtime2 primary clustering ${stage2}" 
echo "PRIMARY CLUSTERING  ${file} ${filename}" 
##Cluster with USEARCH using abundance sort and seq id 94% (heavy) and 80% (light; doesnt cluster short seqs though) 
#usearchPath="/mnt/lustre/RDS-live/mittal/miniconda3/bin" 
usearch11.0.667_i86linux64 -cluster_fast sequences.sizesorted_${filename} \
 -sort size \
 -id ${identity} \
 -centroids centroids_${filename}.fasta \
 -uc sequences_${filename}.uc 
###WANT TO OUTPUT STATS ON CLUSTERS SO CAN SEE % OF SINGLET CLUSTERS PER SAMPLE SO CAN GET A FEEL FOR LARGEST CLUSTER IN COMPARISON 
awk '{FS = "\t"} {OFS = "\t"} {if ($1 == "H") {print $10, $9}}' sequences_${filename}.uc | 
 awk '{FS = "\t"} {OFS = "\t"} {x=$1;$1="";a[x]=a[x]$0}END{for(x in a)print x,a[x]}' | 
 awk 'BEGIN{FS = "\t"} {print NF-1, $0}' | 
 sort -k1nr > temp_${filename} 
awk 'BEGIN{FS = "\t"} {print NR, $0}' temp_${filename} > clustersizes_ALL_${filename} 
#Generate cluster sizes file which also includes singletons 
awk '{$1=""; $2=""; print $0}' clustersizes_ALL_${filename} | 
 tr ' ' '\n' | 
 sed '/^$/d' | 
 sed 's/>//g' | 
 grep -vFf - sequences.ids_${filename} | 
 awk '{print NF, $0}' | 
 cat <(awk '{$1=""; print $0}' clustersizes_ALL_${filename} | 
 awk '{$1=$1}1') - | 
 awk '{print NR, $0}' > clustersizes_ALL_plusSingletons_${filename} 
stage3=`echo \
 awk '{print strftime("%d-%m-%y %H-%M-%S",systime());}'` 
echo "STARTtime3 generate new numbering  ${stage3}" 
#Generate and add the new numbering scheme (so the file starts with NEWscheme \t OLDscheme \t Clussize \t seqIDs Assign number so all clusters of the same size have the same number. Probably generate simpler using sort, uniq 
#and then join or something? 
#ASSIGN THE CLUSTER NUMBER (NUMBER FOR EACH UNIQUE SIZE, i.e cluster 1 assigned to all clusters of size X). 
awk '{if ($2>1) {print $2, $1}}' clustersizes_ALL_plusSingletons_${filename} | 
 sort -nk1,1 | 
 awk '{FS = " "} {OFS = "\t"} {x=$1;$1="";a[x]=a[x]$0}END{for(x in a)print x,a[x]}' | 
 sort -nrk1,1 | 
 awk '{$1=""; print NR, $0}' | 
 awk '{for (i=2; i<=NF; i++) {print $1, $i}}' | 
 awk '{print $2, $1}' | 
 sort -k1,1 > JOIN1a_clus 
SingletonClusterNumber=`sort -nk1,1 JOIN1a_clus | 
 tail -n 1 | 
 awk '{print $2+1}'` 
awk -v SingletonClusterNumber="$SingletonClusterNumber" '{if ($2==1) {print $1, SingletonClusterNumber}}' clustersizes_ALL_plusSingletons_${filename} > JOIN1a_sing 
stage4=`echo \
 awk '{print strftime("%d-%m-%y %H-%M-%S",systime());}'` 
echo "STARTtime4 generate new numbering  ${stage4}" 
#How many cluster are there of size X. Cluster is number Y of X. NOTE THAT THIS ONLY PICKS OUT NON SINLGETONS ANS SCREWS UP THE JOIN LATER. DO SOMETHING SIMILAR TO ABOVE. 
#ASSIGN: CLUSTER SIZE X OF Y FOR EACH CLUSTER NUMBER i.e. 1.2 and 2.2 
awk '{if ($2>1) {print $2, $1}}' clustersizes_ALL_plusSingletons_${filename} | 
 sort -nk1,1 | 
 awk '{FS = " "} {OFS = "\t"} {x=$1;$1="";a[x]=a[x]$0}END{for(x in a)print x,a[x]}' | 
 awk '{$1=""; 
print NF-1, $0}' | 
 awk '{for (i=1; i<=NF; i++) {print i-1, $1, $i}}' | 
 awk '{if ($1!=0) {print $0}}' | 
 awk '{print $3, $1 "." $2}' > JOIN2a_clus 
SingletonFrequency=`awk '{if ($2==1) {print $2, $1}}' clustersizes_ALL_plusSingletons_${filename} | 
 awk 'END {print NR}'` 
awk '{if ($2==1) {print $2, $1}}' clustersizes_ALL_plusSingletons_${filename} | 
 awk -v SingletonFrequency="$SingletonFrequency" '{print $2, NR "." SingletonFrequency}' > JOIN2a_sing 
stage5=`echo \
 awk '{print strftime("%d-%m-%y %H-%M-%S",systime());}'` 
echo "STARTtime5 generate new numbering  ${stage5}" 
#CDRH3 length of the centroid 
# >>>>> BEGIN patched section (portable: strip grep group separators) <<<<<
awk '{if ($2>1) {print $3}}' clustersizes_ALL_plusSingletons_${filename} | 
 grep -A 1 -Ff - sequences.sizesorted_${filename} | 
 sed '/^--$/d' | 
 fasta-tabular | 
 awk '{print $1, length($2)}' > JOIN3a_clus 
awk '{if ($2==1) {print $3}}' clustersizes_ALL_plusSingletons_${filename} | 
 grep -A 1 -Ff - sequences.sizesorted_${filename} | 
 sed '/^--$/d' | 
 fasta-tabular | 
 awk '{print $1, length($2)}' > JOIN3a_sing 
# <<<<< END patched section <<<<<
wait 
stage6=`echo \
 awk '{print strftime("%d-%m-%y %H-%M-%S",systime());}'` 
echo "STARTtime6 generate new numbering  ${stage6}" 
#JOIN ALL THE PARTS OF THE NEW NUMBER TOGETHER 
join <(sort -k1,1 JOIN1a_clus) <(sort -k1,1 JOIN2a_clus) | 
 join <(sort -k1,1 -) <(sort -k1,1 clustersizes_ALL_plusSingletons_${filename}) > JOIN4a_clus 
awk '{print $5, $0}' JOIN4a_clus | 
 join <(sort -k1,1 JOIN3a_clus) <(sort -k1,1 -) | 
 awk '{$1=""; print $3, $4 "_" $5 "_" $6 "_" $2, $0}' | 
 awk '{$3=""; $4=""; $5=""; $6=""; print $0}' > JOIN5a_clus 
stage7=`echo \
 awk '{print strftime("%d-%m-%y %H-%M-%S",systime());}'` 
echo "STARTtime7 generate new numbering  ${stage7}" 
join <(sort -k1,1 JOIN1a_sing) <(sort -k1,1 JOIN2a_sing) | 
 join <(sort -k1,1 -) <(sort -k1,1 clustersizes_ALL_plusSingletons_${filename}) > JOIN4a_sing 
awk '{print $5, $0}' JOIN4a_sing | 
 join <(sort -k1,1 JOIN3a_sing) <(sort -k1,1 -) | 
 awk '{$1=""; print $3, $4 "_" $5 "_" $6 "_" $2, $0}' | 
 awk '{$3=""; $4=""; $5=""; $6=""; print $0}' > JOIN5a_sing 
stage8=`echo \
 awk '{print strftime("%d-%m-%y %H-%M-%S",systime());}'` 
echo "STARTtime8 generate new numbering  ${stage8}" 
cat JOIN5a_clus JOIN5a_sing | 
 sort -nk1,1 > clustersizes_ALL_plusSingletons_${filename}_NewNumbering 
END=`echo \
 awk '{print strftime("%d-%m-%y %H-%M-%S",systime());}'` 
echo "END generate new numbering  ${END}" 

