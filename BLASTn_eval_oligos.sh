#!/usr/bin/env bash

echo -e "\n""\n""\033[42m=============== Evaluación de oligos ==============\033[m"
echo -e "\033[42m=========== $(date) ==========\033[m""\n"

#---------
# Options
#---------

usage () {
echo ""
echo -e "\033[4;33m===== Bash script designed to compare oligonucleotides =====\033[0m"
echo ""
echo "Options:"
echo "Usage: $0 -f FASTA file PATH -o OUTDIR PATH -p BLAST DB PATH -d DB_name"
echo " -h print help "
echo " -f FASTA file directory "
echo " -o OUTPUT directory "
echo " -p PATH to BLAST database."
echo " -d database name"
echo ""
echo " Make BLASTn db: makeblastdb -in archivo.fa -dbtype nucl -out ./organism_db"
echo "";
        }

if [[ $# -eq 0 ]]; then
    usage
    exit 1
fi


while getopts ":hf:o:p:d:" opt; do
     case ${opt} in
h)
  usage; exit
;;
f)
  dirfa=${OPTARG}
;;
o)
  dirout=${OPTARG}
;;
p)
  dirdb=${OPTARG}
;;
d)
  db=${OPTARG}
;;
:)
  echo -e "\033[0;33mOption -${OPTARG} requires an argument.\033[0m"
exit
;;
\?)
  echo -e "\033[0;31mInvalid option -${OPTARG}.\033[0m"
exit 1
;;
     esac
  done

#
 if [[ ${dirfa} == ${dirout} ]]; then
     echo -e "\033[0;31mError: -f and -o cannot be the same PATH.\033[0m"
     exit 1
fi

#

if [[ -z ${dirfa} ]]; then
    echo -e "\033[0;33mError: Option -f is necesary.\033[0m"
    exit 1
fi

if [[ -z ${dirout} ]]; then
    echo -e "\033[0;33mError: Option -o is necesary.\033[0m"
    exit 1
fi

if [[ -z ${dirdb} ]]; then
    echo -e "\033[0;33mError: Option -p is necesary.\033[0m"
    exit 1
fi

if [[ -z ${db} ]]; then
    echo -e "\033[0;33mError: Option -d is necesary.\033[0m"
    exit 1
fi


mkdir -p ${dirout}
cd ${dirfa}

#-----------------------------------------
#Ejecutar BLASTn para evaluación de oligos
#-----------------------------------------

echo -e "db = ${db}"

echo -e "\n\033[1;36m========== Comparando oligos ==========\033[0m\n"

shopt -s nullglob

for e in *.fa *.fasta *.fna; do
    ID=$(basename ${e} | cut -d '.' -f '1')

echo -e "##### ${ID} #####"

blastn -task blastn-short \
       -dust no \
       -query ${e} \
       -db ${dirdb}/${db} \
       -num_threads 5 \
       -out ${dirout}/${ID}_results.tsv \
       -outfmt "6 qseqid sstrand pident qcovhsp mismatch bitscore evalue qstart qend salltitles"

#-max_target_seqs 30 -max_hsps 30

#Información del alineamiento

sed -i '1i Contig\tSentido\t%Identidad\t%Cobertura\tMismatch\tBitscore\te_value\tRef_Start\tRef_end\tSec_ref' ${dirout}/${ID}_results.tsv 

done

#---------------------------------------

for file in ${dirout}/*_results.tsv; do
    ename=$(basename ${file} | cut -d '_' -f '1')
echo -e "\n########## ${ename} ########## \n$(cat ${file})"

   done >> ${dirout}/Info_Oligos.tsv

rm ${dirout}/*_results.tsv


echo -e "############################################" "\n"
echo -e   "\t" ===== Fin: $(date) =====  "\n"
echo -e "############################################"  "\n"
