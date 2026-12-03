#!/usr/bin/env bash

echo -e "\n""\n""\033[42m=============== Gene annotation ==============\033[m"
echo -e "\033[42m======== $(date) ========\033[m""\n"

#---------
# Options
#---------

usage () {
echo ""
echo -e "\033[4;33m===== Bash script designed to annotate and extract nucleotide sequences of genes. =====\033[0m"
echo ""
echo "Options:"
echo "Usage: $0 -f FASTA file PATH -o OUTDIR PATH -p BLAST DB PATH -d DB_name"
echo " -h print help "
echo " -f FASTA file directory "
echo " -o OUTPUT directory "
echo " -p PATH to BLAST database"
echo " -d database name"
echo " Make BLASTn db: makeblastdb -in archivo.fa -dbtype nucl -out ./gen_db"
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

#-------------------------------------
#Loop para encontrar el gen
#-------------------------------------

echo -e "\n\033[1;36m========== Searching for gene ==========\033[0m\n"

shopt -s nullglob

for assembly in *.fa *.fasta *.fna; do
    ID=$(basename ${assembly} | cut -d '.' -f '1')

echo -e "##### ${ID} #####"

blastn -query ${assembly} \
       -db ${dirdb}/${db} \
       -outfmt "6 qseqid sstrand pident qcovs qstart qend evalue bitscore salltitles qseq" \
       -max_target_seqs 1 -max_hsps 1 \
       -perc_identity 70 -evalue 1e-10 \
       -num_threads 6 \
       -out ${dirout}/${ID}_gen_blastn_tmp.tsv

cat ${dirout}/${ID}_gen_blastn_tmp.tsv  | tr " " "_" > ${dirout}/${ID}_gen_blastn.tsv

awk '{print ">"$1"\n"$10}' ${dirout}/${ID}_gen_blastn.tsv > ${dirout}/${ID}_gen.fa

done

rm ${dirout}/*blastn_tmp.tsv

# -----------------------------------------------------
# Invertir secuencias en minus a su complemento inverso
# -----------------------------------------------------

for BLAST in ${dirout}/*_gen_blastn.tsv; do
    IDb=$(basename ${BLAST} | cut -d '_' -f '1')

for ens in ${dirout}/*.fa; do
    IDa=$(basename ${ens} | cut -d '_' -f '1')


awk '$2 == "minus" {print $1}' ${BLAST} > ${dirout}/${IDa}_minus_contigs.txt
awk '$2 == "plus" {print $1}' ${BLAST} > ${dirout}/${IDa}_plus_contigs.txt
if [[ ${IDb} == ${IDa} ]]; then
echo -e "If control: ${IDb} ${IDa}"
seqtk subseq ${ens} ${dirout}/${IDa}_minus_contigs.txt | seqtk  seq -r >  ${dirout}/${IDa}_assembly_minusplus.fa
seqtk subseq ${ens} ${dirout}/${IDa}_plus_contigs.txt >  ${dirout}/${IDa}_assembly_plus.fa


cat ${dirout}/${IDa}_assembly_minusplus.fa ${dirout}/${IDa}_assembly_plus.fa > ${dirout}/${IDa}-plus.fasta

                else
        continue
fi
done
done

rm -f ${dirout}/*_assembly_plus.fa
rm -f ${dirout}/*_assembly_minusplus.fa
rm -f ${dirout}/*_plus_contigs.txt
rm -f ${dirout}/*_minus_contigs.txt
rm -f ${dirout}/*_gen_blastn.tsv
rm -f ${dirout}/*_gen.fa

################################

echo -e "\n\033[1;36m========== Searching for gene plus ==========\033[0m\n"

shopt -s nullglob

for assembly in ${dirout}/*.fasta; do
    ID=$(basename ${assembly} | cut -d '.' -f '1')

echo -e "##### ${ID} #####"

blastn -query ${assembly} \
       -db ${dirdb}/${db} \
       -outfmt "6 qseqid sstrand pident qcovs qstart qend evalue bitscore salltitles qseq" \
       -max_target_seqs 1 -max_hsps 1 \
       -perc_identity 70 -evalue 1e-10 \
       -num_threads 6 \
       -out ${dirout}/${ID}_gen_blastn_tmp.tsv

cat ${dirout}/${ID}_gen_blastn_tmp.tsv  | tr " " "|" > ${dirout}/${ID}_blastn_tmp.tsv

awk '{print ">"$1"\n"$10}' ${dirout}/${ID}_blastn_tmp.tsv > ${dirout}/${ID}_gen.fa

awk '{print $1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6"\t"$7"\t"$8"\t"$9}' ${dirout}/${ID}_blastn_tmp.tsv \
> ${dirout}/${ID}_blastn_gen.tsv

cat ${dirout}/${ID}_blastn_gen.tsv  | tr "|" " " > ${dirout}/${ID}_gen_blastn.tsv

done

#--------------------------------------------------------------
# Concatenar archivos resultantes y eliminar los que no se usan
#--------------------------------------------------------------

rm ${dirout}/*tmp*
rm ${dirout}/*_blastn_gen.tsv

cd ${dirout}

for n in *_gen_blastn.tsv; do
    IDn=$(basename ${n} | cut -d '_' -f '1')

#Concatenar los archivos de información del alineamiento en uno solo por ID
cat ${n} > ${dirout}/${IDn}_info_align.tsv

sed -i '1i ID\tSentido\tIdentidad\tCobertura\tInicio\tFin\te-value\tbitscore\tReferencia' ${dirout}/${IDn}_info_align.tsv

done

######################################

for f in ${dirout}/*_info_align.tsv; do
    ename=$(basename ${f} | cut -d '_' -f '1')

echo -e "\n########## ${ename} ########## \n$(cat ${f})"
        done >> ${dirout}/Annotation_all.tsv

rm ${dirout}/*_info_align.tsv
rm ${dirout}/*-plus.fasta
rm ${dirout}/*_gen_blastn.tsv

echo -e "\033[5;32m######################################################################\033[0m"
echo -e "\033[5;32m========== Annotation of gene regions with BLASTx completed ==========\033[0m"
echo -e "\033[5;32m==================== $(date) ====================\033[0m"
echo -e "\033[5;32m######################################################################\033[0m"


