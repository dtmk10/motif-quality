reference=$1
bed_file=$2
out=$3

cat $2 | 
sed s/"^chr"//g | 
bedtools getfasta -fi $reference -bed stdin -fo $out