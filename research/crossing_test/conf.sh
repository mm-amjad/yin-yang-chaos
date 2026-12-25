# conf.sh m l s kind(A|B): rerun of the first 40 apparent failures for 10,000 s at tolerance 1e-12
k=$1_$2_$3; [ -s run/$k ] || exit 0; [ -e conf/$k.$4 ] && exit 0
if [ $4 = A ]; then awk '$2<3*log(1000)&&$3>0{print $1}' run/$k; else awk '$2>=3*log(1000)&&$3==0{print $1}' run/$k; fi | head -40 > li_$k.$4
[ -s li_$k.$4 ] || { : > conf/$k.$4; exit 0; }
./split $1 $2 $3 1000 10000 1e-12 1 li_$k.$4 > tc_$k.$4 && mv tc_$k.$4 conf/$k.$4
