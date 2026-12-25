# First run of one case
[ -s run/$1_$2_$3 ] || { ./split $1 $2 $3 1000 1000 1e-10 1 > tmp_$1_$2_$3 && mv tmp_$1_$2_$3 run/$1_$2_$3; }
