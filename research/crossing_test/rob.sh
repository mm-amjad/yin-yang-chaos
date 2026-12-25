# rob.sh m l s T tol
o=rob/$1_$2_$3_$4_$5; [ -s $o ] || { ./split $1 $2 $3 1000 $4 $5 1 > $o.tmp && mv $o.tmp $o; }
