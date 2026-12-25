# One energy: 1,000 starts, then repeats regular orbits that cross for 10,000 s at tolerance 1e-12
s=$(python3 -c "print(repr((1+$1/9.81)/2))"); [ -s run/$1 ] || ../crossing_test/split 1 1 $s 1000 1000 1e-10 2 > run/$1
[ -e conf/$1 ] && exit 0
awk '$2<3*log(1000)&&$3>0{print $1}' run/$1 > li_$1; if [ -s li_$1 ]; then ../crossing_test/split 1 1 $s 1000 10000 1e-12 2 li_$1 > tc_$1 && mv tc_$1 conf/$1; else : > conf/$1; fi
