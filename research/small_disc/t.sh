# One case with hypt
export MR=$1 LR=$2; f=n_$1_$2_$3.txt; [ -s $f ] || python3 setup.py $3 $f >/dev/null; timeout $5 ./hypt $f 100000 $4 > t_$1_$2_$3_$4.txt
