# Runs dirl at one energy
s=$1; [ -s h_$s.txt ] || python3 setup.py $s h_$s.txt >/dev/null; [ -s e_$s.txt ] || python3 ecurve.py $s e_$s.txt > /dev/null; echo "s $s $(timeout 100 ./dirl h_$s.txt e_$s.txt 20000 64)"
