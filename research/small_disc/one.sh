# One case with hypk
export MR=$1 LR=$2 OMP_NUM_THREADS=1; k=$5; f=n_$1_$2_$3.txt
[ -s $f ] || timeout 60 python3 setup.py $3 $f > s_$1_$2_$3.txt 2>/dev/null || { echo "$1 $2 $3 $5 nosetup"; exit; }
timeout 200 ./hypk $f $4 $k > r_$1_$2_$3_$k.txt; echo "$1 $2 $3 $k $(cat s_$1_$2_$3.txt) $(python3 -c "
import numpy as np
L=open('r_$1_$2_$3_$k.txt').read().split(chr(10))[:-1]
A=np.array([l.split() for l in L if l!='fail' and len(l.split())==8],float);s1,t1,t2,d=A[:,3],A[:,5],A[:,6],A[:,7]
h=(s1*np.sin(t1/2)<=1)|(s1**2*np.tan(t1/2)*np.tan(t2/2)<1)
print('n',len(A),'of',len(L),'B%.4f'%h.mean(),'logs%.2f'%np.log(s1).mean(),'det%.0e'%d.max())")"
