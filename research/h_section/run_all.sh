# Runs the main cases into d/
D=./dp2
for n in hv eq49 eq35 eq1; do ($D $n.tab bd 5000 1e-9 > d/bd_$n; $D $n.tab in 40000 3 40 > d/in_$n; [ $n = eq1 ] || $D $n.tab midorb .1 .2 40000 > d/mo_$n) & done; wait
echo A > d/DONE_A
$D eq49.tab ftle 12000 1 1000 > d/f_eq49; for n in eq35 hv eq1; do $D $n.tab ftle 8000 1 1000 > d/f_$n; done
for n in m0.03 m0.1 m0.3; do $D $n.tab ftle 2000 1 1000 > d/f_$n; done
echo B > d/DONE_B
