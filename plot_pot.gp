set terminal pngcairo enhanced size 720, 480

set output "potential.png"

set title "H2+(R=5.0 a.u)  zeroth order KH-potential (α_0=2.5, omega=0.2)"

set xlabel "x (a.u.)"
set ylabel "V (a.u.)"

set xrange [-12:12]

set key bottom

pl 'potential_Lab.dat' u 1:2 w l lw 2 t "V(x)",\
'potential_KH.dat' u 1:2 w l lw 2 t "V_{KH}(x,α_0)"
