set terminal png size 1200,600
set output '../resultats/solutions_differents_N.png'

set multiplot layout 2,3 title "Solutions equation chaleur pour N = 32*2^i"

set xlabel "x"
set ylabel "u(x,T)"
set grid

# N = 32
set title "N = 32"
plot \
	'../resultats/solution_n32.dat' every ::1 w l lw 2 title 'Tridiagonal', \
	'../resultats/solution_dense_n32.dat' every ::1 w l lw 2 title 'Dense'

# N = 64
set title "N = 64"
plot \
	'../resultats/solution_n64.dat' every ::1 w l lw 2 title 'Tridiagonal', \
	'../resultats/solution_dense_n64.dat' every ::1 w l lw 2 title 'Dense'
# N = 128
set title "N = 128"
plot \
	'../resultats/solution_n128.dat' every ::1 w l lw 2 title 'Tridiagonal', \
	'../resultats/solution_dense_n128.dat' every ::1 w l lw 2 title 'Dense'

# N = 256
set title "N = 256"
plot \
	'../resultats/solution_n256.dat' every ::1 w l lw 2 title 'Tridiagonal', \
	'../resultats/solution_dense_n256.dat' every ::1 w l lw 2 title 'Dense'
# N = 512
set title "N = 512"
plot \
	'../resultats/solution_n512.dat' every ::1 w l lw 2 title 'Tridiagonal', \
	'../resultats/solution_dense_n512.dat' every ::1 w l lw 2 title 'Dense'

# N = 1024
set title "N = 1024"
plot \
	'../resultats/solution_n1024.dat' every ::1 w l lw 2 title 'Tridiagonal'



unset multiplot
