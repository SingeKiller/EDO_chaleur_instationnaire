set terminal png size 1200,800
set output '../resultats/comparaison_ité_sol.png'

set multiplot layout 2,3 title "Equation de chaleur  Comparaison Equation Itérative/Solveur"

# Les fichiers exportés commencent par une ligne d'en-tête ("x\tu(x)").
# On saute cette première ligne pour que gnuplot lise bien des colonnes numériques.
set datafile commentschars "#"

# Graphique 1 : Equation Itérative alpha=0.5
set title "Equation Itérative (alpha = 0.5)"
set xlabel "x"
set ylabel "u(x)"
set grid

plot '../resultats/condition_initiale.dat' every ::1 w l lw 2 title 'Condition initiale', \
     '../resultats/Equation_chaleur_iterative_alpha_0.50.dat' every ::1 w l lw 2 title 'Solution numérique'

# Graphique 2 : Equation Itérative alpha=1.0
set title "Equation Itérative (alpha = 1.0)"
plot '../resultats/condition_initiale.dat' every ::1 w l lw 2 title 'Condition initiale', \
     '../resultats/Equation_chaleur_iterative_alpha_1.00.dat' every ::1 w l lw 2 title 'Solution numérique'

# Graphique 5 : Equation Itérative alpha=1.5
set title "Equation Itérative (alpha = 1.5)"
plot '../resultats/condition_initiale.dat' every ::1 w l lw 2 title 'Condition initiale', \
     '../resultats/Equation_chaleur_iterative_alpha_1.50.dat' every ::1 w l lw 2 title 'Solution numérique'

# Graphique 3 : Equation 1D alpha=0.5
set title "Equation 1D (alpha = 0.5)"
plot '../resultats/condition_initiale.dat' every ::1 w l lw 2 title 'Condition initiale', \
     '../resultats/Equation_chaleur_1D_alpha_0.50.dat' every ::1 w l lw 2 title 'Solution numérique'

# Graphique 4 : Equation 1D alpha=1.0
set title "Equation 1D (alpha = 1.0)"
plot '../resultats/condition_initiale.dat' every ::1 w l lw 2 title 'Condition initiale', \
     '../resultats/Equation_chaleur_1D_alpha_1.00.dat' every ::1 w l lw 2 title 'Solution numérique'

# Graphique 7 : Equation 1D alpha=1.5
set title "Equation 1D (alpha = 1.5)"
plot '../resultats/condition_initiale.dat' every ::1 w l lw 2 title 'Condition initiale', \
     '../resultats/Equation_chaleur_1D_alpha_1.50.dat' every ::1 w l lw 2 title 'Solution numérique'


unset multiplot
