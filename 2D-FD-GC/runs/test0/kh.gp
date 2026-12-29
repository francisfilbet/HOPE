# Instabilite de Kelvin-Helmholtz (test 0, 2D-FD-GC) : figures pour la documentation HOPE
#   rho(0,x,y) = sin y + 0.05 sin(y/2) cos(kx x), kx = 2 pi / 12, sur [0,12] x [0,2 pi], periodique en x
#
# usage, depuis ce dossier :
#   gnuplot kh.gp
#   gnuplot -e "out='../../../_Documentation/figures'" kh.gp
#
# Sorties (PNG) :
#   fd_kh_cons.png   variation relative de l'energie, charge totale (nulle a t = 0)
#   fd_kh_norms.png  variations relatives de ||rho||_2 et ||rho||_4
#   fd_kh_rho.png    densite a six instants
#
# Fichiers lus :
#   Evolution.out  t, masse (charge totale), 1/2 int phi rho, 1/2 ||U||^2, ||rho||_2, ||rho||_4,
#                  max rho, min rho, puis trois quantites de controle sur la vitesse
#   rho<num>.vtk   x, y, rho ; un bloc par ligne du maillage ; t = dtdiag * num

if (!exists("out")) out = "."
dtdiag = 2.                     # periode des diagnostics (data.dat)

# ------------------------------------------------------------------ couleurs HOPE
c_dark  = "#1f4e8c"     # bleu du site
c_mid   = "#7ea6dc"     # bleuet
c_teal  = "#2b7a98"     # bleu-turquoise (accent secondaire)
c_grid  = "#e2e5e9"
c_text  = "#1f2328"

# palette divergente (rho change de signe) : bleu nuit < 0, blanc en 0, turquoise > 0
set palette defined (-1 "#1f4e8c", -0.5 "#7ea6dc", 0 "#f8f9fa", 0.5 "#7dbcc8", 1 "#1f6f80")
set palette maxcolors 0

# courbes : affichees en demi-largeur de page (~8 cm) ; police ~6.5 pt une fois imprimee,
# cadres alignes d'une figure a l'autre
set terminal pngcairo size 900,680 enhanced font "Helvetica,24" linewidth 2
set lmargin at screen 0.16; set rmargin at screen 0.95; set bmargin at screen 0.15; set tmargin at screen 0.91
set border lc rgb c_text
set grid lc rgb c_grid lw 1 dt 1
# legende sur une ligne, centree au-dessus du cadre, dessinee a la main (la legende de gnuplot
# ne tient pas sur une ligne avec des marges fixes) : KN entrees, KT titres, KC couleurs, KD tirets
unset key
keyline = 'unset label; unset arrow; kw = 0.; do for [i=1:KN] { kw = kw + 0.08 + strlen(KT[i])*0.014 }; '. \
          'kx = 0.5 - kw/2.; do for [i=1:KN] { '. \
          'set arrow i from screen kx, screen 0.965 to screen kx+0.045, screen 0.965 nohead lw 2 dt KD[i] lc rgb KC[i] front; '. \
          'set label i KT[i] at screen kx+0.055, screen 0.965 left font ",20"; kx = kx + 0.08 + strlen(KT[i])*0.014 }'
set xlabel "t"
set xrange [0:50]
set xtics 10

# valeurs initiales
stats "Evolution.out" every ::0::0 using 3 nooutput; E0  = STATS_max
stats "Evolution.out" every ::0::0 using 5 nooutput; L20 = STATS_max
stats "Evolution.out" every ::0::0 using 6 nooutput; L40 = STATS_max

# ------------------------------------------------------------------ 1. conservation
# la charge totale est nulle a t = 0 : erreur absolue, en unites de 10^{-2}
set output out."/fd_kh_cons.png"
set ylabel "error (10^{-3})"
set format y "%g"
set ytics 1
set yrange [*:*]
set ytics nomirror
array KT = ["energy", "total charge (10^{-2})"]
array KC = [c_teal, c_mid]
array KD = [1, 2]
KN = 2
eval keyline
plot "Evolution.out" using 1:(($3-E0)/E0*1e3) with lines lw 2 lc rgb c_teal title "energy", \
     ""              using 1:($2*100) with lines lw 2 dt 2 lc rgb c_mid title "total charge"

# ------------------------------------------------------------------ 2. normes de rho
set output out."/fd_kh_norms.png"
set ylabel "relative variation (%)"
set ytics autofreq
array KT = ["‖ρ‖_{L^2}", "‖ρ‖_{L^4}"]
array KC = [c_dark, c_teal]
array KD = [1, 1]
KN = 2
eval keyline
plot "Evolution.out" using 1:(($5-L20)/L20*100) with lines lw 2 lc rgb c_dark title "L2", \
     ""              using 1:(($6-L40)/L40*100) with lines lw 2 lc rgb c_teal title "L4"

# ------------------------------------------------------------------ 3. densite dans (x, y)
steps = "0000 0005 0008 0010 0015 0025"   # rho<num>.vtk a t = 2 num : t = 0, 10, 16, 20, 30, 50

# echelle de couleur symetrique, commune aux six instants
fm = 0.
do for [k in steps] {
    stats "rho".k.".vtk" using (abs($3)) nooutput
    fm = (STATS_max > fm) ? STATS_max : fm
}

# grille 2 x 3 : affichee en pleine largeur (~17 cm) ; police ~6.5 pt une fois imprimee ;
# hauteur choisie pour garder le rapport 2 pi / 12 du domaine
set terminal pngcairo size 1500,760 enhanced font "Helvetica,21" linewidth 1.6
unset lmargin; unset rmargin; unset bmargin; unset tmargin
set output out."/fd_kh_rho.png"
unset key; unset label; unset arrow
unset grid
set view map
set pm3d map interpolate 0,0 corners2color c1
set cbrange [-fm:fm]
# pas d'echelle de couleur (palette divergente : bleu < 0, blanc = 0, turquoise > 0)
unset colorbox
set xrange [0:12]
set yrange [0:2*pi]
xt_lab   = 'set xtics ("" 3, "6" 6, "" 9)'
xt_nolab = 'set xtics ("" 3, "" 6, "" 9)'
yt_lab   = 'set ytics ("0" 0, "{/Symbol p}" pi, "2{/Symbol p}" 2*pi)'
yt_nolab = 'set ytics ("" 0, "" pi, "" 2*pi)'

set multiplot layout 2,3 margins screen 0.075, screen 0.985, screen 0.13, screen 0.92 spacing screen 0.035, screen 0.12
i = 0
do for [k in steps] {
    i = i + 1
    set title sprintf("t = %g", dtdiag*k) offset 0,-0.4
    # titres d'axes seulement sur la colonne de gauche et la rangee du bas
    if (i == 1 || i == 4) { set ylabel "y" offset -0.8,0; eval yt_lab } else { unset ylabel; eval yt_nolab }
    if (i >= 4) { set xlabel "x" offset 0,0.4; eval xt_lab } else { unset xlabel; eval xt_nolab }
    splot "rho".k.".vtk" using 1:2:3 with pm3d notitle
}
unset multiplot
set output
