# Instabilite diocotron dans un carre (test 1, 2D-FD-GC) : figures pour la documentation HOPE
#   rho(0,x,y) = (1 + 1e-2 cos 7 theta) exp(-4 (r - 6.5)^2) 1_{5 <= r <= 8}, carre [-24,24]^2, Dirichlet
#
# usage, depuis ce dossier :
#   gnuplot square.gp
#   gnuplot -e "out='../../../_Documentation/figures'" square.gp
#
# Sorties (PNG) :
#   fd_square_cons.png   variations relatives de la masse et de l'energie
#   fd_square_norms.png  variations relatives de ||rho||_2 et ||rho||_4
#   fd_square_rho.png    densite a six instants (zoom sur [-10,10]^2)
#
# Fichiers lus :
#   Evolution.out  t, masse, moment d'ordre 2, energie 1/2 int phi rho, ||rho||_2, ||rho||_4,
#                  ||U||_2, max |U|, min rho
#   rho<num>.vtk   x, y, rho (un point sur deux) ; un bloc par ligne ; -1e12 hors du domaine ;
#                  t = dtdiag * num

if (!exists("out")) out = "."
dtdiag = 1.                     # periode des diagnostics (data.dat)
tmax   = 50.                    # temps final (data.dat)

# ------------------------------------------------------------------ couleurs HOPE
c_dark  = "#1f4e8c"     # bleu du site
c_mid   = "#7ea6dc"     # bleuet
c_teal  = "#2b7a98"     # bleu-turquoise (accent secondaire)
c_grid  = "#e2e5e9"
c_text  = "#1f2328"

# palette sequentielle (rho >= 0) : blanc en 0, bleu fonce au maximum
set palette defined (0 "#f8f9fa", 0.3 "#a6d4ea", 0.65 "#7ea6dc", 1 "#1f4e8c")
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
set xrange [0:tmax]
set xtics 10

# valeurs initiales
stats "Evolution.out" every ::0::0 using 2 nooutput; M0  = STATS_max
stats "Evolution.out" every ::0::0 using 4 nooutput; E0  = STATS_max
stats "Evolution.out" every ::0::0 using 5 nooutput; L20 = STATS_max
stats "Evolution.out" every ::0::0 using 6 nooutput; L40 = STATS_max

# ------------------------------------------------------------------ 1. conservation
set output out."/fd_square_cons.png"
set ylabel "relative error (10^{-3})"
set format y "%g"
set ytics autofreq
set yrange [*:*]
set ytics nomirror
array KT = ["mass", "energy"]
array KC = [c_dark, c_teal]
array KD = [1, 1]
KN = 2
eval keyline
plot "Evolution.out" using 1:(($2-M0)/M0*1e3) with lines lw 2 lc rgb c_dark title "mass", \
     ""              using 1:(($4-E0)/E0*1e3) with lines lw 2 lc rgb c_teal title "energy"

# ------------------------------------------------------------------ 2. normes de rho
set output out."/fd_square_norms.png"
set ylabel "relative variation (%)"
undefine KT KC KD
array KT = ["‖ρ‖_{L^2}", "‖ρ‖_{L^4}"]
array KC = [c_dark, c_teal]
array KD = [1, 1]
KN = 2
eval keyline
plot "Evolution.out" using 1:(($5-L20)/L20*100) with lines lw 2 lc rgb c_dark title "L2", \
     ""              using 1:(($6-L40)/L40*100) with lines lw 2 lc rgb c_teal title "L4"

# ------------------------------------------------------------------ 3. densite dans (x, y)
steps = "0000 0020 0025 0030 0035 0050"   # rho<num>.vtk a t = num : t = 0, 20, 25, 30, 35, 50
zoom  = 10.                                # fenetre [-zoom, zoom]^2 autour de l'anneau

# echelle de couleur commune aux six instants, de 0 au maximum
fm = 0.
do for [k in steps] {
    stats "rho".k.".vtk" using ($3 > -1e11 ? $3 : 0) nooutput
    fm = (STATS_max > fm) ? STATS_max : fm
}

# grille 2 x 3 : affichee en pleine largeur (~17 cm) ; police ~6.5 pt une fois imprimee ;
# panneaux carres (domaine carre)
set terminal pngcairo size 1500,1100 enhanced font "Helvetica,21" linewidth 1.6
unset lmargin; unset rmargin; unset bmargin; unset tmargin
set output out."/fd_square_rho.png"
unset key; unset label; unset arrow
unset grid
set view map
set pm3d map interpolate 0,0 corners2color c1
set cbrange [0:fm]
# pas d'echelle de couleur (palette sequentielle : blanc = 0, bleu fonce = maximum)
unset colorbox
set xrange [-zoom:zoom]
set yrange [-zoom:zoom]
xt_lab   = 'set xtics ("-5" -5, "0" 0, "5" 5)'
xt_nolab = 'set xtics ("" -5, "" 0, "" 5)'
yt_lab   = 'set ytics ("-5" -5, "0" 0, "5" 5)'
yt_nolab = 'set ytics ("" -5, "" 0, "" 5)'

set multiplot layout 2,3 margins screen 0.075, screen 0.985, screen 0.10, screen 0.95 spacing screen 0.035, screen 0.08
i = 0
do for [k in steps] {
    i = i + 1
    set title sprintf("t = %g", dtdiag*k) offset 0,-0.4
    # titres d'axes seulement sur la colonne de gauche et la rangee du bas
    if (i == 1 || i == 4) { set ylabel "y" offset -0.8,0; eval yt_lab } else { unset ylabel; eval yt_nolab }
    if (i >= 4) { set xlabel "x" offset 0,0.4; eval xt_lab } else { unset xlabel; eval xt_nolab }
    splot "rho".k.".vtk" using 1:2:($3 > -1e11 ? ($3 > 0 ? $3 : 0) : NaN) with pm3d notitle
}
unset multiplot
set output
