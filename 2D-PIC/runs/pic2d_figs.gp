# Figures des tests 2D-PIC pour la documentation HOPE, memes palettes et memes formats que 2D-FD-GC.
#
# A appeler depuis le script figures.gp de chaque dossier de test, qui definit :
#   name    prefixe des PNG (pic2d_<name>_*.png)
#   tmax    temps final ; xstep : pas des graduations en t
#   steps   numeros des six fichiers rho<num>.vtk a montrer (convertis par ../vtk2gp.py)
#   dtdiag  periode des diagnostics (data.dat) : rho<num> est au temps dtdiag * num
#   xwin, ywin  fenetre [-xwin, xwin] x [-ywin, ywin] montree ; ystep : graduations en y
#   border  bord trace : "disk" (rayon r0), "D" (section en D de taille r0) ou "none"
#   hpx, bmg, tmg, vsp  hauteur de l'image et marges de la grille 2 x 3
#   out     dossier de sortie (defaut : dossier courant)
#
# Sorties :
#   pic2d_<name>_cons.png   variations relatives de la masse, de l'energie cinetique et du moment magnetique
#   pic2d_<name>_energy.png variations relatives de l'energie electrique et de l'energie totale
#   pic2d_<name>_rho.png    densite a six instants (grille 2 x 3)
#
# e.out : 1 temps, 2 masse, 3-4 moment, 5 energie cinetique, 6 energie electrique 1/2 int |E|^2,
#         7 moment magnetique, 8 energie totale, 9 energie totale avec 1/2 int rho phi, 10 int phi^2

if (!exists("out")) out = "."

c_dark  = "#1f4e8c"     # bleu du site
c_mid   = "#7ea6dc"     # bleuet
c_teal  = "#2b7a98"     # bleu-turquoise
c_grid  = "#e2e5e9"
c_text  = "#1f2328"

# courbes : affichees en demi-largeur de page (~8 cm) ; police ~6.5 pt une fois imprimee
set terminal pngcairo size 900,680 enhanced font "Helvetica,24" linewidth 2
set lmargin at screen 0.16; set rmargin at screen 0.95; set bmargin at screen 0.15; set tmargin at screen 0.91
set border lc rgb c_text
set grid lc rgb c_grid lw 1 dt 1
unset key
keyline = 'unset label; unset arrow; kw = 0.; do for [i=1:KN] { kw = kw + 0.08 + strlen(KT[i])*0.014 }; '. \
          'kx = 0.5 - kw/2.; do for [i=1:KN] { '. \
          'set arrow i from screen kx, screen 0.965 to screen kx+0.045, screen 0.965 nohead lw 2 dt KD[i] lc rgb KC[i] front; '. \
          'set label i KT[i] at screen kx+0.055, screen 0.965 left font ",20"; kx = kx + 0.08 + strlen(KT[i])*0.014 }'
set xlabel "t"
set xrange [0:tmax]
set xtics xstep
set format y "%g"

stats "e.out" every ::0::0 using 2 nooutput; M0  = STATS_max
stats "e.out" every ::0::0 using 5 nooutput; K0  = STATS_max
stats "e.out" every ::0::0 using 6 nooutput; W0  = STATS_max
stats "e.out" every ::0::0 using 7 nooutput; MU0 = STATS_max
stats "e.out" every ::0::0 using 8 nooutput; E0  = STATS_max

# ------------------------------------------------------------------ 1. masse, energie cinetique, mu
set output out."/pic2d_".name."_cons.png"
set ylabel "relative variation (%)"
array KT = ["mass", "kinetic energy", "magnetic moment"]
array KC = [c_dark, c_mid, c_teal]
array KD = [1, 1, 2]
KN = 3
eval keyline
plot "e.out" using 1:(($2-M0)/M0*100)   with lines lw 2 lc rgb c_dark title "M", \
     ""      using 1:(($5-K0)/K0*100)   with lines lw 2 lc rgb c_mid  title "K", \
     ""      using 1:(($7-MU0)/MU0*100) with lines lw 2 dt 2 lc rgb c_teal title "mu"

# ------------------------------------------------------------------ 2. energies electrique et totale
set output out."/pic2d_".name."_energy.png"
undefine KT KC KD
array KT = ["electric energy", "total energy"]
array KC = [c_dark, c_teal]
array KD = [1, 1]
KN = 2
eval keyline
plot "e.out" using 1:(($6-W0)/W0*100) with lines lw 2 lc rgb c_dark title "W", \
     ""      using 1:(($8-E0)/E0*100) with lines lw 2 lc rgb c_teal title "E"

# ------------------------------------------------------------------ 3. densite (grille 2 x 3)
# palette sequentielle du 2D (rho >= 0) : blanc en 0, bleu fonce au maximum
set palette defined (0 "#f8f9fa", 0.3 "#a6d4ea", 0.65 "#7ea6dc", 1 "#1f4e8c")
set palette maxcolors 0

fm = 0.
do for [k in steps] {
    stats "rho".k.".dat" using ($3 == $3 ? $3 : 0) nooutput
    fm = (STATS_max > fm) ? STATS_max : fm
}

# bord du domaine (disque de rayon r0, ou section en D de taille r0)
if (border eq "disk") {
    set table $Bord
    plot sample [s=0:2*pi] '+' using (r0*cos(s)):(r0*sin(s)) with table
    unset table
}
if (border eq "D") {
    set table $Bord
    plot sample [s=0:2*pi] '+' using (r0*cos(s+asin(0.416)*sin(s))):(1.66*r0*sin(s)) with table
    unset table
}

# grille 2 x 3, pleine largeur ; hauteur hpx (rapport du domaine montre)
set terminal pngcairo size 1500,hpx enhanced font "Helvetica,21" linewidth 1.6
unset lmargin; unset rmargin; unset bmargin; unset tmargin
set output out."/pic2d_".name."_rho.png"
unset key; unset label; unset arrow
unset grid
set view map
set pm3d map interpolate 0,0 corners2color c1
set cbrange [0:fm]
unset colorbox
set xrange [-xwin:xwin]
set yrange [-ywin:ywin]
xt_lab   = 'set xtics ("-5" -5, "0" 0, "5" 5)'
xt_nolab = 'set xtics ("" -5, "" 0, "" 5)'
set ytics ystep

set multiplot layout 2,3 margins screen 0.075, screen 0.985, screen bmg, screen tmg spacing screen 0.035, screen vsp
i = 0
do for [k in steps] {
    i = i + 1
    set title sprintf("t = %g", dtdiag*k) offset 0,-0.4
    if (i == 1 || i == 4) { set ylabel "y" offset -0.8,0; set format y "%g" } else { unset ylabel; set format y "" }
    if (i >= 4) { set xlabel "x" offset 0,0.4; eval xt_lab } else { unset xlabel; eval xt_nolab }
    if (border eq "none") {
        splot "rho".k.".dat" using 1:2:3 with pm3d notitle
    } else {
        splot "rho".k.".dat" using 1:2:3 with pm3d notitle, \
              $Bord using 1:2:(0) with lines lc rgb "#5f6670" lw 1.5 notitle
    }
}
unset multiplot
set output
