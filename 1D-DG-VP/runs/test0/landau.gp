# Landau damping (test 0, 1D-DG-VP) : figures pour la documentation HOPE
#
# usage, depuis ce dossier :
#   gnuplot landau.gp
#   gnuplot -e "out='../../../_Documentation/figures'" landau.gp
#
# Sorties (PNG) :
#   dg1d_landau_cons.png  erreurs relatives de masse et d'energie, erreur absolue du moment
#   dg1d_landau_E.png     ||E||_2 en echelle log, avec la pente de Landau gamma = -0.1533
#   dg1d_landau_f.png     coupes de f - M dans le plan (x, v) a six instants (t <= 20 : ensuite
#                         les filaments passent sous la resolution en v et f - M s'efface)
#
# Fichiers lus :
#   e.out      t, dM, dP, Ec, Ep, saut de phi, dW, alpha, ||f||_w, ||f||_2
#              (dM, dP, dW : increments depuis le diagnostic PRECEDENT, d'ou les sommes cumulees)
#   enorm.out  t, ln||E||_2, ln||E||_inf, log10 des modes de Fourier 1 a 4 de E
#              (n'est pas vide au lancement : on ne garde que le dernier run)
#   f.<k>      x, v, f(x,v), M(v) ; un bloc par point de quadrature en x ; t = 2.5 k

if (!exists("out")) out = "."

# ------------------------------------------------------------------ couleurs HOPE
c_dark  = "#1f4e8c"     # bleu du site
c_mid   = "#7ea6dc"     # bleuet
c_teal  = "#2b7a98"     # bleu-turquoise (accent secondaire)
c_grid  = "#e2e5e9"
c_text  = "#1f2328"

# palette divergente pour f - M : bleu nuit < 0, blanc en 0, turquoise > 0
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
set xrange [0:60]

# ------------------------------------------------------------------ 1. conservation
# M(0) = 1 (masse normalisee), W(0) = Ec + Ep + saut de phi a t = 0, P(0) = 0
W0 = 1.
stats "e.out" every ::0::0 using ($4+$5+$6) nooutput
W0 = STATS_max

set output out."/dg1d_landau_cons.png"
set ylabel "error (10^{-15})"
set format y "%g"
set ytics 1
set yrange [*:*]
set ytics nomirror
array KT = ["mass", "energy", "momentum (abs.)"]
array KC = [c_dark, c_teal, c_mid]
array KD = [1, 1, 2]
KN = 3
eval keyline
sm = 0.; sp = 0.; sw = 0.
plot "e.out" using 1:(sm = sm + $2, sm*1e15) with lines lw 2 lc rgb c_dark title "mass", \
     ""      using 1:(sw = sw + $7, sw/W0*1e15) with lines lw 2 lc rgb c_teal title "energy", \
     ""      using 1:(sp = sp + $3, sp*1e15) with lines lw 2 dt 2 lc rgb c_mid title "momentum (abs.)"

# ------------------------------------------------------------------ 2. ||E||_2
gamma = -0.1533
last_run = "< awk 'FNR==NR{if($1==0)s=FNR;next} FNR>=s' enorm.out enorm.out"
stats last_run every ::0::0 using (exp($2)) nooutput
E0 = STATS_max

set output out."/dg1d_landau_E.png"
set logscale y
set format y "10^{%L}"
set ytics autofreq
set ylabel "‖E(t)‖_{L^2}"
array KT = ["‖E‖_{L^2}", sprintf("slope %.4f", gamma)]
array KC = [c_dark, c_teal]
array KD = [1, 2]
KN = 2
eval keyline
plot last_run using 1:(exp($2)) with lines lw 2 lc rgb c_dark title "‖E‖_{L^2}", \
     E0*exp(gamma*x) with lines lw 2 dt 2 lc rgb c_teal title sprintf("slope {/Symbol g} = %.4f", gamma)
unset logscale y

# ------------------------------------------------------------------ 3. f - M dans (x, v)
steps = "0 1 2 4 6 8"            # f.<k> a t = 2.5 k : t = 0, 2.5, 5, 10, 15, 20
vmax  = 3.                      # fenetre en v : les structures sont dans |v| <= 3.5

# echelle de couleur symetrique, commune aux six instants
fm = 0.
do for [k in steps] {
    stats "f.".k using (abs($2) <= vmax ? abs($3-$4) : 0) nooutput
    fm = (STATS_max > fm) ? STATS_max : fm
}

# grille 2 x 3 : affichee en pleine largeur (~17 cm) ; police ~6.5 pt une fois imprimee
set terminal pngcairo size 1500,1100 enhanced font "Helvetica,21" linewidth 1.6
unset lmargin; unset rmargin; unset bmargin; unset tmargin
set output out."/dg1d_landau_f.png"
unset key; unset label; unset arrow
unset grid
set view map
set pm3d map interpolate 0,0 corners2color c1
fs = 1e3                         # echelle d'affichage de f - M
set cbrange [-fm*fs:fm*fs]
set format y "%g"
set format x "%g"
set format cb "%g"
set cblabel "f - M (10^{-3})" offset 0.5,0
set xrange [-2*pi:2*pi]
set yrange [-vmax:vmax]
xt_lab   = 'set xtics ("-{/Symbol p}" -pi, "0" 0, "{/Symbol p}" pi)'
xt_nolab = 'set xtics ("" -pi, "" 0, "" pi)'
set ytics 1
set xlabel "x"
set ylabel "v"

# pas d'echelle de couleur (palette divergente : bleu < 0, blanc = 0, turquoise > 0)
unset colorbox
set multiplot layout 2,3 margins screen 0.075, screen 0.985, screen 0.10, screen 0.95 spacing screen 0.035, screen 0.08
i = 0
do for [k in steps] {
    i = i + 1
    set title sprintf("t = %g", 2.5*k) offset 0,-0.4
    # titres d'axes seulement sur la colonne de gauche et la rangee du bas
    if (i == 1 || i == 4) { set ylabel "v" offset -0.8,0; set format y "%g" } else { unset ylabel; set format y "" }
    if (i >= 4) { set xlabel "x" offset 0,0.4; eval xt_lab } else { unset xlabel; eval xt_nolab }
    splot "f.".k using 1:2:(($3-$4)*fs) with pm3d notitle
}
unset multiplot
set output
