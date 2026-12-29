# Figures du test test0 (2D-PIC) pour la documentation HOPE, memes palettes que 2D-FD-GC
# usage, depuis ce dossier, une fois la simulation terminee :
#   /opt/local/bin/python3.12 ../vtk2gp.py 0000 0005 0010 0015 0020 0030
#   gnuplot figures.gp
#   gnuplot -e "out='../../../_Documentation/figures'" figures.gp
name   = "square"
tmax   = 6
xstep  = 1
steps  = "0000 0005 0010 0015 0020 0030"
dtdiag = 0.2
xwin   = 10
ywin   = 10
ystep  = 5
border = "none"
r0     = 0
hpx    = 1100
bmg    = 0.1
tmg    = 0.95
vsp    = 0.08
load "../pic2d_figs.gp"
