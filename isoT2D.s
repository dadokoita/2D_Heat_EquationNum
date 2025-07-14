unset surface
#unset key
set contour
set cntrparam levels 10
set view map


set xlabel 'Coordonnées X'
set ylabel 'Coordonnées Y'
set title 'Isothermes Solution Différences Finies'

set xrange[0:1.5]
set yrange[0:1.25]
#set autoscale
#splot 'isoT_sor_7505.out' with lines
#splot 'isoT_sor_7505.out' with lines
#splot 'isoT_sor_238.out' with lines 
#splot 'isoT_sor_696.out' with lines 
#splot 'isoT_sorNeumann_696.out' with lines 
#splot 'isoT_sor_20.out' with lines
#splot 'isoT_sor_30369.out' with lines

splot 'T_analytique.out' with lines



set term png 
#set output 'isoT_7505.png'
#set output 'isoT_20.png'
#set output 'isoT_30369.png'
set output 'isoT_2D.png'
rep

quit