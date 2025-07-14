set grid
set logscale y
set title "Etude de convergence du maillage"
set xlabel "k iteration courante"
set ylabel "Norme 2 du vecteur residu"


#plot 'res_sor_30369.out'
#plot 'res_sor_7505.out'
#plot 'res_sorNeumann_7505.out'
plot 'res_sor_238.out'


set term png 
set output 'residu_nn238.png'
#set output 'residu_nn7505.png'
#set output 'residu_nn30369.png'
rep
quit