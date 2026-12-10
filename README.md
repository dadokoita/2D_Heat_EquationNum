# 2D_Heat_EquationNum
# TP2 - Résolution de l'équation de Laplace 2D par Différences Finies

Résolution numérique du problème de conduction de la chaleur 2D (équation de Laplace) par la méthode des différences finies et la méthode itérative S.O.R. (Successive Over-Relaxation) par points.

Projet réalisé dans le cadre du TP2 - LU3ME009.

---

## 📋 Contexte

Le champ de température T(x, y) dans une plaque de dimensions L = 1.5 et l = 1.25 vérifie l'équation de Laplace :

    -ΔT(x, y) = 0    sur Ω = {0 < x < 1.5, 0 < y < 1.25}

### Partie 1 : Conditions aux limites de Dirichlet
- T(x, 0) = 0.2
- T(0, y) = 0.0
- T(1.5, y) = 1.0
- T(x, 1.25) = 0.6

Objectifs : résolution par S.O.R., étude de convergence, détermination de ω_opt, visualisation des isothermes, calcul des flux Q_H et Q_V, étude de convergence en maillage.

### Partie 2 : Conditions aux limites de Neumann
- ∂T/∂y(x, 0) = 0
- T(0, y) = 0
- T(1.5, y) = y
- ∂T/∂y(x, 1.25) = 0

Objectifs : discrétisation centrée des conditions de Neumann, calcul de la solution analytique par séparation des variables, comparaison numérique/analytique et calcul de l'erreur.

---

## 🚀 Fonctionnalités

- Génération du maillage et remplissage des diagonales (A_S, A_W, A_P, A_E, A_N) et du second membre b
- Résolution itérative par S.O.R. avec critère ||r^(k)||_2 < ε (ε = 10^-8)
- Suivi de la convergence (écriture des résidus pour tracé lin-log)
- Détermination du paramètre de relaxation optimal ω_opt
- Calcul des flux de chaleur Q_H et Q_V sur les sections médianes
- Étude de convergence en maillage (C_l et δ_l)
- Conditions aux limites de Neumann (schéma centré)
- Solution analytique par série tronquée (N_série)
- Calcul et visualisation de l'erreur ||erreur||_2

---

## 📂 Structure du projet

    .
    ├── module.f90               # Module : types, constantes, sous-programmes partagés
    ├── partie1_dirichlet.f90    # Résolution avec conditions de Dirichlet
    ├── partie2_neumann.f90      # Résolution avec conditions de Neumann + analytique
    ├── tracage.gnuplot          # Script Gnuplot pour les graphiques
    ├── Makefile                 # Compilation automatisée
    ├── README.md
    ├── data/                    # Fichiers de sortie (.dat)
    └── plots/                   # Figures générées (.png)

---

## ⚙️ Prérequis

- Compilateur Fortran (gfortran) ou C (gcc)
- Gnuplot (pour les tracés)
- Make (optionnel)

---

## 🔧 Compilation

### Avec Makefile
    make

### Manuellement (Fortran)
    gfortran -O2 -o simulation module.f90 partie1_dirichlet.f90
    gfortran -O2 -o simulation_neumann module.f90 partie2_neumann.f90

### Manuellement (C)
    gcc -O2 -o simulation module.c partie1_dirichlet.c -lm
    gcc -O2 -o simulation_neumann module.c partie2_neumann.c -lm

---

## 🖥️ Utilisation

### Partie 1 : Dirichlet
    ./simulation

Génère :
- data/solution_dirichlet.dat : coordonnées (x_i, y_j, T_ij)
- data/convergence.dat : historique du résidu

### Partie 2 : Neumann + analytique
    ./simulation_neumann

Génère :
- data/solution_neumann.dat
- data/solution_analytique.dat
- data/erreur.dat

### Tracé
    gnuplot tracage.gnuplot

Les figures sont sauvegardées dans plots/.

---

## 📊 Résultats attendus

### Convergence S.O.R.
Décroissance linéaire du résidu en échelle lin-log (convergence géométrique).
ω_opt théorique :

    ω_opt = 2 / (1 + sqrt(1 - ρ_Jacobi²))

où ρ_Jacobi est le rayon spectral de la matrice de Jacobi.

### Isothermes
- Dirichlet : transition progressive de T=0 (gauche) à T=1 (droite), influencée par les bords haut (0.6) et bas (0.2).
- Neumann : isothermes perpendiculaires aux bords isolés y=0 et y=1.25.

### Flux de chaleur
Q_H et Q_V calculés par intégration des dérivées discrètes. L'étude de convergence donne :

    |Q_l(h) - Q_l_exact| ≈ C_l * h^δ_l

### Comparaison analytique
L'erreur ||erreur||_2 diminue quand N_série augmente (jusqu'à la limite de précision machine).

---

## 👤 Auteur

-  KOITA  DADO -  LU3ME009
- Sorbonne Université - 2025/2026

---

## 📝 Licence Mécanique

MIT
