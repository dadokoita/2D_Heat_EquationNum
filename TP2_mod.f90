!!! CE CODE FUT REALISE PAR DADO KOITA
!!! Il s'agit du code module des fonctions et routines nécéessaires à la résolution numérique de la diffusion de flux de chaleurs en 2D
!!! Avec les 

MODULE conduction

    IMPLICIT NONE
    !! Paramètres fixés dans le fichier module
    !! Définit double précision avec SELECTED_REAL_KIND, nous aurions pu déclarer les float avec REAL(8)
    INTEGER, PARAMETER :: dp = SELECTED_REAL_KIND(15, 307)
    !! a=1, bi=2, c=8 !!nous fixons en paramètre un nombre d'itérations maximal t.q kmax=5000  
    INTEGER, PARAMETER :: kmax=15000, kech = 10 
    !! Déclaration en double précision du paramètre epsilon et omega pour la résolution SOR
    REAL(dp), PARAMETER :: eps = 1.0_dp * 10.0_dp**(-6) , omega = 1.6_dp !!+(a/10.=0.1)  

    !! Déclaration du pas d'espace h en fonction de la longeur 
	REAL(dp), PARAMETER     :: lx=1.5_dp , ly=1.25_dp

    !! Conditions limites du rectangle avec les bords NORD, SUD, WEST et EST   t.q T(x, 0) = gs = 0.2, T(0, y) = gw = 0., T(1.50, y) = ge = 1., T(x, 1.25) = gn = 0.6
    REAL(dp), PARAMETER     :: gs =  0.0_dp, ge = 0.90_dp, gn = 1.0_dp, gw = 0.1_dp 
    
    !! Constante PI
    REAL(dp), PARAMETER     :: PI = ACOS(-1.0_dp)

    CHARACTER(len=50) :: cond_type="Neumann" , cond_type2="Dirichlet"
    
    CONTAINS

    !!! Remplissage des vecteurs associés aux diagonales non nulles
    SUBROUTINE remplissage(A_vect,b_vect,cond,pas,debut,fin,nn)
		INTEGER, INTENT(IN) :: nn
        REAL(dp), DIMENSION(nn) , INTENT(INOUT) :: A_vect,b_vect !! Vecteurs modifiés A vecteur correspondant à la diagonale et b le second membre
        REAL(dp), INTENT(IN) :: cond !! condition limite
        INTEGER, INTENT(IN) :: pas, debut, fin !! contruction de la boucle
        INTEGER :: IJ !! Indice de boucle 

        DO IJ = debut, fin, pas
            A_vect(IJ)=0.0_dp
            b_vect(IJ)=b_vect(IJ)+ cond
        END DO 

    END SUBROUTINE remplissage

    SUBROUTINE vect_discret(x,y,nx,ny,h)    
	    REAL(dp), DIMENSION(0:nx+1) :: x  
	    REAL(dp), DIMENSION(0:ny+1) :: y
	    REAL(dp), INTENT(IN) :: h
        INTEGER, INTENT(IN) :: nx, ny
        INTEGER :: i,IJ,j

        DO i = 0, nx + 1
            DO j = 0, ny + 1

              x(i)=i*h ; y(j)=j*h  !!

            END DO
        END DO

    END SUBROUTINE vect_discret


    ! CALCUL DES FLUX QH et QV SELON LES SECTIONS MEDIANES
    SUBROUTINE flux_chaleur(T,Qv,Qh,nx,ny,h)
        INTEGER, INTENT(IN) :: nx, ny
        REAL(dp), INTENT(IN) :: h
        REAL(dp), INTENT(INOUT) :: Qv,Qh        
        REAL(dp), DIMENSION(0:nx+1,0:ny+1), INTENT(IN) :: T
        INTEGER ::  ix, iy,IJ,mx,my

        my=NINT((ny + 1)*0.5_dp) !! définitions des points médians
        mx=NINT((nx + 1)*0.5_dp)

        !! Flux de chaleur horizontal
        DO iy=0,ny
            Qh=Qh+(-T(mx+1, iy ) - T(mx+1, iy+1) + T(mx-1, iy ) + T(mx-1, iy+1))   
            !qh [−T(xmx+1, yj ) − T(xmx+1, yj+1) + T(xmx−1, yj ) + T(xmx−1, yj+1)] 
        END DO
        
        !! Flux de chaleur vecteur
        DO ix=0,nx
            Qv=Qv+(- T(ix,my+1) - T(ix+1,my+1) + T(ix, my- 1) + T(ix+1, my-1)) 
            !qv[−T(xi , ymy+1) − T(xi+1, ymy+1) + T(xi , ymy−1) + T(xi+1, ymy−1)]   
        END DO
        
        Qv=(1.0_dp/(2.0_dp*h))*Qv ;  Qh=(1.0_dp/(2.0_dp*h))*Qh !! produit en fin de boucle avec 1./(2.*h)

		!! Ecriture dans le fichier d'etude de convergence
		
        
	    PRINT *,"Soit Qv le flux total adimensionné selon y",Qv
	    PRINT *,"Soit Qh le flux total adimensionné selon x,",Qh

    END SUBROUTINE flux_chaleur
        
        
    SUBROUTINE ecritureT(Q, T, x, y, nx, ny, nn,h)     
        INTEGER, INTENT(IN) :: nx, ny, nn
        INTEGER :: i,IJ,j
        REAL(dp), INTENT(IN)    :: h  
        REAL(dp), DIMENSION(-nx+1:nn+nx), INTENT(IN) :: Q      
        REAL(dp), DIMENSION(0:nx+1,0:ny+1), INTENT(INOUT) :: T  
	    REAL(dp), DIMENSION(0:nx+1), INTENT(INOUT) :: x ! VECTEUR x 
	    REAL(dp), DIMENSION(0:ny+1), INTENT(INOUT) :: y ! VECTEUR y
        
        T = 0.0_dp  ! Initialisation de la matrice T
           ! Remplir la matrice T à partir du vecteur Q
           DO i = 0, nx + 1
              DO j = 0, ny + 1

                !!x(i)=i*h ; y(j)=j*h  !!
                 IJ = i + (j - 1)*nx
                 T(i, j) = Q(IJ)  ! Vous pouvez appliquer un calcul ou une conversion spécifique si nécessaire
              
                END DO
           END DO
    
        DO i=0 ,nx !! Ecriture dans un fichier résultat
		    DO j=0, ny

			    WRITE(10,fmt='(3E14.5)') x(i), y(j), T(i,j) ! 

		    END DO 

            WRITE(10, fmt='(A)') ' '   !! écriture d'une barre d'espace 
        END DO  
    END SUBROUTINE ecritureT

  
    SUBROUTINE ecritureT_Neumann(Q, T, x, y, nx, ny, nn,h)     
        INTEGER, INTENT(IN) :: nx, ny, nn
        INTEGER :: i,IJ,j
        REAL(dp), INTENT(IN)    :: h  
        REAL(dp), DIMENSION(-nx+1:nn+nx), INTENT(IN) :: Q      
        REAL(dp), DIMENSION(0:nx+1, -1:ny+2), INTENT(INOUT) :: T  
	    REAL(dp), DIMENSION(0:nx+1), INTENT(INOUT) :: x ! VECTEUR x 
	    REAL(dp), DIMENSION(-1:ny+2), INTENT(INOUT) :: y ! VECTEUR y
        
        T = 0.0_dp  ! Initialisation de la matrice T
           ! Remplir la matrice T à partir du vecteur Q
           DO i = 0, nx + 1
              DO j = -1, ny + 2

                !!x(i)=i*h ; y(j)=j*h  !!
                 IJ = i + (j - 1)*nx
                 T(i, j) = Q(IJ)  ! Vous pouvez appliquer un calcul ou une conversion spécifique si nécessaire
              
                END DO
           END DO
    
        DO i=0 ,nx !! Ecriture dans un fichier résultat
		    DO j=-1, ny+2

			    WRITE(10,fmt='(3E14.5)') x(i), y(j), T(i,j) ! 

		    END DO 

            WRITE(10, fmt='(A)') ' '   !! écriture d'une barre d'espace 
        END DO  
    END SUBROUTINE ecritureT_Neumann



    SUBROUTINE delta_incrementation(delta,I1,I2,I3)
        REAL(dp), INTENT(IN) :: I1,I2,I3
        REAL(dp), INTENT(INOUT) :: delta
        REAL(dp) :: A

        
        A=((I1-I2)/(I2-I3))
        delta=LOG(A)/LOG(2.0_dp)

    END SUBROUTINE delta_incrementation

    SUBROUTINE constante_C(delta,I1,I2,h1,C)
        REAL(dp), INTENT(IN) :: I1,I2,delta,h1
        REAL(dp), INTENT(INOUT) :: C
        REAL(dp) :: A,B

        A = (1-(1.0_dp/(2.0_dp**delta)))
        B = (h1**delta)*A

        C=(I1-I2)/A

    END SUBROUTINE constante_C


  !! Affichage sur une ligne d'un vecteur x de dimension n
    SUBROUTINE affiche_vec (x)
        REAL(dp), DIMENSION (:), INTENT(IN)    :: x
        INTEGER         :: i,n
    
        n = SIZE(x)
        WRITE (*,fmt='(30E12.4)') (x(i), i=1, n)
        PRINT *
    END SUBROUTINE affiche_vec


    SUBROUTINE creation_nomfichier(nom1,nom2,cond,nn)
        CHARACTER(len=50) :: nom1, nom2, cond
        INTEGER, INTENT(IN) :: nn
        WRITE(nom1, '("res_sor_", I0, ".out")') nn
        WRITE(nom2, '("isoT_sor_", I0, ".out")') nn

        IF (cond == "Neumann") THEN
            WRITE(nom1, '("res_sorNeumann_", I0, ".out")') nn
            WRITE(nom2, '("isoT_sorNeumann_", I0, ".out")') nn
        END IF
    END SUBROUTINE creation_nomfichier

    SUBROUTINE modif_bordNeumann(ny,nx,nn,An,As,Aw,Ap,Ae,b,f,h,ge_y)
        INTEGER, INTENT(IN) :: nx,ny,nn
        REAL(dp), INTENT(IN)    :: h
        REAL(dp), DIMENSION(nn), INTENT(INOUT) :: An,As,Aw,Ap,Ae,b,f
        REAL(dp), DIMENSION(-1:ny+2), INTENT(IN) :: ge_y

        INTEGER :: IJ , i!! Indice de boucle 


        DO i = 1, nx
			!! Bord Sud CL Neumann schéma centré ordre 2  t.q  : IJ = i + (j-1)*nx avec j=1

			!! -q(IJ+nx) -0.5*q(IJ-1) + 2*q(IJ)	-0.5*q(IJ+1) =	h*f(IJ)  pour IJ=i pour i=1 à nx
            !! Les cas des bords Est et West : 
			!! IF IJ = 1  THEN -q(IJ+nx) +  2*q(IJ)  -0.5*q(IJ+1) =	h*f(IJ)+ 0.5*gw
			!! IF IJ = nx THEN -q(IJ+nx)-1/2.*q(IJ-1)+2*q(IJ)=  h*f(IJ) + 0.5*gE où gE=ge_y(0) 
            
			IJ = i
			IF (i == 1) THEN
			   !! Cas West IF IJ = 1  THEN -q(IJ+nx) +  2*q(IJ)  -0.5*q(IJ+1) =	h*f(IJ)+ 0.5*gw
			   An(IJ) = -1.0_dp
			   Aw(IJ) = 0.0_dp
			   Ap(IJ) = 2.0_dp
			   Ae(IJ) = -0.5_dp
			   As(IJ) = 0.0_dp
			   b(IJ)  = h * f(IJ) + 0.5_dp *0.0_dp
			ELSE IF (i == nx) THEN
			   !! Cas Est IF IJ = nx THEN -q(IJ+nx)-1/2.*q(IJ-1)+2*q(IJ)=  h*f(IJ) + 0.5*gE où gE=ge_y(0)=y(0)
			   An(IJ) = -1.0_dp
			   Aw(IJ) = -0.5_dp
			   Ap(IJ) = 2.0_dp
			   Ae(IJ) = 0.0_dp
			   As(IJ) = 0.0_dp
			   b(IJ)  = h * f(IJ) + 0.5_dp*ge_y(0)  !! ge_y(0) = y(0)
			ELSE
			   !! Noeuds intérieurs 
			   An(IJ) = -1.0_dp
			   Aw(IJ) = -0.5_dp
			   Ap(IJ) = 2.0_dp
			   Ae(IJ) = -0.5_dp
			   As(IJ) = 0.0_dp
			   b(IJ)  = h * f(IJ)
			END IF
		 
			!! Bord Nord CL Neumann Schéma centré ordre 2 t.q  : IJ = i + (j-1)*nx avec j=ny

			!! -q(IJ-nx) -0.5*q(IJ-1) + 2*q(IJ)- 0.5*q(IJ+1) = h*f(IJ)  pour IJ=i+nn pour i=2 à nx-1
            !! Les cas des bords Est et West : 
			!! IF IJ = nx × ny + 1 THEN -q(IJ-nx)	+2*q(IJ) -0.5*q(IJ+1) = h*f(IJ)+ 0.5*gw
			!! IF IJ = nx × ny + nx THEN -q(IJ-nx)	-0.5 *q(IJ-1)+	2*q(IJ) = h*f(IJ) +0.5*gE où gE=ge_y(ny+1)
			IJ = i + nx * (ny - 1)
			IF (i == 1) THEN
			   !! Cas IF IJ = nx × ny + 1 THEN -q(IJ-nx)	+2*q(IJ) -0.5*q(IJ+1) = h*f(IJ)+ 0.5*gw
			   As(IJ) = -1.0_dp
			   Aw(IJ) = 0.0_dp
			   Ap(IJ) = 2.0_dp
			   Ae(IJ) = -0.5_dp
			   An(IJ) = 0.0_dp
			   b(IJ)  = h * f(IJ) + 0.5_dp * 0.0_dp
			ELSE IF (i == nx) THEN
			   !! Cas IF IJ = nx × ny + nx THEN -q(IJ-nx)	-0.5 *q(IJ-1)+	2*q(IJ) = h*f(IJ) +0.5*gE où gE=ge_y(ny+1)
			   As(IJ) = -1.0_dp
			   Aw(IJ) = -0.5_dp
			   Ap(IJ) = 2.0_dp
			   Ae(IJ) = 0.0_dp
			   An(IJ) = 0.0_dp
			   b(IJ)  = h * f(IJ) + 0.5_dp*ge_y(ny+1) !!ge_y(ny+1)= y(n+1)
			ELSE
			   !! Noeuds intérieurs
			   As(IJ) = -1.0_dp
			   Aw(IJ) = -0.5_dp
			   Ap(IJ) = 2.0_dp
			   Ae(IJ) = -0.5_dp
			   An(IJ) = 0.0_dp
			   b(IJ)  = h * f(IJ) !! ici f(IJ)=0.0_dp
			END IF
		 END DO
    END SUBROUTINE modif_bordNeumann

    SUBROUTINE T_analytique(Tanalytique,x,y,Nserie)
        INTEGER, INTENT(IN) :: Nserie
        INTEGER:: n
        REAL(dp), INTENT(IN) :: x,y
        REAL(dp) , INTENT(INOUT)::  Tanalytique
        REAL(dp) ::  Cn


    Tanalytique=  (x/lx)*y
    DO n=0, Nserie
        IF (.NOT.(MODULO(n,2) ==0 )) THEN
            Cn= ( 15.0_dp/((n*PI)**3))
            Tanalytique=Tanalytique+((-1.0_dp)**(n+1))*Cn*SIN((n*PI*x)/lx)*COS((n*PI*y)/ly)
        END IF
        !PRINT*,"Soit T analytique", Tanalytique,"à n=",n 
        !PRINT*,'n=',n
    END DO
   
    !PRINT*,"Soit T analytique", Tanalytique,"à n=",n 
    END SUBROUTINE

END MODULE conduction

