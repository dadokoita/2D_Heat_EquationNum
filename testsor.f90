MODULE conduction

    IMPLICIT NONE
    !! Paramètres fixés dans le fichier module
    !! Définit double précision avec SELECTED_REAL_KIND, nous aurions pu déclarer les float avec REAL(8)
    INTEGER, PARAMETER :: dp = SELECTED_REAL_KIND(15, 307)
    !! a=1, bi=2, c=8 !!nous fixons en paramètre un nombre d'itérations maximal t.q kmax=5000  
    INTEGER, PARAMETER :: kmax=7000, kech = 10 
    !! Déclaration en double précision du paramètre epsilon et omega pour la résolution SOR
    REAL(dp), PARAMETER :: eps = 1.0_dp * 10.0_dp**(-8) , omega = 1.8_dp !!+(bi/10.)  

    !! Déclaration du pas d'espace h en fonction de la longeur 
	REAL(dp), PARAMETER     :: lx=1.5_dp , ly=1.25_dp

    !! Conditions limites du rectangle avec les bords NORD, SUD, WEST et EST   t.q T(x, 0) = gs = 0.2, T(0, y) = gw = 0., T(1.50, y) = ge = 1., T(x, 1.25) = gn = 0.6
    REAL(dp), PARAMETER     :: gs =  0.2_dp, ge = 1.0_dp, gn = 0.6_dp, gw = 0.0_dp 
    
    !! Constante PI
    REAL(dp), PARAMETER     :: PI = ACOS(-1.0_dp)
    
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

END MODULE conduction


PROGRAM sor_points

	USE conduction
	IMPLICIT NONE

	INTEGER             :: ix, iy, i, k, mx, my,j,IJ,compt,nx,ny,nn,maillage

	CHARACTER(len=50) :: nomfichier_res, nomfichier_isoT,cond
	
	REAL(dp) :: norme2, Qv,Qh, h!!, h2=h/2.0_dp, h3=h2/3.0_dp
	
	! VECTEURS QUI COMPOSENT LA MATRICE A DU SYSTEME  ET SECOND MEMBRE b
	REAL(dp), DIMENSION(:), ALLOCATABLE :: As, Aw, Ap, Ae, An, b, r
	
	! VECTEUR UTILISES POUR LA RESOLUTION SOR
	REAL(dp), DIMENSION(:), ALLOCATABLE :: Q, dQ
	 
	! CHAMP DE TEMPERATURE 2D (pour tracé isovaleurs, lors du post-traitement !)     
	REAL(dp), DIMENSION(:,:) , ALLOCATABLE :: T    
	 
	! VECTEUR x     
	REAL(dp), DIMENSION(:) , ALLOCATABLE :: x
	
	! VECTEUR y     
	REAL(dp), DIMENSION(:) , ALLOCATABLE:: y
	
	cond='Dirichlet'


	PRINT *, "Entrez le nombre de maillages souhaités"
    READ *, maillage
	DO compt=1 , maillage

		PRINT *, "Entrez nx"
    	READ *, nx
		PRINT *, "Entrez ny"
    	READ *, ny
		nn=nx*ny ; h=lx/(nx+1)
	
		CALL creation_nomfichier(nomfichier_res,nomfichier_isoT,cond,nn)
		ALLOCATE(As(nn), Aw(nn), Ap(nn), Ae(nn), An(nn), b(nn), r(nn))

		ALLOCATE(Q(-nx+1:nn+nx) ,dQ(-nx+1:nn+nx),T(0:nx+1,0:ny+1), x(0:nx+1) , y(0:ny+1) )


		OPEN(10,file=nomfichier_isoT)
	
		OPEN(11,file=nomfichier_res)
	
		OPEN(12,file='ConvergenceFlux.dat')
			
		!!! INITIALISATION DES VECTEURS	ET MATRICE
		DO i=1,nn 
	
			As(i)=-1.0_dp ; Aw(i)=-1.0_dp; An(i)=-1.0_dp ; Ae(i)=-1.0_dp
		
			Ap(i)=4.0_dp
		
			b(i)=0.0_dp
			
		END DO

		!CALL RANDOM_NUMBER(Q) !! Formation d'un vecteur Q aléatoire avec RANDOM_NUMBER

		T=0.0_dp ; Qh=0.0_dp ; Qv=0.0_dp ; Q=0.0_dp ; dQ=0.0_dp; x=0.0_dp ; y=0.0_dp

		!! Remplissage
		CALL vect_discret(x,y,nx,ny,h)
	
		CALL remplissage(As,b,gs,1,1,nx,nn)
	
		CALL remplissage(Aw,b,gw,nx,1,nn-nx+1,nn)
		
		CALL remplissage(Ae,b,ge,nx,nx,nn,nn)
	
		CALL remplissage(An,b,gn,1,nn-nx+1,nn,nn)
	
		IF (nx==5) THEN
			CALL affiche_vec(b)
		END IF
	! DEBUT BOUCLE CONDITIONNELLE
	
		DO k=0,kmax
			norme2=0.0_dp

			DO IJ=1, nn
		
				r(IJ)=b(IJ) -As(IJ) *Q(IJ-nx) -Aw(IJ) * Q(IJ-1) - Ap(IJ) *Q(IJ) -Ae(IJ) * Q(IJ+1) - An(IJ)*Q(IJ+nx)  ! vecteur résidu
		
			END DO
		
			norme2=sqrt(dot_product(r,r)) !! Norme 2 du résidu
			
		
			DO IJ=1, nn
			
				dQ(IJ)=(omega/Ap(IJ))*(r(IJ)-As(IJ)*dQ(IJ-nx)-Aw(IJ)*dQ(IJ-1))
				Q(IJ)=Q(IJ)+dQ(IJ)
		
			END DO
	 
			IF (norme2 < eps) EXIT

			! POST-TRAITEMENT
			! ECRITURE DES RESULTATS DANS UN FICHIER
			! ET AFFICHAGE EVENTUEL A l'ECRAN POUR CONTROLE DES ITERATIONS (évolution du residu)
	    	IF(MOD(k,kech)==0) THEN

	        	WRITE(11,fmt='(I6,E14.5)') k, norme2 ! norm_res (réel) désigne ici la norme du résidu
										   ! k (entier) désigne ici le nombre d'itérations
	    	ENDIF
	    
			! FIN BOUCLE CONDITIONNELLE
			! FIN RESOLUTION S.O.R  
		   
			!PRINT *,'convergence en',k,'iterations'
				 
	    	WRITE(11,fmt='(I6,E14.5)') k, norme2 ! norm_res désigne ici la norme du résidu
	
    	END DO 
		PRINT *,"Soit le nombre d'itérations", k
	! POST-TRAITEMENT : ISOTHERMES DE TEMPERATURE ET CALCUL DES FLUX QH ET QV
	! APPEL DE LA PROCEDURE POUR PASSER DU VECTEUR SOLUTION Q AU CHAMP 2D T(x_i,y_j)
		CALL ecritureT(Q, T, x, y, nx, ny, nn, h)
	
	!!  Calcul des flux Qh et Qv
		CALL flux_chaleur(T,Qv,Qh,nx,ny,h)
	
		
		WRITE(12,fmt='(3E14.5)') h, Qv, Qh


		CLOSE(11) ;  CLOSE(10)  ! FERMETURE DES FICHIERS POUR ENREGISTREMENT DES RESULTATS  
	

		PRINT *, "Fichier norme 2 du residu :", TRIM(nomfichier_isoT)
		PRINT *, "Fichier isothermes :", TRIM(nomfichier_res)	

		!!DEALLOCATE(As, Aw, Ap, Ae, An, b, r,T,x,y,Q,dQ)
		DEALLOCATE(As, Aw, Ap, Ae, An, b, r, Q, dQ, T, x, y)

	


	

	END DO

	CLOSE(12)
	
END PROGRAM sor_points