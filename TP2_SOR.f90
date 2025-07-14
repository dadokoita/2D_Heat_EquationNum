PROGRAM sor_points !! 

	USE conduction
	IMPLICIT NONE

	INTEGER             :: ix, iy, i, k, mx, my,j,IJ,compt,nx,ny,nn,maillage

	CHARACTER(len=50) :: nomfichier_res, nomfichier_isoT,cond
	
	REAL(dp) :: norme2, Qv,Qh, h ,deltaV,deltaH, CH,CV!!, h2=h/2.0_dp, h3=h2/3.0_dp
	
	! VECTEURS QUI COMPOSENT LA MATRICE A DU SYSTEME  ET SECOND MEMBRE b
	REAL(dp), DIMENSION(:), ALLOCATABLE :: As, Aw, Ap, Ae, An, b, r, hi,Ih,Iv
	
	! VECTEUR UTILISES POUR LA RESOLUTION SOR
	REAL(dp), DIMENSION(:), ALLOCATABLE :: Q, dQ
	 
	! CHAMP DE TEMPERATURE 2D (pour tracé isovaleurs, lors du post-traitement !)     
	REAL(dp), DIMENSION(:,:) , ALLOCATABLE :: T    
	 
	! VECTEUR x     
	REAL(dp), DIMENSION(:) , ALLOCATABLE :: x
	
	! VECTEUR y     
	REAL(dp), DIMENSION(:) , ALLOCATABLE:: y
	
	
	deltaV=0.0_dp ; deltaH=0.0_dp  ;  CH=0.0_dp ;  Cv=0.0_dp

	PRINT *, "Entrez le nombre de maillages que vous souhaitez effectuer"
    READ *, maillage

	DO compt=1 , maillage

		PRINT *, "Entrez nx"
    	READ *, nx
		PRINT *, "Entrez ny"
    	READ *, ny
		nn=nx*ny ; h=lx/(nx+1)
		
		
		PRINT *, "Soit le pas d'espace h : ",h,"Pour le maillage : ",nx,ny

		!! Création nom de fichier 


		CALL creation_nomfichier(nomfichier_res,nomfichier_isoT,cond_type2,nn)


		!! Pour le traitement des CL de Dirichlet les points fictifs sont i = 0, i = nx+1 ,j = 0 et j = ny+1
		!! Allocation dynamique 

		! Les vecteurs scalaires 1D  A.q= b avec les vecteurs diagonales non nulles de A, b le second membre et r le résidu
		ALLOCATE(As(nn), Aw(nn), Ap(nn), Ae(nn), An(nn), b(nn), r(nn))

		! Les vecteurs 1D élargis pour Dirichlet (Q, dQ)  du flux
		! Les grilles 2D post traitement
		! Les vecteurs de coordonnées x , y 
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
		   
			PRINT *,'convergence en',k,'iterations'
				 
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
	

		PRINT *, "Fichier pour la norme 2 du résidu :", TRIM(nomfichier_isoT)
		PRINT *, "Fichier des isothermes post traitement :", TRIM(nomfichier_res)	

		!!DEALLOCATE pour libérer la mémoire 
		DEALLOCATE(As, Aw, Ap, Ae, An, b, r, Q, dQ, T, x, y)

	END DO

	CLOSE(12)


	IF (maillage==3) THEN 

		ALLOCATE(hi(maillage),Ih(maillage) ,Iv(maillage) )
		hi=0.0_dp ; Ih=0.0_dp ; Iv=0.0_dp

		OPEN(12,file='ConvergenceFlux.dat')
		DO i=1 , maillage
		

			READ (UNIT = 12,fmt='(3E14.5)') hi(i), Iv(i), Ih(i)

		END DO 

		CLOSE(12)

		CALL delta_incrementation(deltaV,Iv(1),Iv(2),Iv(3))

		CALL constante_C(deltaV,Iv(1),Iv(2),hi(1),CV)

		CALL delta_incrementation(deltaH,Ih(1),Ih(2),Ih(3))

		CALL constante_C(deltaH,Ih(1),Ih(2),hi(1),CH)
		
		PRINT*, hi(1)
		PRINT*,"Soit delta_V=",deltaV," et CV =", CV
		PRINT*,"Soit delta_H",deltaH," et CH =", CH

		DEALLOCATE(hi , Ih ,Iv )
	END IF 



END PROGRAM sor_points



	
		   	
!!  gfortran -o SOR -fdefault-real-8 -fdefault-double-8 TP2_SOR.f90
!!  gfortran -o SOR TP2_mod.f90 TP2_SOR.f90
!! ./SOR

!! gnuplot norme2_residu_nn20.s
!! gnuplot isoT2D.s
!!gnuplot isovaleursnn20.s
!! gnuplot norme2_residu_nn7505.s
