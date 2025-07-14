PROGRAM Neumann

	USE conduction
	IMPLICIT NONE

	INTEGER             :: ix, iy, i, k, mx, my,j,IJ,compt,nx,ny,nn,maillage, Nserie

	CHARACTER(len=50) :: nomfichier_res, nomfichier_isoT
	
	REAL(dp) :: norme2, Qv,Qh, h ,deltaV,deltaH, CH,CV , g_E!!, h2=h/2.0_dp, h3=h2/3.0_dp
	
	! VECTEURS QUI COMPOSENT LA MATRICE A DU SYSTEME  ET SECOND MEMBRE b
	REAL(dp), DIMENSION(:), ALLOCATABLE :: As, Aw, Ap, Ae, An, b, r, hi, Ih, Iv
	
	! VECTEUR UTILISES POUR LA RESOLUTION SOR
	REAL(dp), DIMENSION(:), ALLOCATABLE :: Q, dQ , f
	 
	! CHAMP DE TEMPERATURE 2D (pour tracé isovaleurs, lors du post-traitement !)     
	REAL(dp), DIMENSION(:,:) , ALLOCATABLE :: T , g ,T_anl
	 
	! VECTEUR x     
	REAL(dp), DIMENSION(:) , ALLOCATABLE :: x
	
	! VECTEUR y     
	REAL(dp), DIMENSION(:) , ALLOCATABLE:: y , ge_y

	REAL(dp) ::  Tanalytique, res,erreur2
	
	
	deltaV=0.0_dp ; deltaH=0.0_dp  ;  CH=0.0_dp ;  Cv=0.0_dp ; Tanalytique=0.0_dp; res=0.0_dp; erreur2=0.0_dp

	!PRINT *, "Entrez le nombre de maillages que vous souhaitez effectuer"
    !READ *, maillage
	maillage=1
	DO compt=1 , maillage

		PRINT *, "Entrez nx"
    	READ *, nx
		PRINT *, "Entrez ny"
    	READ *, ny
		nn=nx*ny ; h=lx/(nx+1)
		
		
		PRINT *, "Soit le pas d'espace h : ",h,"Pour le maillage : ",nx,ny

		CALL creation_nomfichier(nomfichier_res,nomfichier_isoT,cond_type,nn)

		!! Pour le traitement des CL de Neumann les points fictifs sont i = 0, i = nx+1 ,j = -1 et j = ny+2

		! Les vecteurs scalaires 1D  A.q= b avec les vecteurs diagonales non nulles de A, b le second membre et r le résidu
		ALLOCATE(As(nn), Aw(nn), Ap(nn), Ae(nn), An(nn), b(nn), r(nn))

		! Les vecteurs 1D élargis pour Neumann (Q, dQ, f) pour le schéma centré du flux
		ALLOCATE(Q(-nx+1:nn+nx), dQ(-nx+1:nn+nx), f(-nx+1:nn+nx))

		! Pour les grilles 2D post traitement
		ALLOCATE(T(0:nx+1, -1:ny+2), g(0:nx+1, -1:ny+2))

		ALLOCATE(T_anl(0:nx+1,-1:ny+2))

		! Les vecteurs de coordonnées x , y et ge(y)
		ALLOCATE(x(0:nx+1), y(-1:ny+2), ge_y(-1:ny+2))

		OPEN(10,file=nomfichier_isoT)
	
		OPEN(11,file=nomfichier_res)
	
		OPEN(12,file='ConvergenceFlux_Neumann.dat')

		OPEN(13,file="T_analytique.out")
			
		!!! INITIALISATION DES VECTEURS	ET MATRICE
		DO i=1,nn 
	
			As(i)=-1.0_dp ; Aw(i)=-1.0_dp; An(i)=-1.0_dp ; Ae(i)=-1.0_dp
		
			Ap(i)=4.0_dp
		
			b(i)=0.0_dp
			
		END DO

		!CALL RANDOM_NUMBER(Q) !! Formation d'un vecteur Q aléatoire avec RANDOM_NUMBER

		T=0.0_dp ; Qh=0.0_dp ; Qv=0.0_dp ; Q=0.0_dp ; dQ=0.0_dp; x=0.0_dp ; y=0.0_dp

		f=0.0_dp ; g=0.0_dp ; ge_y=0.0_dp

		!! Remplissage
		CALL vect_discret(x,y,nx,ny,h)

		y(-1)     = -1 * h ; y(ny+2)   = (ny + 2) * h  !! affectation aux points fictifs
		

		ge_y=y !! Affectation de gE avec vecteur discrétisé y


		!! Modification pour discrétisation aux CL de Neumann à y=0 et y=ly
		CALL modif_bordNeumann(ny,nx,nn,An,As,Aw,Ap,Ae,b,f,h,ge_y)
		
	
	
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
		CALL ecritureT_Neumann(Q, T, x, y, nx, ny, nn,h)
	
	!!  Calcul des flux Qh et Qv
		CALL flux_chaleur(T,Qv,Qh,nx,ny,h)
	
		
		WRITE(12,fmt='(3E14.5)') h, Qv, Qh


		CLOSE(11) ;  CLOSE(10)  ! FERMETURE DES FICHIERS POUR ENREGISTREMENT DES RESULTATS  
	

		PRINT *, "Fichier pour la norme 2 du résidu :", TRIM(nomfichier_isoT)
		PRINT *, "Fichier des isothermes post traitement :", TRIM(nomfichier_res)	

	Nserie=50
	DO i =0, nx+1
		DO j =0, ny+1

			CALL T_analytique(Tanalytique,i*h,j*h,Nserie)
			T_anl(i,j)=Tanalytique
			!PRINT*,"Soit T analytique", Tanalytique , "à x=",i*h,"à y=",j*h

			!WRITE(13,fmt='(3E14.5)') x(i),y(j) , T_anl(i,j) ! 

			!res=res+( Tanalytique - T(i,j) )**2

			!PRINT*,"Soit T analytique", Tanalytique , "à x=",i*h,"à y=",j*h

		END DO

		!WRITE(13, fmt='(A)') ' '  
		PRINT*,"Soit T analytique", Tanalytique , "à x=",i*h,"à y=",j*h
	END DO
	DO i =1, nx
		DO j =1, ny

			CALL T_analytique(Tanalytique,i*h,j*h,Nserie)
			T_anl(i,j)=Tanalytique
			!PRINT*,"Soit T analytique", Tanalytique , "à x=",i*h,"à y=",j*h

			WRITE(13,fmt='(3E14.5)') x(i),y(j) , T_anl(i,j) ! 

			res=res+( Tanalytique - T(i,j) )**2

		END DO

		WRITE(13, fmt='(A)') ' '  
	END DO

	CLOSE(13)
	!res=1.0_dp/(nn)

	erreur2=SQRT((1.0_dp/nn)*res)
	PRINT*,"Soit l'erreur",erreur2, "pour Nserie=",Nserie

		!!DEALLOCATE pour libérer la mémoire 
		DEALLOCATE(As, Aw, Ap, Ae, An, b, r, Q, dQ, T, x, y,T_anl)

	END DO

	CLOSE(12) 


	IF (maillage==3) THEN 

		ALLOCATE(hi(maillage),Ih(maillage) ,Iv(maillage) )
		hi=0.0_dp ; Ih=0.0_dp ; Iv=0.0_dp

		OPEN(12,file='ConvergenceFlux_Neumann.dat')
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

	
END PROGRAM Neumann
	
		   	
!!  gfortran -o SOR_Neum TP2_mod.f90 TP2_SOR_Neumann.f90
!! ./SOR_Neum