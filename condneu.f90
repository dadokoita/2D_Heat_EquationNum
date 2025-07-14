! --- CONDITIONS DE BORD ---
! Neumann en y = 0 et y = l
DO i = 0, nx + 1
    T(i, 0)      = T(i, 1)
    T(i, ny + 1) = T(i, ny)
END DO

! Dirichlet en x = 0 et x = L
DO j = 0, ny + 1
    T(0, j)      = 0.0_dp
    T(nx + 1, j) = j * h
END DO

! --- Conditions de Neumann (schéma centré TD3 Q7b) ---
DO i = 0, nx + 1
    T(i, 0)      = T(i, 1)      ! y = 0
    T(i, ny + 1) = T(i, ny)     ! y = 1.25
END DO


