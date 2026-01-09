program main
use calculations_module

integer :: Natoms, i, j
double precision :: V, T, E_total

V = 24
T = 36

E_total = E_tot(V,T) 

write(6,*) E_total

end program main
