program main
use calculations_module
implicit none

integer :: Natoms, i,j
double precision :: velocity(4,3)
double precision :: mass(4)
double precision :: T

Natoms = 4


velocity = reshape( [ &
    3, 1, 5, 1, &
    2, 4, 4, 7, &
    4, 2, 8, 3  ], &
    shape(velocity) )

!velocity=[& 3,2,4,5 &
!          1,4,2,9 &
!          5,4,8,7 ], &
mass=[12,1,1,1]

write(6,*) "Mass: ", mass
write(6,*)
write(6,*) "Velocities: "
 
do i=1,4
 write(6,*) velocity(i,:)
end do

!---------------------------------------!
!                                       !
!            REVISAR UNIDADES           !
!             no lo he hecho            !
!                                       !
!---------------------------------------!

! With these numbers T=266,49999999=266.5
T = E_T(Natoms,velocity,mass)

write(6,*) "Total Kinetic Energy, T = ", T

end program main
