program main
use read_xyz_module
implicit none

character(100) :: input_file
integer :: Natoms, i
double precision, allocatable :: coord(:,:), mass(:)

Natoms=3
input_file = 'inp.txt'

allocate(coord(Natoms,3))
allocate(mass(Natoms))

call read_molecule(input_file, Natoms, coord, mass)

write(6,*) "Coordinate matrix: "
do i=1,Natoms
 write(6,*) coord(i,:)
end do
write(6,*)
write(6,*) "Atomic mass: "
write(6,*) mass

deallocate(coord)
deallocate(mass)

end program main
