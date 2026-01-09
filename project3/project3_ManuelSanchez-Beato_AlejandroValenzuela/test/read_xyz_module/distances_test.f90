program main
use read_xyz_module
implicit none

character(100) :: input_file
integer :: Natoms, at1, at2
double precision, allocatable :: coord(:,:), mass(:)
double precision, allocatable :: distance(:,:)

Natoms = 3
input_file = 'inp.txt'

allocate(coord(Natoms,3))
allocate(mass(Natoms))
allocate(distance(Natoms,Natoms))

call read_molecule(input_file, Natoms, coord, mass)

call compute_distances(Natoms, coord, distance)

do at1=1, Natoms
 do at2=(at1+1),Natoms
  write(6,*) "distance", at1, "-", at2, ":", distance(at1,at2)
 end do
end do

write(6,*) 
write(6,*) 'Distance matrix: '
do at1=1,Natoms
 write(6,*) distance(at1,:)
end do

deallocate(coord)
deallocate(mass)
deallocate(distance)

end program main
