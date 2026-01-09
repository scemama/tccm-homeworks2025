program main
use read_xyz_module
implicit none

character(len=100) :: input_file
integer :: Natoms

input_file = 'inp.txt'
Natoms = read_Natoms(input_file)

write(6,*) 'Number of atoms: ', Natoms

end program main
