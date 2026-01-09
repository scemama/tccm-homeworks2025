module read_xyz_module
    implicit none
contains

    !> @brief Reads the number of atoms from the input file.
    !> @param input_file The XYZ file containing the atomic data.
    !> @return The number of atoms read from the file.
    integer function read_Natoms(input_file) result(Natoms)
        implicit none

        character(len=100), intent(in) :: input_file
        
        open(unit=12, file=input_file, status='old')
        read(12, *) Natoms
        
        close(12)
    
    end function read_Natoms

    !> @brief Reads the atomic coordinates and masses from the input file.
    !> @param input_file The XYZ file containing the atomic data.
    !> @param Natoms The number of atoms in the system.
    !> @param coord The matrix to store atomic coordinates.
    !> @param mass The matrix to store atomic masses.
    subroutine read_molecule(input_file, Natoms, coord, mass)
        implicit none
        integer :: i, j
        character(8), intent(in) :: input_file
        integer, intent(in) :: Natoms
        double precision, intent(out) :: coord(Natoms,3)
        double precision, intent(out) :: mass(Natoms)
        double precision :: temp(4)
   
        open(unit=12, file=input_file, status='old')
   
        read(12,*)
        read(12,*)
   
        do i=1, Natoms
            read(12,*) (temp(j), j=1, 4)
            do j=1,4
                if (j .eq. 4) then
                    mass(i) = temp(j)
                else
                    coord(i,j) = temp(j)
                end if
            end do
        end do
    
        close(12)
    
    end subroutine read_molecule

    
    !> @brief Computes iteratomic distances.
    !> @param Natoms The number of atoms in the system.
    !> @param coord The matrix to store atomic coordinates.
    !> @param distances The matrix to store atomic distances.
    ! Subroutine to calculate internuclear distances
    subroutine compute_distances(Natoms, coord, distance)
     implicit none
     integer :: atom1, atom2, xyz
     integer, intent(in) :: Natoms
     double precision, intent(in) :: coord(Natoms,3)
     double precision, intent(out) :: distance(Natoms,Natoms)
     double precision :: d, d_temp
    
     distance(:,:) = 0.d0
     d=0.d0
    
     do atom1=1,Natoms
      distance(atom1,atom1)=0 
      do atom2=1,Natoms 
       do xyz=1,3  
        d_temp = (coord(atom2,xyz)-coord(atom1,xyz))**2
        d = d + d_temp
       end do
       distance(atom1,atom2) = sqrt(d)
       d=0
      end do
     end do
    end subroutine compute_distances

end module read_xyz_module

