program main
 use calculations_module
 implicit none

 integer :: Natoms, i
 double precision, allocatable :: coord(:,:), mass(:), distance(:,:), acceleration(:,:)

 Natoms = 4
 allocate(coord(Natoms,3))
 allocate(mass(Natoms))
 allocate(distance(Natoms,Natoms))
 allocate(acceleration(Natoms,3))

coord(1,:) = (/1.0, 2.0, 3.0/)
coord(2,:) = (/2.0, 3.0, 4.0/)
coord(3,:) = (/3.0, 4.0, 5.0/)
coord(4,:) = (/4.0, 5.0, 6.0/)

 
 write(6,*) 'Coordinates matrix is: '
 do i=1,Natoms
  write(6,*) coord(i,:)
 end do

 mass=[120.0,120.0,120.0,120.0]
 
 distance(1,:) = (/0.0, 2.0, 3.0, 4.0/)
 distance(2,:) = (/2.0, 0.0, 3.0, 4.0/)
 distance(3,:) = (/3.0, 3.0, 0.0, 4.0/)
 distance(4,:) = (/4.0, 4.0, 4.0, 0.0/)

 call compute_acc(Natoms, coord, mass, distance, acceleration)

 write(6,*) 'Acceleration matrix: '
 do i=1,Natoms
  write(6,*) acceleration(i,:)
 end do

 deallocate(coord)
 deallocate(mass)
 deallocate(distance)
 deallocate(acceleration)

end program main
