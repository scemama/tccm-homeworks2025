program main
 use verlet_module
 implicit none
 
 integer :: Natoms
 double precision, allocatable :: coord(:,:)
 double precision, allocatable :: velocity(:,:)
 double precision, allocatable :: acceleration(:,:)
 double precision :: time_step
 double precision, allocatable :: new_coord(:,:)
 integer :: atom1
 
 Natoms = 4
 time_step = 0.02
 
 allocate(coord(Natoms,3))
 allocate(velocity(Natoms,3))
 allocate(acceleration(Natoms,3))
 allocate(new_coord(Natoms,3))
 
 coord(1,:) = (/1.0, 2.0, 3.0/)
 coord(2,:) = (/2.0, 3.0, 4.0/)
 coord(3,:) = (/3.0, 4.0, 5.0/)
 coord(4,:) = (/4.0, 5.0, 6.0/)
 
 write(6,*) 'Coordinates matrix: '
 do atom1=1,Natoms
  write(6,*) coord(atom1,:)
 end do
 
 velocity(1,:) = (/1.0, 2.0, 3.0/)
 velocity(2,:) = (/2.0, 3.0, 4.0/)
 velocity(3,:) = (/3.0, 4.0, 5.0/)
 velocity(4,:) = (/4.0, 5.0, 6.0/)
 
 write(6,*)
 write(6,*) 'Velocity matrix: '
 do atom1=1,Natoms
  write(6,*) velocity(atom1,:)
 end do
 
 acceleration(1,:) = (/1.0, 2.0, 3.0/)
 acceleration(2,:) = (/2.0, 3.0, 4.0/)
 acceleration(3,:) = (/3.0, 4.0, 5.0/)
 acceleration(4,:) = (/4.0, 5.0, 6.0/)
 
 write(6,*)
 write(6,*) 'Acceleration matrix: '
 do atom1=1,Natoms
  write(6,*) acceleration(atom1,:)
 end do
 new_coord(:,:) = 0.0d0
 
 call position_update(Natoms, coord, new_coord, velocity, acceleration, time_step)
 
 write(6,*)
 write(6,*) 'Updated coordinates matrix: '
 do atom1=1,Natoms
  write(6,*) new_coord(atom1,:)
 end do
 
 deallocate(coord)
 deallocate(velocity)
 deallocate(acceleration)
 deallocate(new_coord)
 
end program main
