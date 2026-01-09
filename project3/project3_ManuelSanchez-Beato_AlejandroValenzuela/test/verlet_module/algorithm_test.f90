program main
use verlet_module

integer :: Natoms
double precision, allocatable :: coord(:,:)
double precision, allocatable :: new_coord(:,:)
double precision, allocatable :: distance(:,:)
double precision, allocatable :: mass(:)
double precision, allocatable :: velocity(:,:)
double precision, allocatable :: new_velocity(:,:)
double precision, allocatable :: acceleration(:,:)
double precision, allocatable :: new_acceleration(:,:)
double precision :: time_step
integer :: atom1

Natoms = 4
time_step = 0.02

allocate(coord(Natoms,3))
allocate(new_coord(Natoms,3))
allocate(distance(Natoms,Natoms))
allocate(mass(Natoms))
allocate(velocity(Natoms,3))
allocate(new_velocity(Natoms,3))
allocate(acceleration(Natoms,3))
allocate(new_acceleration(Natoms,3))

coord(1,:) = (/1.0, 2.0, 3.0/)
coord(2,:) = (/2.0, 3.0, 4.0/)
coord(3,:) = (/3.0, 4.0, 5.0/)
coord(4,:) = (/4.0, 5.0, 6.0/)

write(6,*) 'Coordinates matrix: '
do atom1=1,Natoms
 write(6,*) coord(atom1,:)
end do

distance(1,:) = (/0.0, 2.0, 3.0, 4.0/)
distance(2,:) = (/2.0, 0.0, 3.0, 4.0/)
distance(3,:) = (/3.0, 3.0, 0.0, 4.0/)
distance(4,:) = (/4.0, 4.0, 4.0, 0.0/)

write(6,*) 
write(6,*) 'Distance matrix: '
do atom1=1,Natoms
 write(6,*) distance(atom1,:)
end do

mass=[12,12,12,12]
write(6,*)
write(6,*) 'Masses: ', mass

!velocity(1,:) = (/1.0, 2.0, 3.0/)
!velocity(2,:) = (/2.0, 3.0, 4.0/)
!velocity(3,:) = (/3.0, 4.0, 5.0/)
!velocity(4,:) = (/4.0, 5.0, 6.0/)

velocity = 0.0d0

write(6,*)
write(6,*) 'Velocity matrix: '
do atom1=1,Natoms
 write(6,*) velocity(atom1,:)
end do

!acceleration(1,:) = (/0.001, 0.002, 0.003/)
!acceleration(2,:) = (/0.002, 0.003, 0.004/)
!acceleration(3,:) = (/0.003, 0.004, 0.005/)
!acceleration(4,:) = (/0.004, 0.005, 0.006/)

call compute_acc(Natoms, coord, mass, distance, acceleration)

write(6,*)
write(6,*) 'Acceleration matrix: '
do atom1=1,Natoms
 write(6,*) acceleration(atom1,:)
end do

call verlet_algorithm(Natoms,coord,new_coord,velocity,new_velocity,acceleration,new_acceleration,mass,distance,time_step)

write(6,*)
write(6,*) 'Updated coordinates matrix: '
do atom1=1,Natoms
 write(6,*) new_coord(atom1,:)
end do

write(6,*)
write(6,*) 'Updated velocity matrix: '
do atom1=1,Natoms
 write(6,*) new_velocity(atom1,:)
end do

write(6,*)
write(6,*) 'Updated acceleration matrix: '
do atom1=1,Natoms
 write(6,*) new_acceleration(atom1,:)
end do

deallocate(coord)
deallocate(new_coord)
deallocate(distance)
deallocate(mass)
deallocate(velocity)
deallocate(new_velocity)
deallocate(acceleration)
deallocate(new_acceleration)

end program main

