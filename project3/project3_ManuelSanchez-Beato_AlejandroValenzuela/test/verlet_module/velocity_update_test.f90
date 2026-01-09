program main
use verlet_module

integer :: Natoms
double precision, allocatable :: velocity(:,:)
double precision, allocatable :: new_velocity(:,:)
double precision, allocatable :: acceleration(:,:)
double precision, allocatable :: new_acceleration(:,:)
double precision :: time_step
integer :: atom1

Natoms = 4
time_step = 0.02

allocate(velocity(Natoms,3))
allocate(new_velocity(Natoms,3))
allocate(acceleration(Natoms,3))
allocate(new_acceleration(Natoms,3))

new_acceleration(1,:) = (/11.0, 12.0, 13.0/)
new_acceleration(2,:) = (/12.0, 13.0, 14.0/)
new_acceleration(3,:) = (/13.0, 14.0, 15.0/)
new_acceleration(4,:) = (/14.0, 15.0, 16.0/)

write(6,*) 'Coordinates matrix: '
do atom1=1,Natoms
 write(6,*) new_velocity(atom1,:)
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

new_velocity(:,:) = 0.0d0

call velocity_update(Natoms, velocity, new_velocity, acceleration, new_acceleration, time_step)

write(6,*)
write(6,*) 'New velocity matrix: '
do atom1=1,Natoms
 write(6,*) new_velocity(atom1,:)
end do

deallocate(velocity)
deallocate(new_velocity)
deallocate(acceleration)
deallocate(new_acceleration)

end program main
