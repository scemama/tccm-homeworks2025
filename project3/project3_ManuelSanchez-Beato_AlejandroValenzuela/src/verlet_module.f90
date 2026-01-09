module verlet_module
    use calculations_module
    use read_xyz_module
    implicit none
contains

    !> @brief Updates the positions of the atoms based on current velocities and accelerations.
    !> @param Natoms The number of atoms.
    !> @param coord The atomic coordinates.
    !> @param new_coord The updated coordinates.
    !> @param velocity The atomic velocities.
    !> @param acceleration The atomic accelerations.
    !> @param time_step The time step for the simulation.
    subroutine position_update(Natoms, coord, new_coord, velocity, acceleration, time_step)
        implicit none
        integer, intent(in) :: Natoms
        double precision, intent(in) :: coord(Natoms,3)
        double precision, intent(in) :: velocity(Natoms,3)
        double precision, intent(in) :: acceleration(Natoms,3)
        double precision, intent(in) :: time_step
        double precision, intent(out) :: new_coord(Natoms,3)
        integer :: atom1

        do atom1=1,Natoms
            new_coord(atom1,:) = coord(atom1,:) + velocity(atom1,:)*time_step + acceleration(atom1,:)*(time_step*time_step/2)
        end do

    end subroutine position_update

    !> @brief Updates the velocities of the atoms based on current accelerations.
    !> @param Natoms The number of atoms.
    !> @param velocity The atomic velocities.
    !> @param new_velocity The updated velocities.
    !> @param acceleration The atomic accelerations.
    !> @param time_step The time step for the simulation.
    subroutine velocity_update(Natoms, velocity, new_velocity, acceleration, time_step)
        implicit none
        integer, intent(in) :: Natoms
        double precision, intent(in) :: velocity(Natoms,3)
        double precision, intent(out) :: new_velocity(Natoms,3)
        double precision, intent(in) :: acceleration(Natoms,3)
        double precision, intent(in) :: time_step
        integer :: atom1

        do atom1=1,Natoms
            new_velocity(atom1,:) = velocity(atom1,:) + acceleration(atom1,:)*time_step/2
        end do

    end subroutine velocity_update

    !> @brief Performs the full Verlet algorithm to update positions, velocities, and accelerations.
    !> @param Natoms The number of atoms.
    !> @param coord The atomic coordinates.
    !> @param new_coord The updated coordinates.
    !> @param velocity The atomic velocities.
    !> @param new_velocity The updated velocities.
    !> @param acceleration The atomic accelerations.
    !> @param new_acceleration The updated accelerations.
    !> @param mass The atomic masses.
    !> @param distance The distances between atoms.
    !> @param time_step The time step for the simulation.
    !> @param sigma The parameter for Lennard-Jones potential.
    !> @param epsilon The parameter for Lennard-Jones potential.
    subroutine verlet_algorithm(Natoms, coord, new_coord, velocity, new_velocity, acceleration, new_acceleration, mass, distance, &
    time_step, sigma, epsilon)
        implicit none
        integer, intent(in) :: Natoms
        double precision, intent(in) :: coord(Natoms,3)
        double precision, intent(out) :: new_coord(Natoms,3)
        double precision, intent(in) :: velocity(Natoms,3)
        double precision, intent(out) :: new_velocity(Natoms,3)
        double precision, intent(in) :: acceleration(Natoms,3)
        double precision, intent(out) :: new_acceleration(Natoms,3)
        double precision, intent(in) :: mass(Natoms)
        double precision, intent(inout) :: distance(Natoms,Natoms)
        double precision, intent(in) :: time_step
        double precision, intent(in) :: sigma
        double precision, intent(in) :: epsilon
        double precision :: P_En
        double precision :: K_En
        double precision :: Tot_En
        integer :: iter, i
        double precision :: coord_mod(Natoms,3), velocity_mod(Natoms,3), acceleration_mod(Natoms,3)

        open(12,file='dyn.xyz')
        coord_mod = coord
        velocity_mod = velocity
        acceleration_mod = acceleration
        do iter=1,1000
         call position_update(Natoms, coord_mod, new_coord, velocity_mod, acceleration_mod, time_step)
         coord_mod = new_coord
         new_coord = 0.0d0
         call compute_distances(Natoms, coord_mod, distance)
         call velocity_update(Natoms, velocity_mod, new_velocity, acceleration_mod, time_step)
         velocity_mod = new_velocity
         new_velocity = 0.0d0
         call compute_acc(Natoms, coord_mod, mass, distance, new_acceleration, sigma, epsilon)
         acceleration_mod = new_acceleration
         new_acceleration = 0.0d0
         call velocity_update(Natoms, velocity_mod, new_velocity, acceleration_mod, time_step)
         velocity_mod = new_velocity
         new_velocity = 0.0d0
         if (modulo(iter,10)==0) then
         new_coord = coord_mod
         new_velocity = velocity_mod
         new_acceleration = acceleration_mod
         K_En = E_T(Natoms, new_velocity, mass)
         P_En = V_LJ(epsilon, sigma, Natoms, distance)
         Tot_En = E_tot(P_En, K_En)
         write(12,*) Natoms
write(12,*) 'Iteration:', iter,'Potential Energy(kJ/mol):',P_En,'Kinetic Energy(kJ/mol):',K_En,'Total Energy(kJ/mol):',Tot_En
         do i=1,Natoms
          write(12,*) 'Ar', (new_coord(i,:)*10)
         end do
         end if
        end do
        close(12)
    end subroutine verlet_algorithm

end module verlet_module

