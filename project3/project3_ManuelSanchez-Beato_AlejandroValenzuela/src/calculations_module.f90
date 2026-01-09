module calculations_module
    implicit none
contains

    !> @brief Computes the Lennard-Jones potential for the system.
    !> @param epsilon The depth of the potential well (kJ/mol).
    !> @param sigma The finite distance at which the inter-particle potential is zero (nm).
    !> @param Natoms The number of atoms in the system.
    !> @param distance The matrix of distances between atoms.
    !> @return The Lennard-Jones potential (kJ/mol).
    double precision function V_LJ(epsilon,sigma,Natoms,distance) result(V)
        implicit none
        integer :: atom1, atom2
        double precision, intent(in) :: epsilon, sigma
        integer, intent(in) :: Natoms
        double precision, intent(in) :: distance(Natoms,Natoms)
        double precision :: V_temp

        ! Compute Lennard-Jones potential
        V = 0
        do atom1=1,Natoms
            do atom2=(atom1+1),Natoms
                V_temp = 4*epsilon*(((sigma/distance(atom1,atom2))**12)-((sigma/distance(atom1,atom2))**6))
                V = V + V_temp ! V has the units of epsilon: kJ/mol
            end do
        end do
    end function V_LJ

    !> @brief Computes the total kinetic energy of the system.
    !> @param Natoms The number of atoms in the system.
    !> @param velocity The matrix of atomic velocities.
    !> @param mass The matrix of atomic masses.
    !> @return The total kinetic energy (kJ/mol).
    double precision function E_T(Natoms, velocity, mass) result(T)
        implicit none
        integer, intent(in) :: Natoms
        integer :: atom1, coord
        double precision, intent(in) :: velocity(Natoms, 3)
        double precision, intent(in) :: mass(Natoms)
        double precision :: T_temp, T_i, vel, vel_temp, suma
        integer :: i,j  ! i row; j column

        ! Compute Total Kinetic Energy
        T_temp = 0.0

        do atom1=1, Natoms
            vel = 0
            do coord=1, 3
                ! Velocity module calculation vel=sqrt(v_x**2 + v_y**2 + v_z**2)
                vel_temp = velocity(atom1,coord) * velocity(atom1,coord)  ! v_coord**2
                vel = vel + vel_temp  ! sum v_coord**2 coord=x,y,z
            end do
            vel = sqrt(vel)  ! Velocity module
            T_i = mass(atom1)*(vel*vel)  ! Mass*(Velocity**2)
            T_temp = T_temp + T_i  ! Summatory
        end do

        T = T_temp/2 ! Already in good units: 1 g*nm^2*mol^-1*ps^-2 = 1 kJ/mol
    end function E_T

    !> @brief Computes the total energy of the system.
    !> @param V The potential energy of the system (kJ/mol).
    !> @param T The kinetic energy of the system (kJ/mol).
    !> @return The total energy of the system (kJ/mol).
    double precision function E_tot(V,T) result(E_t)
        implicit none
        double precision, intent(in) :: V
        double precision, intent(in) :: T

        ! Compute Total Energy
        E_t = V + T
    end function E_tot

    !> @brief Computes the atomic accelerations due to interatomic forces.
    !> @param Natoms The number of atoms.
    !> @param coord The atomic coordinates.
    !> @param mass The atomic masses.
    !> @param distance The matrix of distances between atoms.
    !> @param acceleration The matrix to store atomic accelerations.
    !> @param sigma The parameter for Lennard-Jones potential.
    !> @param epsilon The parameter for Lennard-Jones potential.
    subroutine compute_acc(Natoms, coord, mass, distance, acceleration, sigma, epsilon)
        implicit none
        integer, intent(in) :: Natoms
        double precision, intent(in) :: coord(Natoms,3)
        double precision, intent(in) :: mass(Natoms)
        double precision, intent(in) :: distance(Natoms,Natoms)
        double precision, intent(out) :: acceleration(Natoms,3)
        integer :: atom1, atom2, xyz
        double precision :: U, a_x, a_y, a_z
        double precision, intent(in) :: sigma, epsilon

        acceleration = 0.0d0
        ! Calculate the acceleration

        do atom1=1,Natoms
         do atom2=1,Natoms
          do xyz=1,3
           if (atom1 .eq. atom2) cycle
            U = 24.0 *(epsilon/(distance(atom1,atom2)))*((sigma/distance(atom1,atom2))**6-(2*(sigma/distance(atom1,atom2))**12))
            acceleration(atom1,xyz) = acceleration(atom1,xyz) + U * ((coord(atom1,xyz)-coord(atom2,xyz))/distance(atom1,atom2))
          end do
         end do
         acceleration(atom1,:) = 24*(-acceleration(atom1,:))/mass(atom1) ! Units nm*ps^-2
        end do
    end subroutine compute_acc

end module calculations_module

