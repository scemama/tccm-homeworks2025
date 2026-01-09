program main
    use read_xyz_module
    use calculations_module
    use verlet_module
    implicit none

    character(len=100) :: input_file
    integer :: Natoms, atom1, atom2
    double precision, allocatable :: coord(:,:), distance(:,:), acceleration (:,:), velocity(:,:)
    double precision, allocatable :: new_coord(:,:), new_velocity(:,:), new_acceleration(:,:), mass(:)
    double precision :: epsilon, sigma, LJ_potential, time_step

    !> @brief Reads the input file, initializes the matrices, and runs molecular dynamics.
    !> @param input_file The input file containing XYZ data.
    input_file = 'inp.txt'
    Natoms = read_Natoms(input_file)

    !> @brief Allocates memory for coordinate, mass, and distance matrices.
    !> @param coord The coordinates matrix.
    !> @param mass The atomic masses matrix.
    !> @param distance The atomic distances matrix.
    !> @param acceleration The acceleration vectors matrix.
    !> @param velocity The velocity vectors matrix.
    allocate(coord(Natoms,3))
    allocate(mass(Natoms))
    allocate(distance(Natoms,Natoms))
    allocate(acceleration(Natoms,3))
    allocate(velocity(Natoms,3))
    allocate(new_coord(Natoms,3))
    allocate(new_velocity(Natoms,3))
    allocate(new_acceleration(Natoms,3))
    
    write(6,*) '------------------------------------------------------------------------'
    write(6,*) 'Molecular Dynamic Program'
    write(6,*) '------------------------------------------------------------------------'
    write(6,*) '1. Reading input file:', input_file
    time_step = 0.02
    !> @brief Calls the subroutine to read atomic coordinates and masses.
    call read_molecule(input_file, Natoms, coord, mass)

    !> @brief Converts coordinates from Angstroms to nanometers.
    do atom1=1, Natoms
        coord(atom1,:) = coord(atom1,:) / 10
    end do

    velocity(:,:) = 0.0d0
    write(6,*) '------------------------------------------------------------------------'
    write(6,*) "2. Initial MD Parameters"
    write(6,*) '------------------------------------------------------------------------'

    !> @brief Prints the atomic information including coordinates and velocities.
    write(6,*) "Number of atoms: "
    write(6,*) Natoms
    write(6,*)
    write(6,*) "Coordinate matrix: "
    do atom1=1,Natoms
        write(6,*) coord(atom1,:)*10
    end do
    write(6,*)
    write(6,*) "Velocity matrix: "
    do atom1=1,Natoms
        write(6,*) velocity(atom1,:)
    end do
    
    write(6,*)
    write(6,'(A12, 2F6.2)') "Time Step: ", time_step
    write(6,*) "Iterations:  100000"

    write(6,*) '------------------------------------------------------------------------'
    write(6,*) '3. Starting MD Simulation'
    write(6,*) '------------------------------------------------------------------------'
    write(6,*)
    write(6,*) 'This may take a while...'
    write(6,*) 
    write(6,*) 'Calculation has finished.'
    write(6,*) 'Writing energies and trajectory in: dyn.xyz'
    write(6,*)
    write(6,*) 'Final Results'
    !> @brief Calls the subroutine to calculate atomic distances.
    call compute_distances(Natoms, coord, distance)
    
    !> @brief Calls the function to compute Lennard-Jones potential.
    epsilon = 0.997 ! kJ/mol
    sigma = 0.3405 ! nm
    LJ_potential = V_LJ(epsilon, sigma, Natoms, distance)
    write(6,*)
    write(6,*) "Lennard-Jones potential:", LJ_potential

    !> @brief Calculates the acceleration of the system using Lennard-Jones potential.
    call compute_acc(Natoms, coord, mass, distance, acceleration, sigma, epsilon)

    write(6,*)
    write(6,*) 'Acceleration matrix: '
    do atom1=1,Natoms
        write(6,*) acceleration(atom1,:)
    end do

    !> @brief Updates coordinates, velocities, and accelerations in each iteration.
    call verlet_algorithm(Natoms,coord,new_coord,velocity,new_velocity,acceleration,new_acceleration,mass,distance,&
    time_step,sigma,epsilon)
    
    write(6,*) 'Coordinates matrix: '
    do atom1=1,Natoms
     write(6,*) new_coord(atom1,:)
    end do

    write(6,*)
    write(6,*) '         *****************************************************'
    write(6,*) '         *       The program has finished successfully       *'
    write(6,*) '         *****************************************************'
    write(6,*)
    write(6,*) '------------------------------------------------------------------------'

    !> @brief Deallocates memory for the arrays.
    deallocate(acceleration)
    deallocate(coord)
    deallocate(mass)
    deallocate(distance)
    deallocate(velocity)
    deallocate(new_coord)
    deallocate(new_velocity)
    deallocate(new_acceleration)
end program main

