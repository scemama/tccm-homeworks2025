module energies
        implicit none

        contains
        
        double precision function V(nat, distance, epsilon, sigma)
                implicit none

                integer, intent(in) :: nat
                double precision, intent(in) :: distance(nat, nat)

                integer :: i, j, iu
                double precision :: r, sr6, sr12
                double precision :: epsilon, sigma
                
                !Initialization of the potential energy variable to 0
                V = 0.0d0
                !Loop to compute the Lennard Jones potential               
                do i = 1, nat
                        do j = i+1, nat
                                r = distance(i, j)
                                if (r > 0.0d0) then
                                        sr6 = (sigma/r)**6
                                        sr12 = (sigma/r)**12
                                        V = V + 4.0d0*epsilon*(sr12-sr6)
                                endif
                        enddo
                enddo

        end function V

        ! function for computing the kinetic energy
        double precision function T_kinetic(nat, velocity, mass)
                integer, intent(in) :: nat
                integer :: i
                double precision, intent(in) :: velocity(nat, 3)
                double precision, intent(in) :: mass(nat)
                
                ! initialization of the kinetic energy variable to 0
                T_kinetic = 0.00d0
                
                ! loop that iterates over all the atoms (from 1 to 'nat')
                do i = 1, nat
                        ! sumation part of the formula that iterates over all atoms
                        T_kinetic = T_kinetic + (mass(i) * ((velocity(i, 1))**2 + (velocity(i, 2))**2 + (velocity(i, 3))**2))
                end do
                
                ! applying of the formula
                T_kinetic = 0.5d0 * T_kinetic

        end function T_kinetic
        
        ! function for computing the total energy
        double precision function E_total(kin_e, pot_e)
                double precision, intent(in) :: kin_e, pot_e
                
                ! applying of the formula
                E_total = kin_e + pot_e

        end function E_total

end module energies
