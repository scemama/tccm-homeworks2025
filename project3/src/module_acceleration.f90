module acceleration
contains
        subroutine compute_acc(nat, coord, mass, distance, epsilon, sigma, acceleration)

                implicit none

                integer                       :: i, j 
                ! i is the number of each atom we are computing the acceleration of
                ! j is the number of each of the rest of the atoms, interacting with i
                integer, intent(in)           :: nat
                double precision, intent(in)  :: coord(nat, 3)
                double precision, intent(in)  :: mass(nat)
                double precision, intent(in)  :: distance(nat, nat)
                double precision, intent(in)  :: epsilon, sigma
                double precision, intent(out) :: acceleration(nat, 3)
                double precision :: r, u_ij, a_x, a_y, a_z

                ! Loop that iterates over every atoms (from atom 1 to atom 'nat')
                do i = 1, nat
                
                        ! Initialization of the acceleration in each coordinate for atom i to 0
                        a_x = 0.00d0
                        a_y = 0.00d0
                        a_z = 0.00d0
                
                        ! Loop that iterates over every atom interacting with i
                        do j = 1, nat
                        
                                ! Distance between atom i and atom j
                                r = distance(i, j)
                        
                                ! Conditional to compute the interaction between an atom and itself (distance = 0)
                                if (r > 0.00d0) then
                                
                                        ! Interaction force module
                                        u_ij = ( 24.00d0 * ( epsilon / r ) ) * ( ( ( sigma / r ) ** 6.00d0 )&
                                                - 2.00d0 * ( sigma / r ) ** 12.00d0 ) 
                               
                                        ! Sumation part of the formula (for each component) that iterates only 
                                        ! Over the interacting atoms with i 
                                        a_x = a_x + u_ij * ( ( coord(i, 1) - coord(j, 1) ) / ( r ) )   
                                        a_y = a_y + u_ij * ( ( coord(i, 2) - coord(j, 2) ) / ( r ) )
                                        a_z = a_z + u_ij * ( ( coord(i, 3) - coord(j, 3) ) / ( r ) )
                        
                                endif
                
                        end do
                
                        ! Storing of the acceleration vector in the double precision array "acceleration"
                        ! x coordinate of atom i (1)    
                        acceleration(i, 1) = - ( 1.00d0 / mass(i) ) * a_x
                        ! y coordinate of atom i (2)
                        acceleration(i, 2) = - ( 1.00d0 / mass(i) ) * a_y
                        ! z coordinate of atom i (3)
                        acceleration(i, 3) = - ( 1.00d0 / mass(i) ) * a_z
        
                end do

        end subroutine compute_acc

endmodule
