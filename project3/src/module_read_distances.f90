module subroutines  
contains 

     subroutine Read_xyz(nat,nconf,coord,boxlen) !Subroutine that reads xyz/input coordinate files 
               
                !Variable initialization
                implicit none   
                integer, parameter :: rk = selected_real_kind(14,17) 
                integer, parameter :: ik = selected_int_kind(8) 
                character(len=200) :: lines
                integer(ik) :: i,j,ierror,nlin,ios 
                integer(ik),intent(out) :: nat,nconf  
                real(rk),allocatable,intent(out) :: coord(:,:,:),boxlen(:,:)
                
                !Open files
                open(unit=100, file='inp.txt')  
                open(unit=200, file='dyn.out')  
                
                !Write in dyn.out
                write(200,*) "Reading .xyz file..."
                write(200,*) ""                     
                
                !Read and count the lines of inp.txt
                i=0                                      
                do                                              
                 read(100,'(A)',IOSTAT=ierror) lines      
                 if (ierror.ne.0) exit                  
                 i=i+1                                  
                enddo                                   
                nlin=i       

                !Read from inp.txt the number of atoms and the number of configurations
                rewind(100) 
                read(100,*) nat 
                nconf=nlin/(nat+2) 
                rewind(100) 

                !For the Output
                write(200,'(A,I5)') "number of lines in the file: ", nlin
                write(200,'(A,I17)') "number of atoms: ", nat
                write(200,'(A,I8)') "number of configurations: ", nconf
                write(200,*) ""
                write(200,*) "Check if file parameters have been read correctly!!!"
                write(200,*) ""

                allocate(coord(4,nat,nconf),boxlen(3,nconf)) 
                boxlen(:,:) = 0.0_rk 
                
                !Extract the coordinates of the atoms from inp.txt, and print them on dyn.out
                do i=1,nconf                 
                  read(100,*) nat            
                  read(100,'(A)') lines                      
                  ios = 0                                              
                  read(lines,*,iostat=ios) boxlen(:,i)       
                  if (ios /= 0) boxlen(:,i) = 0.0_rk          
                  write(200,*) "box parameters = ", boxlen(:,i)   
                  write(200,*) ""
                  write(200,*) "============Initial coordinates x,y,z and mass of each atom============" 
                    do j=1,nat               
                       read(100,*) coord(:,j,i) 
                       write(200,*) coord(:,j,i)   
                    enddo
                enddo

                close(100) 
                close(200) 

     endsubroutine !Read_xyz(nat,nconf,coord,boxlen)
     
     subroutine Distances(coord,distance,nat) !Subroutine that calculates the distances between the atoms
                
                !Variable initialization
                implicit none
                integer, parameter :: rk = selected_real_kind(14,17)
                integer, parameter :: ik = selected_int_kind(8)
                integer(ik),intent(in) :: nat 
                real(rk),allocatable,intent(in) :: coord(:,:,:)
                real(rk),allocatable,intent(out) :: distance(:,:)
                integer(ik) :: i,j
                
                !Open dyn.out file
                open(unit=200, file='dyn.out', status='old', position='append') 

                allocate(distance(nat,nat))

                ! Distance 1-2
                distance(1,2) = sqrt( (coord(1,2,1)-coord(1,1,1))**2 &
                                    + (coord(2,2,1)-coord(2,1,1))**2 &
                                    + (coord(3,2,1)-coord(3,1,1))**2 )
                distance(2,1) = distance(1,2)

                ! Distance 2-3
                distance(2,3) = sqrt( (coord(1,3,1)-coord(1,2,1))**2 &
                                    + (coord(2,3,1)-coord(2,2,1))**2 &
                                    + (coord(3,3,1)-coord(3,2,1))**2 )
                distance(3,2) = distance(2,3)

                ! Distance 3-1
                distance(3,1) = sqrt( (coord(1,1,1)-coord(1,3,1))**2 &
                                    + (coord(2,1,1)-coord(2,3,1))**2 &
                                    + (coord(3,1,1)-coord(3,3,1))**2 )
                distance(1,3) = distance(3,1)
                
                !Write the distances in dyn.out
                write(200,*) "" 
                write(200,*) "The distances matrix is:" 
                do i = 1, nat
                   do j = 1, nat
                      write(200,'(F12.6)', advance='no') distance(i,j)
                   enddo
                      write(200,*) ""
                enddo

                close(200)

     endsubroutine !Distances(coord,distance,nat)

          subroutine compute_distances(nat, coord, distance)

                !Variable initialization
                implicit none
                integer, parameter :: rk = selected_real_kind(14,17)
                integer, parameter :: ik = selected_int_kind(8)

                integer(ik), intent(in) :: nat
                real(rk), intent(in)    :: coord(nat,3)
                real(rk), intent(out)   :: distance(nat,nat)

                integer(ik) :: i, j
                real(rk) :: dx, dy, dz

                distance(:,:) = 0.0_rk

                do i = 1, nat
                   do j = i+1, nat
                      dx = coord(j,1) - coord(i,1)
                      dy = coord(j,2) - coord(i,2)
                      dz = coord(j,3) - coord(i,3)
                      distance(i,j) = sqrt(dx*dx + dy*dy + dz*dz)
                      distance(j,i) = distance(i,j)
                   end do
                end do

     end subroutine compute_distances

endmodule 
