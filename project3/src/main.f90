program dynamic
  use subroutines
  use energies
  use verlet
  use acceleration

  implicit none
  integer, parameter :: rk = selected_real_kind(14,17)
  integer, parameter :: ik = selected_int_kind(8)
  integer(ik) :: nat, nconf
  integer :: step, nsteps, M, iu_out, iu_xyz, i
  real(rk), allocatable :: coord_in(:,:,:), boxlen(:,:)
  real(rk), allocatable :: coord(:,:), vel(:,:), acc(:,:), distance(:,:), mass(:)
  real(rk) :: dt
  real(rk) :: epsilon, sigma
  real(rk) :: Vlj, Tkin, Etot
  real(rk) :: time_ps

  ! -------------------------
  ! Parameters of the statement
  ! -------------------------
  dt     = 0.02_rk
  nsteps = 1000
  M      = 10

  epsilon = 0.997_rk
  sigma   = 3.405_rk

  ! -------------------------
  ! Input reading
  ! -------------------------
  call Read_xyz(nat, nconf, coord_in, boxlen)

  allocate(coord(nat,3), vel(nat,3), acc(nat,3), distance(nat,nat), mass(nat))

  ! Use the first configuration as a initial state
  do i = 1, nat
     coord(i,1) = coord_in(1,i,1)
     coord(i,2) = coord_in(2,i,1)
     coord(i,3) = coord_in(3,i,1)
     mass(i)    = coord_in(4,i,1)
  end do

  vel(:,:) = 0.0_rk

  ! -------------------------
  ! Initial: distances + acceleration a(0)
  ! -------------------------
  call compute_distances(nat, coord, distance)
  call compute_acc(nat, coord, mass, distance, epsilon, sigma, acc)

  ! -------------------------
  ! open outputs
  ! -------------------------
  open(newunit=iu_out, file="dyn.out", status="old", position="append", action="write")
  write(iu_out,*) ""
  write(iu_out,*) "Starting MD with Velocity-Verlet:"
  write(iu_out,'(A,F17.4)') "dt = ", dt
  write(iu_out,'(A,I13)')    "nsteps = ", nsteps
  write(iu_out,'(A,I6)')    "write every M = ", M
  close(iu_out)

  open(newunit=iu_xyz, file="trajectory.xyz", status="replace", action="write")

  ! -------------------------
  ! Dynamic loop. Here it starts the dynamic
  ! -------------------------
  do step = 0, nsteps

     ! Energies (with the corresponding functions)
     Vlj  = V(nat, distance, epsilon, sigma)
     Tkin = T_kinetic(nat, vel, mass)
     Etot = E_total(Tkin, Vlj)

     ! Write xyz each M step (includes step=0)
     if (mod(step, M) == 0) then
        time_ps = step * dt
        write(iu_xyz,'(I0)') nat
        write(iu_xyz,'(A,I1,A,F10.4,A,3(1X,F14.6))') "step=", step, " time(ps)=", time_ps, &
                                                     "                  T V E (kJ/mol) =", Tkin, Vlj, Etot
        do i = 1, nat
           write(iu_xyz,'(A,3(1X,F12.6))') "Ar", coord(i,1), coord(i,2), coord(i,3)
        end do
     end if

     ! If we've reached the last step, we won't update anymore.
     if (step == nsteps) exit

     ! Verlet step
     call verlet_step(nat, dt, coord, vel, mass, epsilon, sigma, distance, acc)

  end do

  close(iu_xyz)

end program dynamic
