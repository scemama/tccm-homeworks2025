module verlet
  use subroutines          ! Compute_distances
  use acceleration  ! Compute_acc
contains
  ! Velocity-Verlet (one step)
  subroutine verlet_step(nat, dt, coord, vel, mass, epsilon, sigma, distance, acc)
    implicit none
    integer, parameter :: rk = selected_real_kind(14,17)
    integer, intent(in)     :: nat
    real(rk), intent(in)    :: dt
    real(rk), intent(inout) :: coord(nat,3)
    real(rk), intent(inout) :: vel(nat,3)
    real(rk), intent(in)    :: mass(nat)
    real(rk), intent(in)    :: epsilon, sigma
    real(rk), intent(inout) :: distance(nat,nat)
    real(rk), intent(inout) :: acc(nat,3)

    real(rk) :: acc_new(nat,3)

    ! 1) Positions
    coord(:,:) = coord(:,:) + vel(:,:)*dt + 0.5_rk*acc(:,:)*dt*dt

    ! 2) Mean velocity
    vel(:,:) = vel(:,:) + 0.5_rk*acc(:,:)*dt

    ! 3) New distances + accelerations
    call compute_distances(nat, coord, distance)
    call compute_acc(nat, coord, mass, distance, epsilon, sigma, acc_new)

    ! 4) Finish speeds
    vel(:,:) = vel(:,:) + 0.5_rk*acc_new(:,:)*dt

    acc(:,:) = acc_new(:,:)

  end subroutine verlet_step

end module verlet
