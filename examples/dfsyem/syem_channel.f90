!this file import dfsyem module
module user
  use neko
  use dfsem
  use inflow_profile
  implicit none
  type(dfsem_t), save :: gen

contains

  ! Register user defined functions (see user_intf.f90)
  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    user%initial_conditions => initial_conditions
    user%mesh_setup => user_mesh_scale
    user%dirichlet_conditions => dirichlet_conditions
    user%preprocess => my_preprocess
    user%compute => my_compute
    user%initialize => my_init
  end subroutine user_setup

  ! Rescale mesh, we create a mesh with some refinement close to the wall.
  ! initial mesh: 0..4, -1..1, 0..1.5
  ! mesh size (4*pi,2*delta,4/3*pi)
  ! New mesh can easily be genreated with genmeshbox
  ! OBS refinement is not smooth and the constant values are a bit ad hoc.
  ! Stats converge close to reference DNS
  subroutine user_mesh_scale(msh, time)
    type(mesh_t), intent(inout) :: msh
    type(time_state_t), intent(in) :: time
    integer :: i, p, nvert

    real(kind=rp) :: d, y, viscous_layer, visc_el_h, el_h
    real(kind=rp) :: center_el_h, dist_from_wall
    integer :: el_in_visc_lay, el_in_y
    real(kind=rp) :: llx, llz

    ! target mesh size
    llx = 20.0_rp*pi
    llz = pi

    ! rescale mesh
    el_in_y = 18
    el_in_visc_lay = 2
    viscous_layer = 0.0888889
    el_h = 2.0_rp/el_in_y
    visc_el_h = viscous_layer/el_in_visc_lay
    center_el_h = (1.0_rp-viscous_layer)/(el_in_y/2-el_in_visc_lay)

    nvert = size(msh%points)
    do i = 1, nvert
       msh%points(i)%x(1) = llx/4.0_rp*msh%points(i)%x(1)
       y = msh%points(i)%x(2)
       if ((1-abs(y)) .le. (el_in_visc_lay*el_h)) then
          dist_from_wall = (1-abs(y))/el_h*visc_el_h
       else
          dist_from_wall = viscous_layer + (1-abs(y)- &
               el_in_visc_lay*el_h)/el_h*center_el_h
       end if
       if (y .gt. 0) msh%points(i)%x(2) = 1.0_rp - dist_from_wall
       if (y .lt. 0) msh%points(i)%x(2) = -1.0_rp + dist_from_wall
        msh%points(i)%x(3) = 2.0_rp/3.0_rp*llz*msh%points(i)%x(3)
    end do

  end subroutine user_mesh_scale

  ! User defined initial condition
  subroutine initial_conditions(scheme_name, fields)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: fields
    real(kind=rp) :: uvw(3), x, y, z
    type (field_t), pointer :: u, v, w
    integer :: i

    if (scheme_name .eq. 'fluid') then
       u => fields%get("u")
       v => fields%get("v")
       w => fields%get("w")

       do i = 1, u%size()
          x = u%dof%x%x(i,1,1,1)
          y = u%dof%y%x(i,1,1,1)
          z = u%dof%z%x(i,1,1,1)

          uvw = channel_ic(x, y, z)

          u%x(i,1,1,1) = uvw(1)
          v%x(i,1,1,1) = uvw(2)
          w%x(i,1,1,1) = uvw(3)
       end do
    end if
  end subroutine initial_conditions

  subroutine my_preprocess(time)
    type(time_state_t), intent(in) :: time
    if (pe_rank .eq. 0) print '(A,I0,A,ES12.5)', &
         'PRE   step ', time%tstep, '  t=', time%t
  end subroutine my_preprocess

  subroutine dirichlet_conditions(fields, bc, time)
    type(field_list_t), intent(inout) :: fields
    type(field_dirichlet_t), intent(in) :: bc
    type(time_state_t), intent(in) :: time
    type(field_t), pointer :: u, v, w
    integer :: i, k, n, unit
    real(kind=rp) :: y, d, prof(7)      ! prof = (U, uu, vv, ww, uv, k, eps)
    character(len=32) :: fname

    u => fields%get("u")
    v => fields%get("v")
    w => fields%get("w")

    n = bc%msk(0)                        ! number of inlet GLL points on this rank

    ! first call only: collect inlet points, compute sigma (writes sigma_rank*.dat)
        if (.not. allocated(gen%pt_idx)) &
         call gen%set_points(bc%facet_node_msk, bc%facet, bc%coef)

    ! gate dump: at step 1, every rank writes its own inlet points to a file
    if (time%tstep .eq. 1) then
       write(fname, '(A,I0,A)') 'inlet_prof_rank', pe_rank, '.dat'
       open(newunit=unit, file=trim(fname), status='replace')
       write(unit, '(A)') '# y d U uu vv ww uv k eps'
    end if

    do i = 1, n
       k = bc%msk(i)                     ! index of one inlet GLL point
       y = u%dof%y%x(k,1,1,1)
       d = wall_distance(y)
       prof = profile_eval(d)

       u%x(k,1,1,1) = prof(1)            ! mean velocity U(y)
       v%x(k,1,1,1) = 0.0_rp
       w%x(k,1,1,1) = 0.0_rp

       if (time%tstep .eq. 1) write(unit, '(9ES24.16)') y, d, prof
    end do

    if (time%tstep .eq. 1) close(unit)
  end subroutine dirichlet_conditions

  subroutine my_compute(time)
    type(time_state_t), intent(in) :: time
    type(field_t), pointer :: u
    real(kind=rp) :: err, err_glb
    integer :: i, ierr
    u => neko_registry%get_field("u")
    err = 0.0_rp
    do i = 1, u%size()
        if (abs(u%dof%x%x(i,1,1,1)) .lt. 1e-8_rp .and. &
           abs(abs(u%dof%y%x(i,1,1,1)) - 1.0_rp) .gt. 1e-8_rp) &
            err = max(err, abs(u%x(i,1,1,1) - 1.0_rp))
    end do
    call MPI_Allreduce(err, err_glb, 1, MPI_REAL_PRECISION, MPI_MAX, NEKO_COMM, ierr)
    if (pe_rank .eq. 0 .and. mod(time%tstep, 50) .eq. 0) &
         print '(A,I0,A,ES10.3)', 'INLET step ', time%tstep, '  max|u-1| = ', err_glb
  end subroutine my_compute

  subroutine my_init(time)
    type(time_state_t), intent(in) :: time

    ! Old table, still used by the hook for the mean profile U(y)
    call profile_read("inflow_profile.dat")

    ! DFSEM generator settings (normally read from the case file by init)
    gen%profile_file = "inflow_profile.dat"
    gen%gamma = 1.0_rp      ! isotropic first; try 2.0 afterwards

    if (pe_rank .eq. 0) write(*,*) 'inflow profile table loaded'
  end subroutine my_init

  ! Kind of brute force with rather large initial disturbances
  function channel_ic(x, y, z) result(uvw)
    real(kind=rp) :: x, y, z
    real(kind=rp) :: uvw(3)
    real(kind=rp) :: ux, uy, uz, eps, Re_tau, yp, Re_b, alpha, beta
    real(kind=rp) :: C, k, kx, kz, eps1, ran

    real(kind=rp) :: llx, llz

    llx = 4.0_rp*pi
    llz = 4.0_rp/3.0_rp*pi

    Re_tau = 180
    C = 5.17
    k = 0.41
    Re_b = 2800

    yp = (1-y)*Re_tau
    if (y .lt. 0) yp = (1+y)*Re_tau

    ! Reichardt function
    ux = 1/k*log(1.0+k*yp) + (C - (1.0/k)*log(k)) * &
         (1.0 - exp(-yp/11.0) - yp/11*exp(-yp/3.0))
    ux = ux * Re_tau/Re_b

    ! actually, sometimes one may not use the turbulent profile, but
    ! rather the parabolic lamianr one
    ! ux = 1.5*(1-y**2)

    ! add perturbations to trigger turbulence
    ! base flow
    uvw(1) = ux
    uvw(2) = 0
    uvw(3) = 0

    ! first, large scale perturbation
    eps = 0.05
    kx = 3
    kz = 4
    alpha = kx * 2*PI/llx
    beta = kz * 2*PI/llz
    uvw(1) = uvw(1) + eps*beta * sin(alpha*x)*cos(beta*z)
    uvw(2) = uvw(2) + eps * sin(alpha*x)*sin(beta*z)
    uvw(3) = uvw(3) -eps*alpha * cos(alpha*x)*sin(beta*z)

    ! second, small scale perturbation
    eps = 0.005
    kx = 17
    kz = 13
    alpha = kx * 2*PI/llx
    beta = kz * 2*PI/llz
    uvw(1) = uvw(1) + eps*beta * sin(alpha*x)*cos(beta*z)
    uvw(2) = uvw(2) + eps * sin(alpha*x)*sin(beta*z)
    uvw(3) = uvw(3) -eps*alpha * cos(alpha*x)*sin(beta*z)

    ! finally, random perturbations only in y
    eps1 = 0.001
    ran = sin(-20*x*z+y**3*tan(x*z**2)+100*z*y-20*sin(x*y*z)**5)
    uvw(2) = uvw(2) + eps1*ran

  end function channel_ic

end module user
