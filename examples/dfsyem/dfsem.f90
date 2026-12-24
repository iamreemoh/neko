! Copyright (c) 2008-2020, UCHICAGO ARGONNE, LLC.
! Copyright (c) 2025-2026, The Neko Authors
!
! The UChicago Argonne, LLC as Operator of Argonne National
! Laboratory holds copyright in the Software. The copyright holder
! reserves all rights except those expressly granted to licensees,
! and U.S. Government license rights.
!
! Redistribution and use in source and binary forms, with or without
! modification, are permitted provided that the following conditions
! are met:
!
! 1. Redistributions of source code must retain the above copyright
! notice, this list of conditions and the disclaimer below.
!
! 2. Redistributions in binary form must reproduce the above copyright
! notice, this list of conditions and the disclaimer (as noted below)
! in the documentation and/or other materials provided with the
! distribution.
!
! 3. Neither the name of ANL nor the names of its contributors
! may be used to endorse or promote products derived from this software
! without specific prior written permission.
!
! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
! "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
! LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
! FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL
! UCHICAGO ARGONNE, LLC, THE U.S. DEPARTMENT OF
! ENERGY OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
! SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
! TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
! DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
! THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
! (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
! OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
!
! Additional BSD Notice
! ---------------------
! 1. This notice is required to be provided under our contract with
! the U.S. Department of Energy (DOE). This work was produced at
! Argonne National Laboratory under Contract
! No. DE-AC02-06CH11357 with the DOE.
!
! 2. Neither the United States Government nor UCHICAGO ARGONNE,
! LLC nor any of their employees, makes any warranty,
! express or implied, or assumes any liability or responsibility for the
! accuracy, completeness, or usefulness of any information, apparatus,
! product, or process disclosed, or represents that its use would not
! infringe privately-owned rights.
!
! 3. Also, reference herein to any specific commercial products, process,
! or services by trade name, trademark, manufacturer or otherwise does
! not necessarily constitute or imply its endorsement, recommendation,
! or favoring by the United States Government or UCHICAGO ARGONNE LLC.
! The views and opinions of authors expressed
! herein do not necessarily state or reflect those of the United States
! Government or UCHICAGO ARGONNE, LLC, and shall
! not be used for advertising or product endorsement purposes.
!
!> Divergence-free synthetic eddy method (DFSEM) for turbulent inflow.
!!
!! Implements the anisotropic DFSEM of Poletto, Craft and Revell, "A New
!! Divergence Free Synthetic Eddy Method for the Reproduction of Inlet Flow
!! Conditions for LES", Flow Turbulence Combust. 91:519-539 (2013). Equation
!! numbers in the comments refer to that paper.
!!
!! A cloud of eddies is seeded in a virtual box straddling the inlet plane.
!! Each eddy carries a centre, an anisotropic length scale and a random
!! intensity vector. The eddies convect at the bulk velocity and are recycled
!! on exit. At every step the inlet velocity is rebuilt as the mean profile
!! plus the superposition of the eddy signatures. Each signature is a cross
!! product of the relative position with the intensity vector, so the
!! synthetic field is solenoidal by construction.
module dfsem
  use num_types, only : rp
  use field, only : field_t
  use coefs, only : coef_t
  use dofmap, only : dofmap_t
  use json_module, only : json_file
  use json_utils, only : json_get, json_get_or_default
  use neko_config, only : NEKO_BCKND_DEVICE
  use comm, only : NEKO_COMM, MPI_REAL_PRECISION, pe_rank
  use mpi_f08, only : MPI_Bcast, MPI_Allreduce, MPI_IN_PLACE, MPI_SUM, &
    MPI_MIN, MPI_MAX
  use logger, only : LOG_SIZE, neko_log
  use, intrinsic :: iso_c_binding, only : c_ptr, C_NULL_PTR
  implicit none
  private

  !> Upper bound on the number of rows in an inflow profile table. Used to
  !! reject an implausible point count before allocating on it.
  integer, parameter :: DFSEM_MAX_PROFILE = 4096

  !> Number of tabulated aspect ratios in Table 1 of the paper.
  integer, parameter :: DFSEM_N_GAMMA = 8

  !> Divergence-free synthetic eddy inflow generator.
  type, public :: dfsem_t

     !
     ! Runtime parameters, read from the case file.
     !
     integer :: n_eddies = 0 !< Size of the eddy cloud
     real(kind=rp) :: density = 1.0_rp !< Target eddy density, Sect. 3.1
     real(kind=rp) :: gamma = 1.0_rp !< Aspect ratio sigma_x/sigma_y
     real(kind=rp) :: sigma_min = 0.0_rp !< Lower clip on the length scale
     real(kind=rp) :: sigma_max = 0.0_rp !< Upper clip on the length scale
     real(kind=rp) :: kappa = 0.41_rp !< Von Karman constant, Eq. 14
     real(kind=rp) :: delta = 1.0_rp !< Channel half height, Eq. 14
     real(kind=rp) :: direction(3) = 0.0_rp !< Prescribed inflow direction
     logical :: use_mesh_normal = .true. !< Take the normal from the mesh
     character(len=:), allocatable :: profile_file !< Profile table path

     !
     ! Inflow profile table, read once at initialisation.
     !
     integer :: n_profile = 0 !< Rows in the table
     real(kind=rp), allocatable :: prof_y(:) !< Wall distance
     real(kind=rp), allocatable :: prof_u(:) !< Mean velocity
     real(kind=rp), allocatable :: prof_k(:) !< Turbulent kinetic energy
     real(kind=rp), allocatable :: prof_eps(:) !< Dissipation rate
     !> Reynolds stresses, (6, n_profile), as R11 R22 R33 R12 R13 R23. The
     !! anisotropic scheme needs the full tensor, not just k.
     real(kind=rp), allocatable :: prof_rij(:,:)

     !
     ! Inlet geometry, built once at initialisation.
     !
     integer :: n_points = 0 !< Boundary points owned by this rank
     real(kind=rp), allocatable :: pt_x(:,:) !< Coordinates, (3, n_points)
     real(kind=rp), allocatable :: pt_dist(:) !< Wall distance per point
     integer, allocatable :: pt_idx(:) !< Linear GLL index of each point
     integer, allocatable :: pt_facet(:) !< Facet id (1-6) of each point
     real(kind=rp), allocatable :: pt_area(:) !< Quadrature weight per point
     real(kind=rp), allocatable :: pt_umean(:) !< Mean velocity per point
     real(kind=rp), allocatable :: pt_sigma(:,:) !< Length scales, (3, n_points)
     !> Principal-to-global rotation per point, (3, 3, n_points). See Eq. 10.
     real(kind=rp), allocatable :: pt_rot(:,:,:)

     real(kind=rp) :: normal(3) = 0.0_rp !< Inward unit normal of the inlet
     real(kind=rp) :: centre(3) = 0.0_rp !< Area-averaged inlet centre
     real(kind=rp) :: area = 0.0_rp !< Total inlet area
     real(kind=rp) :: u_bulk = 0.0_rp !< Bulk velocity, int(u ds)/int(ds)
     real(kind=rp) :: box_min(3) = 0.0_rp !< Eddy box, min{x - sigma}
     real(kind=rp) :: box_max(3) = 0.0_rp !< Eddy box, max{x + sigma}
     real(kind=rp) :: box_volume = 0.0_rp !< Eddy box volume, V_0 in Eq. 11

     !
     ! Eddy cloud, replicated on every rank.
     !
     real(kind=rp), allocatable :: eddy_x(:,:) !< Centres, (3, n_eddies)
     real(kind=rp), allocatable :: eddy_alpha(:,:) !< Intensities, (3, n_eddies)
     real(kind=rp), allocatable :: eddy_sigma(:,:) !< Scales, (3, n_eddies)
     !> Principal-to-global rotation per eddy, (3, 3, n_eddies).
     !! @note Whether the rotation of Eq. 10 belongs at the eddy centre or at
     !! the evaluation point is not settled. Fig. 5 of the paper shows eddies
     !! with individual angles of inclination, which argues for the centre,
     !! but Eq. 10 is written at x. Drop whichever of pt_rot and eddy_rot is
     !! not needed once this is decided.
     real(kind=rp), allocatable :: eddy_rot(:,:,:)

     !
     ! Device pointers. Unused until the accelerator backend is added.
     !
     type(c_ptr) :: eddy_x_d = C_NULL_PTR
     type(c_ptr) :: eddy_alpha_d = C_NULL_PTR
     type(c_ptr) :: pt_sigma_d = C_NULL_PTR

     logical :: initialised = .false. !< Set once init has completed

   contains

     !> Read parameters and profiles, build the geometry, seed the cloud.
     procedure, pass(this) :: init => dfsem_init
     !> Release all allocated storage.
     procedure, pass(this) :: free => dfsem_free
     !> Advance the eddy cloud by one time step. Call once per step.
     procedure, pass(this) :: advect => dfsem_advect
     !> Evaluate the inlet velocity. Call from field_dirichlet_update.
     procedure, pass(this) :: apply => dfsem_apply
     !> Collect the inlet points from the BC mask. Call once, from the hook.
     procedure, pass(this) :: set_points => dfsem_set_points

     procedure, private, pass(this) :: read_profile => dfsem_read_profile
     procedure, private, pass(this) :: setup_geometry => dfsem_setup_geometry
     procedure, private, pass(this) :: length_scales => dfsem_length_scales
     procedure, private, pass(this) :: principal_axes => dfsem_principal_axes
     procedure, private, pass(this) :: seed => dfsem_seed
     procedure, private, pass(this) :: new_eddy => dfsem_new_eddy
     procedure, private, pass(this) :: intensity => dfsem_intensity
     procedure, private, pass(this) :: rescale => dfsem_rescale
     procedure, private, pass(this) :: interp => dfsem_interp

  end type dfsem_t

contains

  !> Initialise the generator.
  !! @param coef Coefficients of the SEM space.
  !! @param params Case file.
  !! @note The inflow boundary zone is not an argument yet. Neko exposes
  !! boundary zones as objects, so the facets should be passed in rather than
  !! rediscovered by scanning for a boundary id.
  subroutine dfsem_init(this, coef, params)
    class(dfsem_t), intent(inout) :: this
    type(coef_t), intent(in) :: coef
    type(json_file), intent(inout) :: params

    ! TODO Read the runtime parameters with json_get and
    !      json_get_or_default, then call, in order:
    !        read_profile, setup_geometry, length_scales,
    !        principal_axes, seed
    !      and log the resulting geometry on rank 0.

    this%initialised = .false.

  end subroutine dfsem_init

  !> Release all allocated storage.
  subroutine dfsem_free(this)
    class(dfsem_t), intent(inout) :: this

    if (allocated(this%prof_y)) deallocate(this%prof_y)
    if (allocated(this%prof_u)) deallocate(this%prof_u)
    if (allocated(this%prof_k)) deallocate(this%prof_k)
    if (allocated(this%prof_eps)) deallocate(this%prof_eps)
    if (allocated(this%prof_rij)) deallocate(this%prof_rij)

    if (allocated(this%pt_x)) deallocate(this%pt_x)
    if (allocated(this%pt_dist)) deallocate(this%pt_dist)
    if (allocated(this%pt_idx)) deallocate(this%pt_idx)
    if (allocated(this%pt_facet)) deallocate(this%pt_facet)
    if (allocated(this%pt_area)) deallocate(this%pt_area)
    if (allocated(this%pt_umean)) deallocate(this%pt_umean)
    if (allocated(this%pt_sigma)) deallocate(this%pt_sigma)
    if (allocated(this%pt_rot)) deallocate(this%pt_rot)

    if (allocated(this%eddy_x)) deallocate(this%eddy_x)
    if (allocated(this%eddy_alpha)) deallocate(this%eddy_alpha)
    if (allocated(this%eddy_sigma)) deallocate(this%eddy_sigma)
    if (allocated(this%eddy_rot)) deallocate(this%eddy_rot)

    if (allocated(this%profile_file)) deallocate(this%profile_file)

    this%n_eddies = 0
    this%n_points = 0
    this%n_profile = 0
    this%initialised = .false.

    ! TODO Free the device pointers once the accelerator backend exists.

  end subroutine dfsem_free

  !> Read the inflow profile table.
  !!
  !! Columns: d U uu vv ww uv k eps (wall distance, mean velocity,
  !! Reynolds stresses R11 R22 R33 R12, TKE, dissipation). Lines starting
  !! with '#' are skipped. R13 and R23 are set to zero (plane channel).
  subroutine dfsem_read_profile(this)
    class(dfsem_t), intent(inout) :: this
    integer :: unit, ios, i, n
    character(len=512) :: line
    real(kind=rp) :: row(8)

    ! NOTE Every rank reads the file for now (257 rows, cheap).
    ! TODO Rank 0 reads and broadcasts n_profile and the prof_ arrays.

    if (.not. allocated(this%profile_file)) &
         error stop 'dfsem: profile_file not set'

    ! pass 1: count data rows
    open(newunit=unit, file=this%profile_file, status='old', action='read')
    n = 0
    do
       read(unit, '(A)', iostat=ios) line
       if (ios .ne. 0) exit
       if (len_trim(line) .eq. 0 .or. line(1:1) .eq. '#') cycle
       n = n + 1
    end do
    if (n .lt. 2 .or. n .gt. DFSEM_MAX_PROFILE) then
       close(unit)
       error stop 'dfsem: bad number of rows in profile file'
    end if
    this%n_profile = n
    allocate(this%prof_y(n), this%prof_u(n), this%prof_k(n), &
             this%prof_eps(n), this%prof_rij(6, n))

    ! pass 2: read
    rewind(unit)
    i = 0
    do
       read(unit, '(A)', iostat=ios) line
       if (ios .ne. 0) exit
       if (len_trim(line) .eq. 0 .or. line(1:1) .eq. '#') cycle
       i = i + 1
       read(line, *) row
       this%prof_y(i)   = row(1)
       this%prof_u(i)   = row(2)
       this%prof_rij(:, i) = [row(3), row(4), row(5), row(6), 0.0_rp, 0.0_rp]
       this%prof_k(i)   = row(7)
       this%prof_eps(i) = row(8)
    end do
    close(unit)
  end subroutine dfsem_read_profile

  !> Build the inlet geometry.
  !!
  !! Collects the boundary points owned by this rank, then computes the inward
  !! normal, the inlet area and centre, the bulk velocity and the eddy box.
  !! @param coef Coefficients of the SEM space.
  subroutine dfsem_setup_geometry(this, coef)
    class(dfsem_t), intent(inout) :: this
    type(coef_t), intent(in) :: coef
    integer :: p, l, i, j, k, e, lx, ly, lz, ierr
    real(kind=rp) :: a, nrm(3), sums(8), bmin(3), bmax(3)

    ! abort with a clear message if this coef has no facet areas/normals
    call coef%require_facets('dfsem')

    lx = coef%Xh%lx
    ly = coef%Xh%ly
    lz = coef%Xh%lz

    if (allocated(this%pt_area)) deallocate(this%pt_area)
    if (allocated(this%pt_umean)) deallocate(this%pt_umean)
    allocate(this%pt_area(this%n_points), this%pt_umean(this%n_points))

    ! sums = [ area, area*x, area*y, area*z, area*nx, area*ny, area*nz, area*U ]
    sums = 0.0_rp
    do p = 1, this%n_points
       ! linear index -> (i, j, k, e), inverse of Neko's linear_index
       l = this%pt_idx(p) - 1
       i = mod(l, lx) + 1
       j = mod(l / lx, ly) + 1
       k = mod(l / (lx*ly), lz) + 1
       e = l / (lx*ly*lz) + 1

       a   = coef%get_area(i, j, k, e, this%pt_facet(p))   ! includes GLL weight
       nrm = coef%get_normal(i, j, k, e, this%pt_facet(p)) ! outward unit normal

       this%pt_area(p)  = a
       this%pt_umean(p) = this%interp(this%pt_dist(p), this%prof_u)

       sums(1)   = sums(1)   + a
       sums(2:4) = sums(2:4) + a * this%pt_x(:, p)
       sums(5:7) = sums(5:7) + a * nrm
       sums(8)   = sums(8)   + a * this%pt_umean(p)
    end do
    call MPI_Allreduce(MPI_IN_PLACE, sums, 8, MPI_REAL_PRECISION, MPI_SUM, &
         NEKO_COMM, ierr)

    this%area   = sums(1)
    this%centre = sums(2:4) / sums(1)
    this%normal = -sums(5:7) / norm2(sums(5:7))   ! flip: Neko normals point out
    this%u_bulk = sums(8) / sums(1)

    ! Eddy box: min(x - sigma), max(x + sigma) over the whole inlet
    bmin =  huge(1.0_rp)
    bmax = -huge(1.0_rp)
    do p = 1, this%n_points
       bmin = min(bmin, this%pt_x(:, p) - this%pt_sigma(:, p))
       bmax = max(bmax, this%pt_x(:, p) + this%pt_sigma(:, p))
    end do
    call MPI_Allreduce(MPI_IN_PLACE, bmin, 3, MPI_REAL_PRECISION, MPI_MIN, &
         NEKO_COMM, ierr)
    call MPI_Allreduce(MPI_IN_PLACE, bmax, 3, MPI_REAL_PRECISION, MPI_MAX, &
         NEKO_COMM, ierr)
    this%box_min    = bmin
    this%box_max    = bmax
    this%box_volume = product(bmax - bmin)

    ! Gate output
    if (pe_rank .eq. 0) then
       write(*, '(A,ES24.16)')  'dfsem: area       = ', this%area
       write(*, '(A,3ES24.16)') 'dfsem: centre     = ', this%centre
       write(*, '(A,3ES24.16)') 'dfsem: normal     = ', this%normal
       write(*, '(A,ES24.16)')  'dfsem: u_bulk     = ', this%u_bulk
       write(*, '(A,3ES24.16)') 'dfsem: box_min    = ', this%box_min
       write(*, '(A,3ES24.16)') 'dfsem: box_max    = ', this%box_max
       write(*, '(A,ES24.16)')  'dfsem: box_volume = ', this%box_volume
    end if
  end subroutine dfsem_setup_geometry

  !> Linear interpolation of a profile column in wall distance, clamped
  !! to the first and last table entries.
  pure function dfsem_interp(this, d, col) result(val)
    class(dfsem_t), intent(in) :: this
    real(kind=rp), intent(in) :: d
    real(kind=rp), intent(in) :: col(:)
    real(kind=rp) :: val, w
    integer :: lo, hi, mid

    if (d .le. this%prof_y(1)) then
       val = col(1)
       return
    else if (d .ge. this%prof_y(this%n_profile)) then
       val = col(this%n_profile)
       return
    end if

    ! binary search for prof_y(lo) <= d < prof_y(hi)
    lo = 1
    hi = this%n_profile
    do while (hi - lo .gt. 1)
       mid = (lo + hi) / 2
       if (this%prof_y(mid) .le. d) then
          lo = mid
       else
          hi = mid
       end if
    end do

    w = (d - this%prof_y(lo)) / (this%prof_y(hi) - this%prof_y(lo))
    val = (1.0_rp - w) * col(lo) + w * col(hi)
  end function dfsem_interp

  !> Collect the inlet points from the BC facet mask, then compute the
  !! length scales and the inlet geometry. node_msk(0) is the point count,
  !! node_msk(1:) the linear GLL indices, facet(1:) the facet id per point.
  subroutine dfsem_set_points(this, node_msk, facet, coef)
    class(dfsem_t), intent(inout) :: this
    integer, intent(in) :: node_msk(0:)
    integer, intent(in) :: facet(0:)
    type(coef_t), intent(in) :: coef
    integer :: i, idx

    if (this%n_profile .eq. 0) call this%read_profile()

    this%n_points = node_msk(0)
    allocate(this%pt_idx(this%n_points), this%pt_facet(this%n_points), &
             this%pt_x(3, this%n_points), this%pt_dist(this%n_points))

    do i = 1, this%n_points
       idx = node_msk(i)
       this%pt_idx(i)   = idx
       this%pt_facet(i) = facet(i)
       this%pt_x(1, i)  = coef%dof%x%x(idx, 1, 1, 1)
       this%pt_x(2, i)  = coef%dof%y%x(idx, 1, 1, 1)
       this%pt_x(3, i)  = coef%dof%z%x(idx, 1, 1, 1)
       this%pt_dist(i)  = this%delta - abs(this%pt_x(2, i))  ! channel only
    end do

    call this%length_scales(coef)
    call this%setup_geometry(coef)     ! needs pt_sigma for the eddy box
  end subroutine dfsem_set_points
  
  !> Compute the anisotropic length scales at every boundary point.
  !!
  !! The average scale follows Eq. 14,
  !!   sigma_avg = min( k**(3/2)/eps , kappa*delta , max(dx, dy, dz) )
  !! and the directional scales follow from the aspect ratio gamma, with
  !! sigma_avg the arithmetic mean of the three.
  !! @param coef Coefficients of the SEM space, for the local grid spacing.
  subroutine dfsem_length_scales(this, coef)
    class(dfsem_t), intent(inout) :: this
    type(coef_t), intent(in) :: coef
    integer :: i, e, nm1, nxyz
    real(kind=rp) :: k, eps, h(3), sig, l_turb

    nm1  = coef%Xh%lx - 1          ! polynomial order N
    nxyz = coef%Xh%lxyz            ! GLL points per element

    if (allocated(this%pt_sigma)) deallocate(this%pt_sigma)
    allocate(this%pt_sigma(3, this%n_points))

    do i = 1, this%n_points
       ! k and eps at this point's wall distance
       k   = this%interp(this%pt_dist(i), this%prof_k)
       eps = this%interp(this%pt_dist(i), this%prof_eps)

       ! Grid spacing: element extent / N in each direction
       e = (this%pt_idx(i) - 1) / nxyz + 1
       h(1) = (maxval(coef%dof%x%x(:,:,:,e)) - minval(coef%dof%x%x(:,:,:,e))) / nm1
       h(2) = (maxval(coef%dof%y%x(:,:,:,e)) - minval(coef%dof%y%x(:,:,:,e))) / nm1
       h(3) = (maxval(coef%dof%z%x(:,:,:,e)) - minval(coef%dof%z%x(:,:,:,e))) / nm1

       ! Eq. 14
       l_turb = 0.0_rp
       if (eps .gt. 0.0_rp) l_turb = k**1.5_rp / eps
       sig = min(l_turb, this%kappa * this%delta, maxval(h))

       ! Optional user clips, active only when set (> 0)
       if (this%sigma_min .gt. 0.0_rp) sig = max(sig, this%sigma_min)
       if (this%sigma_max .gt. 0.0_rp) sig = min(sig, this%sigma_max)

       ! Anisotropic split: gamma = sx/sy = sx/sz, sigma_avg = (sx+sy+sz)/3
       this%pt_sigma(1, i) = 3.0_rp * this%gamma * sig / (this%gamma + 2.0_rp)
       this%pt_sigma(2, i) = 3.0_rp * sig / (this%gamma + 2.0_rp)
       this%pt_sigma(3, i) = this%pt_sigma(2, i)
    end do

    ! Gate dump, one file per rank (phase 03b check)
    block
      integer :: u_out
      character(len=32) :: fn
      write(fn, '(A,I0,A)') 'sigma_rank', pe_rank, '.dat'
      open(newunit=u_out, file=trim(fn), status='replace')
      write(u_out, '(A)') '# d sigma_x sigma_y sigma_z'
      do i = 1, this%n_points
         write(u_out, '(4ES16.8)') this%pt_dist(i), this%pt_sigma(:, i)
      end do
      close(u_out)
    end block

  end subroutine dfsem_length_scales

  !> Eigen-decompose the Reynolds stress tensor at every boundary point.
  !!
  !! Fills pt_rot with the rotation from the principal axes, where the tensor
  !! is diagonal, to the global frame. Used by Eq. 10.
  subroutine dfsem_principal_axes(this)
    class(dfsem_t), intent(inout) :: this

    ! TODO Assemble the symmetric tensor at each point from prof_rij,
    !      eigen-decompose it, order the eigenvalues consistently and fix the
    !      sign of each eigenvector so the frame does not flip between
    !      adjacent points, then store the matrix in pt_rot.
    !
    !      For a plane channel the tensor has four non-zero components and the
    !      decomposition reduces to a rotation about z, which is worth doing
    !      first as a check on the general routine.

  end subroutine dfsem_principal_axes

  !> Seed the eddy cloud.
  !!
  !! Rank 0 draws every random number and broadcasts. If each rank draws its
  !! own the clouds diverge and the inlet field becomes discontinuous across
  !! rank boundaries.
  subroutine dfsem_seed(this)
    class(dfsem_t), intent(inout) :: this

    ! TODO Derive n_eddies from the density when it was not prescribed,
    !      allocate the eddy arrays, have rank 0 call new_eddy for each with
    !      on_inlet_face false, then broadcast the arrays.

  end subroutine dfsem_seed

  !> Generate one eddy. Called on rank 0 only.
  !! @param k Index of the eddy to create or replace.
  !! @param on_inlet_face Place the eddy on the upstream face of the box when
  !! true, anywhere inside it when false. Seeding passes false, recycling
  !! passes true.
  subroutine dfsem_new_eddy(this, k, on_inlet_face)
    class(dfsem_t), intent(inout) :: this
    integer, intent(in) :: k
    logical, intent(in) :: on_inlet_face

    ! TODO Draw a position, look up sigma and the rotation there, then draw
    !      the intensity vector through intensity().

  end subroutine dfsem_new_eddy

  !> Eddy intensity variance in the principal frame, Eq. 13.
  !!
  !! The right-hand side of Eq. 13 must come out positive, which is why only
  !! part of the Lumley triangle is reachable for a given aspect ratio. C_2 is
  !! tabulated against gamma in Table 1 of the paper.
  !! @param lambda Eigenvalues of the stress tensor at the eddy centre.
  !! @param sigma Directional length scales at the eddy centre.
  !! @param alpha Intensity vector, returned.
  subroutine dfsem_intensity(this, lambda, sigma, alpha)
    class(dfsem_t), intent(in) :: this
    real(kind=rp), intent(in) :: lambda(3)
    real(kind=rp), intent(in) :: sigma(3)
    real(kind=rp), intent(out) :: alpha(3)

    ! TODO Look up C_2 for this gamma, evaluate Eq. 13 per component, abort or
    !      clip when a variance comes out negative, then take the square root
    !      with a random sign.
    !
    !      Read Eq. 13 and Table 1 off the paper directly. An error here gives
    !      stresses wrong by a constant factor and nothing else visibly broken.

    alpha = 0.0_rp

  end subroutine dfsem_intensity

  !> Advance the eddy cloud by one time step.
  !!
  !! Uniform translation at the bulk speed along the inlet normal, a frozen
  !! turbulence assumption. Eddies leaving the box are regenerated on the
  !! opposite face.
  !!
  !! Call exactly once per time step. Running this inside a per-zone callback
  !! with more than one inflow zone advances the cloud several times per step,
  !! which looks like an eddy convection speed too high by that factor and is
  !! otherwise silent.
  !! @param dt Time step.
  subroutine dfsem_advect(this, dt)
    class(dfsem_t), intent(inout) :: this
    real(kind=rp), intent(in) :: dt

    ! TODO Translate every eddy by u_bulk*dt along the normal, collect those
    !      whose signed distance has passed box_max, have rank 0 regenerate
    !      them with on_inlet_face true, then broadcast the replacements.

  end subroutine dfsem_advect

  !> Evaluate the inlet velocity field.
  !!
  !! The body registered on the field_dirichlet_update hook. Writes the mean
  !! profile plus the eddy superposition into the boundary fields. For each
  !! boundary point and each surviving eddy, with r_b = (x_b - xk_b)/sigma_b
  !! and d = |r|:
  !!
  !!   q_i     = sigma_i [1 - d**2]                   for d < 1, else 0   (7)
  !!   u'_b    = sqrt(1/N) sum_k q_b eps_bjl r_j alpha_l                  (8)
  !!   u'_i(G) = C_1 R(P->G)_im u'_m(P)                                   (10)
  !!
  !! with C_1 from Eq. 11. The Levi-Civita contraction is the cross product
  !! that makes the field divergence-free.
  !! @param u Boundary velocity component, x.
  !! @param v Boundary velocity component, y.
  !! @param w Boundary velocity component, z.
  subroutine dfsem_apply(this, u, v, w)
    class(dfsem_t), intent(inout) :: this
    type(field_t), intent(inout) :: u
    type(field_t), intent(inout) :: v
    type(field_t), intent(inout) :: w

    ! TODO Cull eddies by search radius per facet, initialise the boundary
    !      values to the mean field, accumulate the fluctuation over the
    !      surviving eddies per Eqs. 7, 8 and 10, then call rescale.
    !
    !      Without the cull the cost is O(facets * points * eddies) every step.

  end subroutine dfsem_apply

  !> Rescale the inlet velocity to hold the bulk flow rate constant.
  !!
  !! Each complete eddy carries zero net mass flow, but a finite sample of
  !! partially overlapping eddies does not, so the instantaneous flow rate
  !! fluctuates and drives a time-dependent pressure drop along the channel.
  !! Sect. 4.2 of the paper reports the correction changes the velocity field
  !! by under one percent and almost entirely removes the fluctuation.
  !! @param u Boundary velocity component, x.
  !! @param v Boundary velocity component, y.
  !! @param w Boundary velocity component, z.
  subroutine dfsem_rescale(this, u, v, w)
    class(dfsem_t), intent(inout) :: this
    type(field_t), intent(inout) :: u
    type(field_t), intent(inout) :: v
    type(field_t), intent(inout) :: w

    ! TODO Integrate the normal component over the inlet, reduce globally,
    !      then scale so the result matches u_bulk*area.
    !
    !      Sect. 4.2 says "rescaling coefficient", which reads as
    !      multiplicative. The isotropic reference implementation instead adds
    !      a uniform difference. Pick one deliberately and say which.

  end subroutine dfsem_rescale

end module dfsem