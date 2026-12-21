!========================================================================
!
!                            S P E C F E M 2 D
!                            -----------------
!
!     Main historical authors: Dimitri Komatitsch and Jeroen Tromp
!                              CNRS, France
!                       and Princeton University, USA
!                 (there are currently many more authors!)
!                           (c) October 2017
!
! This software is a computer program whose purpose is to solve
! the two-dimensional viscoelastic anisotropic or poroelastic wave equation
! using a spectral-element method (SEM).
!
! This program is free software; you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation; either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License along
! with this program; if not, write to the Free Software Foundation, Inc.,
! 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
!
! The full text of the license is available in file "LICENSE".
!
!========================================================================


  subroutine enforce_acoustic_free_surface(potential_dot_dot_acoustic,potential_dot_acoustic,potential_acoustic)

! free surface for an acoustic medium
! if acoustic, the free surface condition is a Dirichlet condition for the potential,
! not Neumann, in order to impose zero pressure at the surface

  use constants, only: CUSTOM_REAL,ZERO

  use specfem_par, only: acoustic_surface,ibool,nelem_acoustic_surface,nglob,this_ibool_is_a_periodic_edge,coord
  use shared_parameters, only: GRAVITY

  implicit none

!! DK DK added this to exclude the bottom surface of the mesh for Laurent Guillon in order not to create
!! DK DK a Dirichlet condition for the potential, i.e. in order to create a Neumann condition for the potential
!! DK DK i.e. in order to create a rigid bottom surface instead of a free surface; I test the Z coordinate of the mesh point
  logical, parameter :: ENFORCE_RIGID_SURFACE_BOTTOM = .false.
! this should be a bit bigger than the Z coordinate of the bottom; since it is Z = 0 in Laurent Guillon's test
! we use this small value (its actual value does not matter as long as it is smaller than the Z coordinate of the top surface)
  double precision, parameter :: Zlimit = 0.0000001d0

  real(kind=CUSTOM_REAL), dimension(nglob) :: potential_dot_dot_acoustic,potential_dot_acoustic,potential_acoustic

!---
!--- local variables
!---

  integer :: ispec_acoustic_surface,ispec,i,j,iglob

  ! checks if anything to do
  if (nelem_acoustic_surface == 0) return

  ! gravity: dynamic free-surface condition is handled through acoustic mass matrix
  if (GRAVITY) return

  do ispec_acoustic_surface = 1, nelem_acoustic_surface

    ispec = acoustic_surface(1,ispec_acoustic_surface)

    do j = acoustic_surface(4,ispec_acoustic_surface), acoustic_surface(5,ispec_acoustic_surface)
      do i = acoustic_surface(2,ispec_acoustic_surface), acoustic_surface(3,ispec_acoustic_surface)
        iglob = ibool(i,j,ispec)

        ! make sure that an acoustic free surface is not enforced on periodic edges
        if (.not. this_ibool_is_a_periodic_edge(iglob)) then
!! DK DK added this to exclude the bottom surface of the mesh for Laurent Guillon in order not to create
!! DK DK a Dirichlet condition for the potential, i.e. in order to create a Neumann condition for the potential
!! DK DK i.e. in order to create a rigid bottom surface instead of a free surface; I test the Z coordinate of the mesh point
          if (ENFORCE_RIGID_SURFACE_BOTTOM) then
            if (coord(2,iglob) >= Zlimit) then
              potential_acoustic(iglob) = ZERO
              potential_dot_acoustic(iglob) = ZERO
              potential_dot_dot_acoustic(iglob) = ZERO
            endif
          else
            potential_acoustic(iglob) = ZERO
            potential_dot_acoustic(iglob) = ZERO
            potential_dot_dot_acoustic(iglob) = ZERO
          endif
        endif
      enddo
    enddo

  enddo

  end subroutine enforce_acoustic_free_surface

!
!-------------------------------------------------------------------------------------------------
!

  subroutine init_acoustic_gravity_modal_filter()

! initializes 2D Galerkin modal high-pass matrix, element selection (by MPI phase),
! element volume masses, and explicit stability bound for acoustic gravity free surface damping

  use constants, only: IMAIN,CUSTOM_REAL,NGLLX,NGLLZ,ONE,ZERO,USE_ENFORCE_FIELDS
  use specfem_par, only: myrank,nelem_acoustic_surface,acoustic_surface, &
                         ispec_is_acoustic,ispec_is_PML,ispec_is_inner,is_on_the_axis, &
                         ibool,nglob,nspec,NPROC,xigll,zigll,wxgll,wzgll,xiglj,wxglj, &
                         jacobian,gammaz,coord,kappastore,dt_suggested_glob, &
                         this_ibool_is_a_periodic_edge,acoustic_iglob_is_forced, &
                         num_fluid_solid_edges,fluid_solid_acoustic_ispec
  ! modal filter
  use specfem_par, only: modal_hp_matrix_ac_gravity,modal_hp_matrix_axis_ac_gravity, &
                         nfilter_elements_outer_ac_gravity,nfilter_elements_inner_ac_gravity, &
                         filter_elements_ac_gravity,filter_elem_is_axis_ac_gravity, &
                         filter_mass_ac_gravity
  use shared_parameters, only: GRAVITY,GRAVITY_MODAL_FILTER, &
                               MODAL_FILTER_DAMPING_RATE,MODAL_FILTER_NLAYERS,MODAL_FILTER_CUTOFF, &
                               PML_BOUNDARY_CONDITIONS,AXISYM,DT,SIMULATION_TYPE

  implicit none

  ! local parameters
  integer, parameter :: NGLL2 = NGLLX * NGLLZ

  integer :: ispec_acoustic_surface,ispec,ielem,i,j,l,m,kx,kz,iglob,ilayer,inum,ier
  integer :: nmax,nc,ntotal,ntotal_glob,i_outer,i_inner
  logical :: has_marked_node,is_axis_elem
  logical, dimension(:), allocatable :: is_excluded,is_filter_element,node_in_layer
  real(kind=CUSTOM_REAL), dimension(:), allocatable :: node_marker_mpi

  double precision, dimension(NGLLX,NGLLX) :: Vx,Vx_axi
  double precision, dimension(NGLLZ,NGLLZ) :: Vz
  double precision, dimension(NGLL2,NGLL2) :: V_2D,V_2D_inv,V_2D_axi,V_2D_axi_inv
  double precision, dimension(NGLL2,NGLL2) :: H_2D,H_2D_axi
  double precision, dimension(NGLL2,NGLL2) :: S_mat,H_sq
  double precision, dimension(NGLL2) :: gamma_2d,sqrt_gamma,vec_in,vec_out,d_vec,inv_sqrt_d
  double precision :: xxi,weight,kappal_relaxed,lambda_e,max_lambda_e_local,max_lambda_e
  double precision :: eta_dt,bound,err_val,dt_critical_estimate

  ! excludes elements at fluid/solid interface from modal filtering
  logical, parameter :: EXCLUDE_FLUID_SOLID_ELEMENTS = .false.

  ! checks if anything to do
  if (.not. GRAVITY) return
  if (.not. GRAVITY_MODAL_FILTER) return

  ! safety check
  ! not implemented yet for adjoint simulation (damping is unstable in adjoint formulation)
  if (SIMULATION_TYPE /= 1) then
    call stop_the_code('Error: GRAVITY_MODAL_FILTER = .true. is currently supported only for SIMULATION_TYPE = 1')
  endif

  ! cutoff degree Nc (0-based): default Nmax - 1 when MODAL_FILTER_CUTOFF < 0
  nmax = max(NGLLX - 1, NGLLZ - 1)
  if (MODAL_FILTER_CUTOFF < 0) then
    nc = nmax - 1
  else
    nc = MODAL_FILTER_CUTOFF
  endif
  if (nc < 0 .or. nc >= nmax) then
    call stop_the_code('Error: MODAL_FILTER_CUTOFF out of valid range [0, N-1]')
  endif

  ! builds 1D Vandermonde matrices (using Legendre polynomials as modal basis)
  do i = 1, NGLLX
    do kx = 0, NGLLX - 1
      ! normalized Legendre polynomial
      !Vx(i,kx + 1) = sqrt((2.d0 * dble(kx) + 1.d0) / 2.d0) * legendre_polynomial(kx, dble(xigll(i)))
      ! Legendre polynomial w/out normalization factor (as it will cancel out in filter matrix V D V^{-1})
      Vx(i, kx + 1) = legendre_polynomial(kx, dble(xigll(i)))
    enddo
  enddo
  do j = 1, NGLLZ
    do kz = 0, NGLLZ - 1
      Vz(j, kz + 1) = legendre_polynomial(kz, dble(zigll(j)))
    enddo
  enddo
  if (AXISYM) then
    do i = 1, NGLLX
      do kx = 0, NGLLX - 1
        Vx_axi(i, kx + 1) = jacobi_polynomial_axi(kx, dble(xiglj(i)))
      enddo
    enddo
  endif

  ! builds 2D modal box profile gamma(kx, kz) and Kronecker Vandermonde V_2D = Vx kron Vz
  do kz = 0, NGLLZ - 1
    do kx = 0, NGLLX - 1
      m = kx + 1 + NGLLX * kz
      if (max(kx, kz) <= nc) then
        gamma_2d(m) = 0.d0
      else
        gamma_2d(m) = (dble(max(kx, kz) - nc) / dble(nmax - nc))**2
      endif
      sqrt_gamma(m) = sqrt(gamma_2d(m))

      do j = 1, NGLLZ
        do i = 1, NGLLX
          l = i + NGLLX * (j - 1)
          V_2D(l, m) = Vx(i, kx + 1) * Vz(j, kz + 1)
          if (AXISYM) then
            V_2D_axi(l, m) = Vx_axi(i, kx + 1) * Vz(j, kz + 1)
          endif
        enddo
      enddo
    enddo
  enddo

  ! inverts 2D Vandermonde and forms H_2D = V_2D * diag(sqrt(gamma)) * V_2D^-1
  call invert_matrix(NGLL2, V_2D, V_2D_inv)
  do j = 1, NGLL2
    do i = 1, NGLL2
      H_2D(i, j) = 0.d0
      do m = 1, NGLL2
        H_2D(i, j) = H_2D(i, j) + V_2D(i, m) * sqrt_gamma(m) * V_2D_inv(m, j)
      enddo
    enddo
  enddo

  if (AXISYM) then
    call invert_matrix(NGLL2, V_2D_axi, V_2D_axi_inv)
    do j = 1, NGLL2
      do i = 1, NGLL2
        H_2D_axi(i, j) = 0.d0
        do m = 1, NGLL2
          H_2D_axi(i, j) = H_2D_axi(i, j) + V_2D_axi(i, m) * sqrt_gamma(m) * V_2D_axi_inv(m, j)
        enddo
      enddo
    enddo
  else
    H_2D_axi(:,:) = 0.d0
  endif

  ! tests the H_2d matrix
  call check_h2d_matrix(H_2D, dble(xigll), dble(zigll), dble(wxgll), dble(wzgll), nc, nmax)
  if (AXISYM) then
    call check_h2d_matrix(H_2D_axi, dble(xiglj), dble(zigll), dble(wxglj), dble(wzgll), nc, nmax)
  endif

  modal_hp_matrix_ac_gravity(:,:) = real(H_2D(:,:), kind=CUSTOM_REAL)
  modal_hp_matrix_axis_ac_gravity(:,:) = real(H_2D_axi(:,:), kind=CUSTOM_REAL)

  ! determines excluded elements (non-acoustic, PML, periodic, forced, optional fluid-solid)
  allocate(is_excluded(nspec), is_filter_element(nspec), node_in_layer(nglob), stat=ier)
  if (ier /= 0) call stop_the_code('Error allocating modal damping selection arrays')
  is_excluded(:) = .false.
  is_filter_element(:) = .false.
  node_in_layer(:) = .false.

  do ispec = 1, nspec
    if (.not. ispec_is_acoustic(ispec)) then
      is_excluded(ispec) = .true.
      cycle
    endif
    if (PML_BOUNDARY_CONDITIONS .and. ispec_is_PML(ispec)) then
      is_excluded(ispec) = .true.
      cycle
    endif
    do j = 1, NGLLZ
      do i = 1, NGLLX
        iglob = ibool(i, j, ispec)
        if (this_ibool_is_a_periodic_edge(iglob)) is_excluded(ispec) = .true.
        if (USE_ENFORCE_FIELDS) then
          if (acoustic_iglob_is_forced(iglob)) is_excluded(ispec) = .true.
        endif
      enddo
    enddo
  enddo

  if (EXCLUDE_FLUID_SOLID_ELEMENTS) then
    do inum = 1, num_fluid_solid_edges
      ispec = fluid_solid_acoustic_ispec(inum)
      if (ispec >= 1 .and. ispec <= nspec) is_excluded(ispec) = .true.
    enddo
  endif

  ! layer 1
  ! unique acoustic surface elements
  do ispec_acoustic_surface = 1, nelem_acoustic_surface
    ispec = acoustic_surface(1, ispec_acoustic_surface)
    if (ispec >= 1 .and. ispec <= nspec) then
      if (.not. is_excluded(ispec)) is_filter_element(ispec) = .true.
    endif
  enddo

  ! layers [2 .. MODAL_FILTER_NLAYERS]
  ! breadth-first walk over shared GLL nodes
  if (MODAL_FILTER_NLAYERS > 1) then
    if (NPROC > 1) then
      allocate(node_marker_mpi(nglob), stat=ier)
      if (ier /= 0) call stop_the_code('Error allocating node_marker_mpi')
    endif

    do ilayer = 2, MODAL_FILTER_NLAYERS
      node_in_layer(:) = .false.
      do ispec = 1, nspec
        if (is_filter_element(ispec)) then
          do j = 1, NGLLZ
            do i = 1, NGLLX
              node_in_layer(ibool(i, j, ispec)) = .true.
            enddo
          enddo
        endif
      enddo

      if (NPROC > 1) then
        node_marker_mpi(:) = 0._CUSTOM_REAL
        do iglob = 1, nglob
          if (node_in_layer(iglob)) node_marker_mpi(iglob) = 1._CUSTOM_REAL
        enddo
        call assemble_MPI_scalar_ac_blocking(node_marker_mpi)
        do iglob = 1, nglob
          if (node_marker_mpi(iglob) > 0.5_CUSTOM_REAL) node_in_layer(iglob) = .true.
        enddo
      endif

      do ispec = 1, nspec
        if (is_filter_element(ispec) .or. is_excluded(ispec)) cycle
        has_marked_node = .false.
        do j = 1, NGLLZ
          do i = 1, NGLLX
            if (node_in_layer(ibool(i, j, ispec))) then
              has_marked_node = .true.
              exit
            endif
          enddo
          if (has_marked_node) exit
        enddo
        if (has_marked_node) is_filter_element(ispec) = .true.
      enddo
    enddo

    if (NPROC > 1) deallocate(node_marker_mpi)
  endif

  ! partitions selected elements by MPI phase: iphase=1 outer (.not. ispec_is_inner), iphase=2 inner
  nfilter_elements_outer_ac_gravity = 0
  nfilter_elements_inner_ac_gravity = 0
  do ispec = 1, nspec
    if (is_filter_element(ispec)) then
      if (ispec_is_inner(ispec)) then
        nfilter_elements_inner_ac_gravity = nfilter_elements_inner_ac_gravity + 1
      else
        nfilter_elements_outer_ac_gravity = nfilter_elements_outer_ac_gravity + 1
      endif
    endif
  enddo

  ntotal = nfilter_elements_outer_ac_gravity + nfilter_elements_inner_ac_gravity
  if (ntotal > 0) then
    allocate(filter_elements_ac_gravity(ntotal), &
             filter_elem_is_axis_ac_gravity(ntotal), &
             filter_mass_ac_gravity(NGLLX, NGLLZ, ntotal), stat=ier)
    if (ier /= 0) call stop_the_code('Error allocating modal damping element arrays')

    i_outer = 0
    i_inner = nfilter_elements_outer_ac_gravity
    do ispec = 1, nspec
      if (is_filter_element(ispec)) then
        if (ispec_is_inner(ispec)) then
          i_inner = i_inner + 1
          filter_elements_ac_gravity(i_inner) = ispec
        else
          i_outer = i_outer + 1
          filter_elements_ac_gravity(i_outer) = ispec
        endif
      endif
    enddo
  else
    ! dummy allocation
    allocate(filter_elements_ac_gravity(1), &
             filter_elem_is_axis_ac_gravity(1), &
             filter_mass_ac_gravity(NGLLX, NGLLZ, 1), stat=ier)
    if (ier /= 0) call stop_the_code('Error allocating dummy modal damping element arrays')
    filter_elements_ac_gravity(1) = 0
    filter_elem_is_axis_ac_gravity(1) = .false.
    filter_mass_ac_gravity(:,:,1) = 0._CUSTOM_REAL
  endif

  deallocate(is_excluded, is_filter_element, node_in_layer)

  ! populates exact element volume lumped mass (without M_g) and computes max eigenvalue lambda_e
  max_lambda_e_local = 0.d0
  do ielem = 1, ntotal
    ispec = filter_elements_ac_gravity(ielem)
    is_axis_elem = .false.
    if (AXISYM) then
      if (is_on_the_axis(ispec)) is_axis_elem = .true.
    endif
    filter_elem_is_axis_ac_gravity(ielem) = is_axis_elem

    do j = 1, NGLLZ
      do i = 1, NGLLX
        iglob = ibool(i, j, ispec)
        kappal_relaxed = dble(kappastore(i, j, ispec))

        if (AXISYM) then
          if (is_axis_elem) then
            if (i == 1) then
              xxi = + dble(gammaz(i, j, ispec)) * dble(jacobian(i, j, ispec))
              weight = dble(wxglj(i)) * wzgll(j) * dble(jacobian(i, j, ispec)) * xxi
            else
              weight = dble(wxglj(i)) * wzgll(j) * dble(jacobian(i, j, ispec)) * coord(1, iglob) / (xiglj(i) + ONE)
            endif
          else
            weight = wxgll(i) * wzgll(j) * dble(jacobian(i, j, ispec)) * coord(1, iglob)
          endif
        else
          weight = wxgll(i) * wzgll(j) * dble(jacobian(i, j, ispec))
        endif

        filter_mass_ac_gravity(i, j, ielem) = real(weight / kappal_relaxed, kind=CUSTOM_REAL)
        l = i + NGLLX * (j - 1)
        d_vec(l) = dble(filter_mass_ac_gravity(i, j, ielem))
        if (d_vec(l) <= 0.d0) then
          call stop_the_code('Error: non-positive element volume mass in modal damping')
        endif
        inv_sqrt_d(l) = 1.d0 / sqrt(d_vec(l))
      enddo
    enddo

    ! forms symmetric matrix S_e = D^(-1/2) * H_2D^T * D * H_2D * D^(-1/2)
    do j = 1, NGLL2
      do i = 1, NGLL2
        err_val = 0.d0
        if (is_axis_elem) then
          do l = 1, NGLL2
            err_val = err_val + H_2D_axi(l, i) * d_vec(l) * H_2D_axi(l, j)
          enddo
        else
          do l = 1, NGLL2
            err_val = err_val + H_2D(l, i) * d_vec(l) * H_2D(l, j)
          enddo
        endif
        S_mat(i, j) = inv_sqrt_d(i) * err_val * inv_sqrt_d(j)
      enddo
    enddo

    call jacobi_max_eigenvalue(NGLL2, S_mat, lambda_e)
    if (lambda_e > max_lambda_e_local) max_lambda_e_local = lambda_e
  enddo

  if (NPROC > 1) then
    call max_all_all_dp(max_lambda_e_local, max_lambda_e)
  else
    max_lambda_e = max_lambda_e_local
  endif

  ! evaluates explicit stability bound
  !   eta * DT * max_lambda_e < 2 * (1 - (DT / dt_critical_estimate)^2)
  !
  ! note: dt_suggested_glob in check_grid() uses COURANT_SUGGESTED = 0.5, so
  !         dt_critical_estimate = 2 * dt_suggested_glob (CFL = 1.0)
  !
  eta_dt = MODAL_FILTER_DAMPING_RATE * DT
  dt_critical_estimate = 2.d0 * dt_suggested_glob
  if (max_lambda_e > 0.d0 .and. dt_critical_estimate > 0.d0) then
    bound = 2.d0 * (1.d0 - (DT / dt_critical_estimate)**2) / max_lambda_e
  else if (max_lambda_e > 0.d0) then
    bound = 2.d0 / max_lambda_e
  else
    bound = 1.d30
  endif

  ! stats
  call sum_all_i(ntotal,ntotal_glob)

  ! user output
  if (myrank == 0) then
    write(IMAIN,*) "  adding acoustic gravity modal damping"
    write(IMAIN,*) "    layers / cutoff / damping rate (1/s)          = ", &
                   MODAL_FILTER_NLAYERS, "/", nc, "/", MODAL_FILTER_DAMPING_RATE
    write(IMAIN,*) "    eta * DT / max lambda_e / stability bound     = ", &
                   eta_dt, "/", max_lambda_e, "/", bound
    write(IMAIN,*) "    damped elements (slice 0, total / outer / inner)      = ", &
                   ntotal, "/",nfilter_elements_outer_ac_gravity, "/", nfilter_elements_inner_ac_gravity
    write(IMAIN,*) "    total number of damped elements                       = ",ntotal_glob
    ! warning
    if (eta_dt > 0.5d0 * bound) then
      write(IMAIN,*) "    WARNING: eta * DT exceeds 50% of the explicit modal damping stability bound"
    endif
    call flush_IMAIN()
  endif
  call synchronize_all()

  ! check if stability bound is guaranteed
  if (myrank == 0) then
    ! allows for 10% exceedance of estimated stability bound (by empirical tests)
    if (MODAL_FILTER_DAMPING_RATE > 0.d0 .and. eta_dt > 1.1d0 * bound) then
      print *,'Error: MODAL_FILTER_DAMPING_RATE ',MODAL_FILTER_DAMPING_RATE,' is too large!'
      print *,'  eta * DT = MODAL_FILTER_DAMPING_RATE * DT = ',eta_dt, &
              'exceeds empirical modal damping stability bound (> 1.1 * bound):',1.1d0 * bound
      call stop_the_code('Error: MODAL_FILTER_DAMPING_RATE * DT exceeds empirical modal damping stability bound (> 1.1 * bound)')
    endif
  endif
  call synchronize_all()

  contains

!-------------------------------------------------------------------------

  pure double precision function legendre_polynomial(n, x)

! Legendre polynomial of degree n evaluated at position x

  implicit none
  integer, intent(in) :: n                        ! degree 0,..,N
  double precision, intent(in) :: x               ! location
  ! local parameters
  double precision :: pkm1, pk, pkp1
  integer :: k

  if (n == 0) then
    legendre_polynomial = 1.d0
    return
  else if (n == 1) then
    legendre_polynomial = x
    return
  endif

  ! from the three-term recurrence: (k+1) P_{k+1} = (2k+1) x P_k - k P_{k-1}
  pkm1 = 1.d0
  pk = x
  do k = 1, n - 1
    pkp1 = (dble(2*k + 1) * x * pk - dble(k) * pkm1) / dble(k + 1)
    pkm1 = pk
    pk = pkp1
  enddo
  legendre_polynomial = pk

  end function legendre_polynomial

!-------------------------------------------------------------------------

  double precision function jacobi_polynomial_axi(n, x)

! Jacobi polynomial P_n^(0,1)(x) using jacobf from gll_library (alphaGLJ = 0, betaGLJ = 1)

  implicit none
  integer, intent(in) :: n
  double precision, intent(in) :: x
  ! local parameters
  double precision :: poly, pder, polym1, pderm1, polym2, pderm2

  ! Jacobi polynomial
  call jacobf(poly, pder, polym1, pderm1, polym2, pderm2, n, 0.d0, 1.d0, x)

  jacobi_polynomial_axi = poly

  end function jacobi_polynomial_axi

!-------------------------------------------------------------------------

  subroutine invert_matrix(n, A, Ainv)

! small dense matrix inversion (Gauss-Jordan with partial pivoting)

  implicit none
  integer, intent(in) :: n
  double precision, intent(in) :: A(n,n)
  double precision, intent(out) :: Ainv(n,n)

  double precision :: M(n,2*n), rowtmp(2*n), piv, fac
  integer :: i, j, p

  ! augmented matrix [A | I]
  M(:,1:n) = A(:,:)
  M(:,n+1:2*n) = 0.d0
  do i = 1, n
    M(i,n+i) = 1.d0
  enddo

  do i = 1, n
    ! partial pivoting
    p = i
    do j = i + 1, n
      if (abs(M(j,i)) > abs(M(p,i))) p = j
    enddo
    if (abs(M(p,i)) < 1.d-14) stop 'Error: singular Vandermonde matrix in modal damping'
    if (p /= i) then
      rowtmp(:) = M(i,:)
      M(i,:) = M(p,:)
      M(p,:) = rowtmp(:)
    endif

    ! normalize pivot row, eliminate column i from all other rows
    piv = M(i,i)
    M(i,:) = M(i,:) / piv
    do j = 1, n
      if (j /= i) then
        fac = M(j,i)
        M(j,:) = M(j,:) - fac * M(i,:)
      endif
    enddo
  enddo

  ! returns inverse matrix
  Ainv(:,:) = M(:,n+1:2*n)

  end subroutine invert_matrix

!-------------------------------------------------------------------------

  subroutine jacobi_max_eigenvalue(n, A_in, lambda_max)

! cyclic Jacobi eigensolver for a small symmetric n x n matrix; returns largest eigenvalue

  implicit none
  integer, intent(in) :: n
  double precision, intent(in) :: A_in(n,n)
  double precision, intent(out) :: lambda_max
  ! local parameters
  double precision :: A(n,n)
  double precision :: app, aqq, apq, tau, t, c, s, aip, aiq, max_off
  integer :: sweep, p, q, i
  ! maximum sweeps over matrix (assumes n being relatively small)
  integer, parameter :: MAX_SWEEP = 50

  ! symmetric n x n matrix
  A(:,:) = 0.5d0 * (A_in(:,:) + transpose(A_in(:,:)))

  do sweep = 1, MAX_SWEEP
    max_off = 0.d0
    do q = 2, n
      do p = 1, q - 1
        if (abs(A(p,q)) > max_off) max_off = abs(A(p,q))
      enddo
    enddo
    if (max_off < 1.d-14) exit

    do p = 1, n - 1
      do q = p + 1, n
        apq = A(p,q)
        if (abs(apq) <= 1.d-15) cycle

        app = A(p,p)
        aqq = A(q,q)
        tau = (aqq - app) / (2.d0 * apq)
        if (tau >= 0.d0) then
          t = 1.d0 / (tau + sqrt(1.d0 + tau*tau))
        else
          t = -1.d0 / (-tau + sqrt(1.d0 + tau*tau))
        endif
        c = 1.d0 / sqrt(1.d0 + t*t)
        s = t * c

        A(p,p) = app - t * apq
        A(q,q) = aqq + t * apq
        A(p,q) = 0.d0
        A(q,p) = 0.d0

        do i = 1, n
          if (i /= p .and. i /= q) then
            aip = A(i,p)
            aiq = A(i,q)
            A(i,p) = c * aip - s * aiq
            A(p,i) = A(i,p)
            A(i,q) = s * aip + c * aiq
            A(q,i) = A(i,q)
          endif
        enddo
      enddo
    enddo
  enddo

  lambda_max = A(1,1)
  do i = 2, n
    if (A(i,i) > lambda_max) lambda_max = A(i,i)
  enddo

  end subroutine jacobi_max_eigenvalue

!-------------------------------------------------------------------------

  subroutine check_h2d_matrix(H_test, xi_pts, zi_pts, wx_pts, wz_pts, nc_test, nmax_test)

! verifies constant/low-order annihilation, idempotence (for Nc = N - 1), and GLL/GLJ-weight eigenvalue

  implicit none
  double precision, intent(in) :: H_test(NGLL2,NGLL2)
  double precision, intent(in) :: xi_pts(NGLLX), zi_pts(NGLLZ)
  double precision, intent(in) :: wx_pts(NGLLX), wz_pts(NGLLZ)
  integer, intent(in) :: nc_test, nmax_test

  integer :: a, b, i_loc, j_loc, l_loc
  double precision :: err_max, lam_unit
  double precision, dimension(NGLL2) :: w_loc, inv_sqrt_w
  double precision, dimension(NGLL2,NGLL2) :: S_test

  ! check 1: constant vector annihilation: ||H_2D * 1||_inf < 1e-12
  vec_in(:) = 1.d0
  vec_out(:) = matmul(H_test, vec_in)
  if (maxval(abs(vec_out)) > 1.d-12) then
    call stop_the_code('Error: H_2D failed constant-mode annihilation self-test')
  endif

  ! check 2: low-order monomial annihilation: xi^a * zeta^b for max(a,b) <= Nc
  do b = 0, NGLLZ - 1
    do a = 0, NGLLX - 1
      if (max(a, b) <= nc_test) then
        do j_loc = 1, NGLLZ
          do i_loc = 1, NGLLX
            l_loc = i_loc + NGLLX * (j_loc - 1)
            vec_in(l_loc) = (xi_pts(i_loc)**a) * (zi_pts(j_loc)**b)
          enddo
        enddo
        vec_out(:) = matmul(H_test, vec_in)
        if (maxval(abs(vec_out)) > 1.d-12) then
          call stop_the_code('Error: H_2D failed low-order polynomial annihilation self-test')
        endif
      endif
    enddo
  enddo

  ! check 3: idempotence when Nc = Nmax - 1 (single high-pass step)
  if (nc_test == nmax_test - 1) then
    H_sq(:,:) = matmul(H_test, H_test)
    err_max = maxval(abs(H_sq - H_test))
    if (err_max > 1.d-12) then
      call stop_the_code('Error: H_2D failed idempotence self-test')
    endif
  endif

  ! check 4: undeformed quadrature-weight eigenvalue lambda_e = 1.0
  do j_loc = 1, NGLLZ
    do i_loc = 1, NGLLX
      l_loc = i_loc + NGLLX * (j_loc - 1)
      w_loc(l_loc) = wx_pts(i_loc) * wz_pts(j_loc)
      inv_sqrt_w(l_loc) = 1.d0 / sqrt(w_loc(l_loc))
    enddo
  enddo
  do j_loc = 1, NGLL2
    do i_loc = 1, NGLL2
      err_max = 0.d0
      do l_loc = 1, NGLL2
        err_max = err_max + H_test(l_loc, i_loc) * w_loc(l_loc) * H_test(l_loc, j_loc)
      enddo
      S_test(i_loc, j_loc) = inv_sqrt_w(i_loc) * err_max * inv_sqrt_w(j_loc)
    enddo
  enddo

  call jacobi_max_eigenvalue(NGLL2, S_test, lam_unit)

  if (abs(lam_unit - 1.d0) > 1.d-12) then
    call stop_the_code('Error: H_2D failed unit-weight eigenvalue self-test')
  endif

  end subroutine check_h2d_matrix

  end subroutine init_acoustic_gravity_modal_filter

!
!-------------------------------------------------------------------------------------------------
!

  subroutine add_acoustic_gravity_modal_damping(potential_dot, potential_dot_dot, iphase)

! adds symmetric positive semi-definite 2D Galerkin modal damping force
!   f_e = -eta * H_2D^T * diag(m_e) * H_2D * v_e
! to potential_dot_dot (before MPI assembly)

  use constants, only: CUSTOM_REAL,NGLLX,NGLLZ,ZERO
  use specfem_par, only: nglob_acoustic,ibool, &
                         modal_hp_matrix_ac_gravity,modal_hp_matrix_axis_ac_gravity, &
                         nfilter_elements_outer_ac_gravity,nfilter_elements_inner_ac_gravity, &
                         filter_elements_ac_gravity,filter_elem_is_axis_ac_gravity, &
                         filter_mass_ac_gravity
  use shared_parameters, only: GRAVITY,GRAVITY_MODAL_FILTER,MODAL_FILTER_DAMPING_RATE

  implicit none

  real(kind=CUSTOM_REAL), dimension(nglob_acoustic), intent(in)    :: potential_dot
  real(kind=CUSTOM_REAL), dimension(nglob_acoustic), intent(inout) :: potential_dot_dot
  integer, intent(in)                                              :: iphase

  ! local parameters
  integer, parameter :: NGLL2 = NGLLX * NGLLZ
  integer :: ielem_start,ielem_end,ielem,ispec,i,j,k,l,iglob
  real(kind=CUSTOM_REAL), dimension(NGLL2) :: v_loc,q_loc
  real(kind=CUSTOM_REAL) :: eta_cr,val
  logical :: use_axis

  ! checks if anything to do
  if (.not. GRAVITY) return
  if (.not. GRAVITY_MODAL_FILTER) return
  if (MODAL_FILTER_DAMPING_RATE <= 0.0d0) return

  if (iphase == 1) then
    ielem_start = 1
    ielem_end = nfilter_elements_outer_ac_gravity
  else
    ielem_start = nfilter_elements_outer_ac_gravity + 1
    ielem_end = nfilter_elements_outer_ac_gravity + nfilter_elements_inner_ac_gravity
  endif

  if (ielem_end < ielem_start) return

  ! damping rate factor
  eta_cr = real(MODAL_FILTER_DAMPING_RATE, kind=CUSTOM_REAL)

  do ielem = ielem_start, ielem_end
    ispec = filter_elements_ac_gravity(ielem)
    use_axis = filter_elem_is_axis_ac_gravity(ielem)

    ! gather local velocity potential
    do j = 1, NGLLZ
      do i = 1, NGLLX
        l = i + NGLLX * (j - 1)
        v_loc(l) = potential_dot(ibool(i, j, ispec))
      enddo
    enddo

    ! q = diag(m_e) * H_2D * v_loc
    if (use_axis) then
      do j = 1, NGLLZ
        do i = 1, NGLLX
          l = i + NGLLX * (j - 1)
          val = ZERO
          do k = 1, NGLL2
            val = val + modal_hp_matrix_axis_ac_gravity(l, k) * v_loc(k)
          enddo
          q_loc(l) = filter_mass_ac_gravity(i, j, ielem) * val
        enddo
      enddo
    else
      do j = 1, NGLLZ
        do i = 1, NGLLX
          l = i + NGLLX * (j - 1)
          val = ZERO
          do k = 1, NGLL2
            val = val + modal_hp_matrix_ac_gravity(l, k) * v_loc(k)
          enddo
          q_loc(l) = filter_mass_ac_gravity(i, j, ielem) * val
        enddo
      enddo
    endif

    ! adds damping force f = -eta * H_2D^T * q to potential_dot_dot
    if (use_axis) then
      do j = 1, NGLLZ
        do i = 1, NGLLX
          k = i + NGLLX * (j - 1)
          val = ZERO
          do l = 1, NGLL2
            val = val + modal_hp_matrix_axis_ac_gravity(l, k) * q_loc(l)
          enddo
          iglob = ibool(i, j, ispec)
          potential_dot_dot(iglob) = potential_dot_dot(iglob) - eta_cr * val
        enddo
      enddo
    else
      do j = 1, NGLLZ
        do i = 1, NGLLX
          k = i + NGLLX * (j - 1)
          val = ZERO
          do l = 1, NGLL2
            val = val + modal_hp_matrix_ac_gravity(l, k) * q_loc(l)
          enddo
          iglob = ibool(i, j, ispec)
          potential_dot_dot(iglob) = potential_dot_dot(iglob) - eta_cr * val
        enddo
      enddo
    endif
  enddo

  end subroutine add_acoustic_gravity_modal_damping
