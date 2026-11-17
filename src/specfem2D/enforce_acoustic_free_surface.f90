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

! initializes 1D modal filter matrix and surface node indexing for acoustic gravity free surface

  use constants, only: IMAIN,CUSTOM_REAL,NGLLX,NGLLZ,ONE,ZERO
  use specfem_par, only: myrank,nelem_acoustic_surface,acoustic_surface, &
                         ispec_is_acoustic,ibool,nglob,xigll,NPROC, &
                         modal_filter_matrix_ac_gravity, &
                         nsurface_nodes_ac_gravity,surface_iglob_ac_gravity, &
                         inv_surface_multiplicity_ac_gravity,modal_filter_surface_field_ac_gravity
  use shared_parameters, only: GRAVITY,GRAVITY_MODAL_FILTER,GRAVITY_FILTER_WEIGHT

  implicit none

  ! local parameters
  integer :: ispec_acoustic_surface,ispec,ixmin,ixmax,izmin,izmax,i,j,k,iglob,inode
  integer :: ier
  real(kind=CUSTOM_REAL), dimension(:), allocatable :: node_multiplicity
  double precision, dimension(NGLLX,NGLLX) :: V,V_inv,F_mat
  double precision, dimension(NGLLX) :: sigma
  double precision :: weight_flt
  ! exponential filter
  integer :: Nc, s_exp
  double precision :: alpha
  ! filter parameters
  double precision, parameter :: MODAL_FILTER_ALPHA = 16.d0  ! strong = 16.d0 ; weak = 0.1d0
  integer, parameter :: MODAL_FILTER_EXPONENT = 2            ! exponent s; e.g. 2 or 4
  integer, parameter :: MODAL_FILTER_CUTOFF = NGLLX - 1      ! cut-off "degree"
                                                             ! requires degree 0 < Nc <= N  , with degree N == NGLLX - 1
                                                             ! here we shift sigma array to range [1,NGLLX], thus 1 < Nc <= NGLLX

  ! debugging
  logical, parameter :: DEBUG = .false.

  ! checks if anything to do
  if (.not. GRAVITY) return
  if (.not. GRAVITY_MODAL_FILTER) return

  ! user output
  if (myrank == 0) then
    write(IMAIN,*) "  initializing acoustic gravity modal filter"
    call flush_IMAIN()
  endif

  ! safety check
  ! assumes NGLLX == NGLLZ, as we build only a single Vandermonde matrix V(N,N) with N equal to NGLLX
  if (NGLLX /= NGLLZ) stop 'Error: modal filter matrix requires NGLLX == NGLLZ'

  ! initializes filter matrix
  modal_filter_matrix_ac_gravity(:,:) = 0._CUSTOM_REAL

  ! builds 1D Vandermonde matrix using Legendre polynomials as modal basis
  do i = 1, NGLLX
    do k = 1, NGLLX
      ! normalized Legendre polynomial
      !V(i,k) = sqrt((2.d0 * dble(k-1) + 1.d0) / 2.d0) * legendre_polynomial(k-1, dble(xigll(i)))
      ! Legendre polynomial w/out normalization factor (as it will cancel out in filter matrix V D V^{-1})
      V(i,k) = legendre_polynomial(k-1, dble(xigll(i)))
    enddo
  enddo

  ! inverts Vandermonde matrix
  call invert_matrix(NGLLX, V, V_inv)

  ! modal filter transfer function
  ! preserves modes 0 to NGLLX-2 and cuts highest mode NGLLX-1
  !sigma(:) = 1.d0
  !sigma(NGLLX) = 0.d0
  ! exponential filter in modal space (Hesthaven & Warburton style with cut-off)
  alpha = MODAL_FILTER_ALPHA
  s_exp = MODAL_FILTER_EXPONENT
  Nc = MODAL_FILTER_CUTOFF

  do k = 1, NGLLX
    if (k <= Nc .or. Nc >= NGLLX) then
      sigma(k) = 1.d0
    else
      sigma(k) = exp(-alpha * (dble(k - Nc) / dble(NGLLX - Nc))**s_exp)
    endif
  enddo
  ! debug
  if (DEBUG .and. myrank == 0) print *,'debug: sigma ',sigma(:)

  ! constructs modal filter projection matrix: F = V * sigma * V_inv
  do i = 1, NGLLX
    do j = 1, NGLLX
      F_mat(i,j) = 0.d0
      do k = 1, NGLLX
        F_mat(i,j) = F_mat(i,j) + V(i,k) * sigma(k) * V_inv(k,j)
      enddo
    enddo
  enddo

  ! applies filter weight blending: F_applied = (1 - alpha) * I + alpha * F
  weight_flt = max(0.d0, min(1.d0, GRAVITY_FILTER_WEIGHT))       ! weight in range [0,1]
  do i = 1, NGLLX
    do j = 1, NGLLX
      if (i == j) then
        F_mat(i,j) = (1.d0 - weight_flt) + weight_flt * F_mat(i,j)
      else
        F_mat(i,j) = weight_flt * F_mat(i,j)
      endif
    enddo
  enddo

  ! stores filter matrix in working precision
  modal_filter_matrix_ac_gravity(:,:) = real(F_mat(:,:), kind=CUSTOM_REAL)

  ! debug
  if (DEBUG .and. myrank == 0) then
    do i = 1,NGLLX
      print *,'debug: filter row',i,'val',modal_filter_matrix_ac_gravity(:,i)
    enddo
  endif

  ! temporary array to detect unique surface nodes and count multiplicity
  allocate(node_multiplicity(nglob), stat=ier)
  if (ier /= 0) call stop_the_code('error allocating node_multiplicity')
  node_multiplicity(:) = 0._CUSTOM_REAL

  ! counts multiplicity of surface nodes
  do ispec_acoustic_surface = 1, nelem_acoustic_surface
    ispec = acoustic_surface(1,ispec_acoustic_surface)
    if (.not. ispec_is_acoustic(ispec)) cycle

    ixmin = acoustic_surface(2,ispec_acoustic_surface)
    ixmax = acoustic_surface(3,ispec_acoustic_surface)
    izmin = acoustic_surface(4,ispec_acoustic_surface)
    izmax = acoustic_surface(5,ispec_acoustic_surface)

    if (ixmin == ixmax .and. izmin == izmax) cycle

    if (izmin == izmax) then
      ! horizontal edge
      j = izmin
      do i = ixmin, ixmax
        iglob = ibool(i,j,ispec)
        node_multiplicity(iglob) = node_multiplicity(iglob) + ONE
      enddo
    else if (ixmin == ixmax) then
      ! vertical edge
      i = ixmin
      do j = izmin, izmax
        iglob = ibool(i,j,ispec)
        node_multiplicity(iglob) = node_multiplicity(iglob) + ONE
      enddo
    endif
  enddo

  ! assembles multiplicity across MPI boundaries so shared nodes have correct global count
  if (NPROC > 1) then
    call assemble_MPI_scalar_ac_blocking(node_multiplicity)
  endif

  ! counts number of unique surface nodes in this slice
  nsurface_nodes_ac_gravity = 0
  do iglob = 1, nglob
    if (node_multiplicity(iglob) > 0.5_CUSTOM_REAL) then
      nsurface_nodes_ac_gravity = nsurface_nodes_ac_gravity + 1
    endif
  enddo

  ! inverts multiplicity for surface nodes
  if (nsurface_nodes_ac_gravity > 0) then
    allocate(surface_iglob_ac_gravity(nsurface_nodes_ac_gravity), &
             inv_surface_multiplicity_ac_gravity(nsurface_nodes_ac_gravity), stat=ier)
    if (ier /= 0) call stop_the_code('error allocating surface_iglob_ac_gravity')
    surface_iglob_ac_gravity(:) = 0
    inv_surface_multiplicity_ac_gravity(:) = 0._CUSTOM_REAL

    inode = 0
    do iglob = 1, nglob
      if (node_multiplicity(iglob) > 0.5_CUSTOM_REAL) then
        inode = inode + 1
        surface_iglob_ac_gravity(inode) = iglob
        inv_surface_multiplicity_ac_gravity(inode) = real(ONE / dble(node_multiplicity(iglob)), kind=CUSTOM_REAL)
      endif
    enddo
  endif

  ! frees temporary array
  deallocate(node_multiplicity)

  ! allocates global work array for filtering
  allocate(modal_filter_surface_field_ac_gravity(nglob), stat=ier)
  if (ier /= 0) call stop_the_code('error allocating modal_filter_surface_field_ac_gravity')
  modal_filter_surface_field_ac_gravity(:) = 0._CUSTOM_REAL

  ! user output
  if (myrank == 0) then
    write(IMAIN,*) "    modal filter alpha / exponent / Nc          = ",real(alpha, kind=CUSTOM_REAL),"/",s_exp,"/",Nc
    write(IMAIN,*) "    modal filter weight                         = ",real(weight_flt, kind=CUSTOM_REAL)
    write(IMAIN,*) "    number of unique surface nodes (in slice 0) = ",nsurface_nodes_ac_gravity
    call flush_IMAIN()
  endif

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

  subroutine invert_matrix(n, A, Ainv)

! small dense matrix inversion (Gauss-Jordan with partial pivoting);
! only used once with an NGLL x NGLL matrix, so performance is irrelevant.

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
    if (abs(M(p,i)) < 1.d-14) stop 'Error: singular Vandermonde matrix in modal filter'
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

  end subroutine init_acoustic_gravity_modal_filter

!
!-------------------------------------------------------------------------------------------------
!

  subroutine filter_acoustic_gravity_free_surface(potential_dot_dot_acoustic)

! applies 1D modal filter to stabilize high-frequency oscillations on acoustic gravity free surface

  use constants, only: CUSTOM_REAL
  use specfem_par, only: nglob
  use shared_parameters, only: GRAVITY,GRAVITY_MODAL_FILTER

  implicit none

  real(kind=CUSTOM_REAL), dimension(nglob), intent(inout) :: potential_dot_dot_acoustic

  ! checks if anything to do
  if (.not. GRAVITY) return
  if (.not. GRAVITY_MODAL_FILTER) return

  ! filters wavefields on acoustic free surface
  call filter_one_field_acoustic_gravity(potential_dot_dot_acoustic)

  contains

!-------------------------------------------------------------------------------------------------

  subroutine filter_one_field_acoustic_gravity(field)

! applies 1D modal filter along free surface edges for a single scalar field

  use constants, only: CUSTOM_REAL,NGLLX,NGLLZ,ZERO
  use specfem_par, only: NPROC,nelem_acoustic_surface,acoustic_surface,ispec_is_acoustic,ibool, &
                         modal_filter_matrix_ac_gravity,nsurface_nodes_ac_gravity, &
                         surface_iglob_ac_gravity,inv_surface_multiplicity_ac_gravity, &
                         modal_filter_surface_field_ac_gravity

  implicit none

  real(kind=CUSTOM_REAL), dimension(nglob), intent(inout) :: field

  ! local parameters
  integer :: ispec_acoustic_surface,ispec,ixmin,ixmax,izmin,izmax,i,j,k,iglob,inode
  real(kind=CUSTOM_REAL), dimension(NGLLX) :: u_loc,u_filt
  real(kind=CUSTOM_REAL) :: val

  ! loops over acoustic free surface elements to filter and accumulate
  do ispec_acoustic_surface = 1, nelem_acoustic_surface
    ispec = acoustic_surface(1,ispec_acoustic_surface)
    if (.not. ispec_is_acoustic(ispec)) cycle

    ixmin = acoustic_surface(2,ispec_acoustic_surface)
    ixmax = acoustic_surface(3,ispec_acoustic_surface)
    izmin = acoustic_surface(4,ispec_acoustic_surface)
    izmax = acoustic_surface(5,ispec_acoustic_surface)

    if (ixmin == ixmax .and. izmin == izmax) cycle

    if (izmin == izmax) then
      ! horizontal edge
      j = izmin
      do i = ixmin, ixmax
        iglob = ibool(i,j,ispec)
        u_loc(i) = field(iglob)
      enddo

      do i = ixmin, ixmax
        val = ZERO
        do k = 1, NGLLX
          val = val + modal_filter_matrix_ac_gravity(i,k) * u_loc(k)
        enddo
        u_filt(i) = val
      enddo

      do i = ixmin, ixmax
        iglob = ibool(i,j,ispec)
        modal_filter_surface_field_ac_gravity(iglob) = modal_filter_surface_field_ac_gravity(iglob) + u_filt(i)
      enddo

    else if (ixmin == ixmax) then
      ! vertical edge
      i = ixmin
      do j = izmin, izmax
        iglob = ibool(i,j,ispec)
        u_loc(j) = field(iglob)
      enddo

      do j = izmin, izmax
        val = ZERO
        do k = 1, NGLLZ
          val = val + modal_filter_matrix_ac_gravity(j,k) * u_loc(k)
        enddo
        u_filt(j) = val
      enddo

      do j = izmin, izmax
        iglob = ibool(i,j,ispec)
        modal_filter_surface_field_ac_gravity(iglob) = modal_filter_surface_field_ac_gravity(iglob) + u_filt(j)
      enddo
    endif
  enddo

  ! assembles filtered contributions across MPI partition boundaries
  if (NPROC > 1) then
    call assemble_MPI_scalar_ac_blocking(modal_filter_surface_field_ac_gravity)
  endif

  ! normalizes by node multiplicity and resets temp array to zero
  do inode = 1, nsurface_nodes_ac_gravity
    iglob = surface_iglob_ac_gravity(inode)
    ! applies filter
    field(iglob) = modal_filter_surface_field_ac_gravity(iglob) * inv_surface_multiplicity_ac_gravity(inode)
    ! resets filter array (for next time)
    modal_filter_surface_field_ac_gravity(iglob) = 0._CUSTOM_REAL
  enddo

  end subroutine filter_one_field_acoustic_gravity

  end subroutine filter_acoustic_gravity_free_surface
