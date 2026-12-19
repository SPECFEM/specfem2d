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

! initializes 2D modal filter matrix and surface element node indexing for acoustic gravity free surface

  use constants, only: IMAIN,CUSTOM_REAL,NGLLX,NGLLZ,ONE,ZERO,TINYVAL,USE_ENFORCE_FIELDS
  use specfem_par, only: myrank,nelem_acoustic_surface,acoustic_surface, &
                         ispec_is_acoustic,ibool,nglob,nspec,xigll,NPROC, &
                         wxgll,wzgll,jacobian, &
                         this_ibool_is_a_periodic_edge,acoustic_iglob_is_forced, &
                         num_fluid_solid_edges,fluid_solid_acoustic_ispec,fluid_solid_acoustic_iedge, &
                         ivalue,jvalue, &
                         modal_filter_matrix_ac_gravity, &
                         nfilter_elements_ac_gravity,filter_elements_ac_gravity, &
                         nsurface_nodes_ac_gravity,surface_iglob_ac_gravity, &
                         inv_filter_mass_ac_gravity,modal_filter_surface_field_ac_gravity
  use shared_parameters, only: GRAVITY,GRAVITY_MODAL_FILTER,GRAVITY_MODAL_FILTER_WEIGHT

  implicit none

  ! local parameters
  integer :: ispec_acoustic_surface,ispec,ielem,i,j,k,iglob,inode,inum,iedge,ipoin1D
  integer :: ixmin,ixmax,izmin,izmax,iz_opposite,ix_opposite
  integer :: ier
  logical, dimension(:), allocatable :: is_filter_element
  real(kind=CUSTOM_REAL), dimension(:), allocatable :: filter_mass
  double precision, dimension(NGLLX,NGLLX) :: V,V_inv,F_mat
  double precision, dimension(NGLLX) :: sigma
  double precision :: weight_flt
  ! exponential filter
  integer :: Nc, s_exp
  double precision :: alpha

  ! modal filter parameters
  ! exponential filter alpha value: strong = 16.d0 ; weak = 0.1d0
  double precision, parameter :: MODAL_FILTER_ALPHA = 0.15d0
  ! exponential filter exponent s: e.g. 2 or 4
  integer, parameter :: MODAL_FILTER_EXPONENT = 2
  ! cut-off "degree": requires degree 0 < Nc <= N, with degree N == NGLLX - 1
  integer, parameter :: MODAL_FILTER_CUTOFF = NGLLX - 1
  ! filter only surface acoustic elements (.false.) or all acoustic elements (.true.)
  ! currently set to .false. to filter only acoustic elements at the free surface
  logical, parameter :: FILTER_ALL_ACOUSTIC_ELEMENTS = .false.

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
  weight_flt = max(0.d0, min(1.d0, GRAVITY_MODAL_FILTER_WEIGHT))       ! weight in range [0,1]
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

  ! determines acoustic elements to filter
  allocate(is_filter_element(nspec), stat=ier)
  if (ier /= 0) call stop_the_code('Error allocating is_filter_element')
  is_filter_element(:) = .false.

  nfilter_elements_ac_gravity = 0
  if (FILTER_ALL_ACOUSTIC_ELEMENTS) then
    ! filters all acoustic elements in the domain
    do ispec = 1, nspec
      if (ispec_is_acoustic(ispec)) then
        is_filter_element(ispec) = .true.
        nfilter_elements_ac_gravity = nfilter_elements_ac_gravity + 1
      endif
    enddo
  else
    ! filters only acoustic elements at the free surface
    do ispec_acoustic_surface = 1, nelem_acoustic_surface
      ispec = acoustic_surface(1,ispec_acoustic_surface)
      if (ispec_is_acoustic(ispec) .and. (.not. is_filter_element(ispec))) then
        is_filter_element(ispec) = .true.
        nfilter_elements_ac_gravity = nfilter_elements_ac_gravity + 1
      endif
    enddo
  endif

  ! stores list of elements to filter
  if (nfilter_elements_ac_gravity > 0) then
    allocate(filter_elements_ac_gravity(nfilter_elements_ac_gravity), stat=ier)
    if (ier /= 0) call stop_the_code('Error allocating filter_elements_ac_gravity')

    ielem = 0
    do ispec = 1, nspec
      if (is_filter_element(ispec)) then
        ielem = ielem + 1
        filter_elements_ac_gravity(ielem) = ispec
      endif
    enddo
  else
    ! dummy allocation
    allocate(filter_elements_ac_gravity(1), stat=ier)
    if (ier /= 0) call stop_the_code('Error allocating filter_elements_ac_gravity')
    filter_elements_ac_gravity(1) = 0
  endif

  ! temporary array to accumulate mass-weighted normalization across filtered elements
  allocate(filter_mass(nglob), stat=ier)
  if (ier /= 0) call stop_the_code('error allocating filter_mass')
  filter_mass(:) = 0._CUSTOM_REAL

  ! accumulates GLL mass weights across 2d filtered elements
  if (nfilter_elements_ac_gravity > 0) then
    do ielem = 1, nfilter_elements_ac_gravity
      ispec = filter_elements_ac_gravity(ielem)
      do j = 1, NGLLZ
        do i = 1, NGLLX
          iglob = ibool(i,j,ispec)
          filter_mass(iglob) = filter_mass(iglob) + wxgll(i) * wzgll(j) * jacobian(i,j,ispec)
        enddo
      enddo
    enddo
  endif

  ! removes points shared with other acoustic elements
  if (.not. FILTER_ALL_ACOUSTIC_ELEMENTS) then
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
        ! opposite edge (in contact with other acoustic element)
        if (izmin == 1) then
          iz_opposite = NGLLZ
        else
          iz_opposite = 1
        endif
        j = iz_opposite
        do i = ixmin, ixmax
          iglob = ibool(i,j,ispec)
          ! set mass weight to zero to remove point from node list
          filter_mass(iglob) = 0._CUSTOM_REAL
        enddo
      else if (ixmin == ixmax) then
        ! vertical edge
        ! opposite edge (in contact with other acoustic element)
        if (ixmin == 1) then
          ix_opposite = NGLLX
        else
          ix_opposite = 1
        endif
        i = ix_opposite
        do j = izmin, izmax
          iglob = ibool(i,j,ispec)
          ! set mass weight to zero to remove point from node list
          filter_mass(iglob) = 0._CUSTOM_REAL
        enddo
      endif
    enddo
  endif

  ! assembles filter mass across MPI boundaries so shared nodes have correct global weight
  if (NPROC > 1) then
    call assemble_MPI_scalar_ac_blocking(filter_mass)
  endif

  ! excludes fluid-solid coupling interface nodes, periodic edges, and forced nodes
  do inum = 1, num_fluid_solid_edges
    ispec = fluid_solid_acoustic_ispec(inum)
    iedge = fluid_solid_acoustic_iedge(inum)
    do ipoin1D = 1, NGLLX
      i = ivalue(ipoin1D,iedge)
      j = jvalue(ipoin1D,iedge)
      iglob = ibool(i,j,ispec)
      filter_mass(iglob) = 0._CUSTOM_REAL
    enddo
  enddo

  do iglob = 1, nglob
    if (this_ibool_is_a_periodic_edge(iglob)) then
      filter_mass(iglob) = 0._CUSTOM_REAL
    endif
    if (USE_ENFORCE_FIELDS) then
      if (acoustic_iglob_is_forced(iglob)) filter_mass(iglob) = 0._CUSTOM_REAL
    endif
  enddo

  ! counts number of unique filtered nodes in this slice
  nsurface_nodes_ac_gravity = 0
  do iglob = 1, nglob
    if (filter_mass(iglob) > real(TINYVAL, kind=CUSTOM_REAL)) then
      nsurface_nodes_ac_gravity = nsurface_nodes_ac_gravity + 1
    endif
  enddo

  ! inverts filter mass for filtered nodes
  if (nsurface_nodes_ac_gravity > 0) then
    allocate(surface_iglob_ac_gravity(nsurface_nodes_ac_gravity), &
             inv_filter_mass_ac_gravity(nsurface_nodes_ac_gravity), stat=ier)
    if (ier /= 0) call stop_the_code('Error allocating surface_iglob_ac_gravity')
    surface_iglob_ac_gravity(:) = 0
    inv_filter_mass_ac_gravity(:) = 0._CUSTOM_REAL

    inode = 0
    do iglob = 1, nglob
      if (filter_mass(iglob) > real(TINYVAL, kind=CUSTOM_REAL)) then
        inode = inode + 1
        surface_iglob_ac_gravity(inode) = iglob
        inv_filter_mass_ac_gravity(inode) = real(ONE / dble(filter_mass(iglob)), kind=CUSTOM_REAL)
      endif
    enddo
  else
    ! dummy allocation
    allocate(surface_iglob_ac_gravity(1), &
             inv_filter_mass_ac_gravity(1), stat=ier)
    if (ier /= 0) call stop_the_code('Error allocating surface_iglob_ac_gravity')
    surface_iglob_ac_gravity(1) = 0
    inv_filter_mass_ac_gravity(1) = 0._CUSTOM_REAL
  endif

  ! frees temporary arrays
  deallocate(filter_mass)
  deallocate(is_filter_element)

  ! allocates global work array for filtering
  allocate(modal_filter_surface_field_ac_gravity(nglob), stat=ier)
  if (ier /= 0) call stop_the_code('Error allocating modal_filter_surface_field_ac_gravity')
  modal_filter_surface_field_ac_gravity(:) = 0._CUSTOM_REAL

  ! user output
  if (myrank == 0) then
    write(IMAIN,*) "    modal filter alpha / exponent / Nc          = ",real(alpha, kind=CUSTOM_REAL),"/",s_exp,"/",Nc
    write(IMAIN,*) "    modal filter weight                         = ",real(weight_flt, kind=CUSTOM_REAL)
    write(IMAIN,*) "    number of 2D filtered elements (slice 0)    = ",nfilter_elements_ac_gravity
    write(IMAIN,*) "    number of unique filtered nodes (slice 0)   = ",nsurface_nodes_ac_gravity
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

  subroutine filter_acoustic_gravity_free_surface(field)

! applies 2D mass-weighted modal filter
! to stabilize high-frequency oscillations on acoustic gravity free surface elements

  use constants, only: CUSTOM_REAL,NGLLX,NGLLZ,ZERO
  use specfem_par, only: nglob,NPROC,ibool,wxgll,wzgll,jacobian, &
                         modal_filter_matrix_ac_gravity, &
                         nfilter_elements_ac_gravity,filter_elements_ac_gravity, &
                         nsurface_nodes_ac_gravity,surface_iglob_ac_gravity, &
                         inv_filter_mass_ac_gravity, &
                         modal_filter_surface_field_ac_gravity
  use shared_parameters, only: GRAVITY,GRAVITY_MODAL_FILTER

  implicit none

  real(kind=CUSTOM_REAL), dimension(nglob), intent(inout) :: field

  ! local parameters
  integer :: ielem,ispec,i,j,k,m,iglob,inode
  real(kind=CUSTOM_REAL), dimension(NGLLX,NGLLZ) :: u_loc,w_tmp,u_filt
  real(kind=CUSTOM_REAL) :: val

  ! checks if anything to do
  if (.not. GRAVITY) return
  if (.not. GRAVITY_MODAL_FILTER) return

  ! clear filter array
  modal_filter_surface_field_ac_gravity(:) = 0._CUSTOM_REAL

  ! loops over acoustic surface elements to apply 2D modal filter and accumulate mass-weighted contributions
  if (nfilter_elements_ac_gravity > 0) then

    do ielem = 1, nfilter_elements_ac_gravity
      ispec = filter_elements_ac_gravity(ielem)

      ! extracts 2D element field
      do j = 1, NGLLZ
        do i = 1, NGLLX
          iglob = ibool(i,j,ispec)
          u_loc(i,j) = field(iglob)
        enddo
      enddo

      ! applies 2D tensor-product modal filter: u_filt = f * u * f^t
      ! step 1: filter along x (rows): w(i,j) = sum_k f(i,k) * u(k,j)
      do j = 1, NGLLZ
        do i = 1, NGLLX
          val = ZERO
          do k = 1, NGLLX
            val = val + modal_filter_matrix_ac_gravity(i,k) * u_loc(k,j)
          enddo
          w_tmp(i,j) = val
        enddo
      enddo

      ! step 2: filter along z (columns): u_filt(i,j) = sum_m w(i,m) * f(j,m)
      do j = 1, NGLLZ
        do i = 1, NGLLX
          val = ZERO
          do m = 1, NGLLZ
            val = val + w_tmp(i,m) * modal_filter_matrix_ac_gravity(j,m)
          enddo
          u_filt(i,j) = val
        enddo
      enddo

      ! accumulates mass-weighted filtered contributions into global work array
      do j = 1, NGLLZ
        do i = 1, NGLLX
          iglob = ibool(i,j,ispec)
          modal_filter_surface_field_ac_gravity(iglob) = modal_filter_surface_field_ac_gravity(iglob) + &
            wxgll(i) * wzgll(j) * jacobian(i,j,ispec) * u_filt(i,j)
        enddo
      enddo
    enddo
  endif

  ! assembles filtered contributions across MPI partition boundaries
  if (NPROC > 1) then
    call assemble_MPI_scalar_ac_blocking(modal_filter_surface_field_ac_gravity)
  endif

  ! normalizes by global filter mass for included nodes
  do inode = 1, nsurface_nodes_ac_gravity
    iglob = surface_iglob_ac_gravity(inode)
    field(iglob) = modal_filter_surface_field_ac_gravity(iglob) * inv_filter_mass_ac_gravity(inode)
  enddo

  end subroutine filter_acoustic_gravity_free_surface
