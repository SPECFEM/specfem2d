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

  subroutine setup_mesh()

! creates mesh related properties, local to global mesh numbering and node locations

  use constants, only: IMAIN
  use specfem_par

  implicit none

  ! checks if anything to do
  if (setup_with_binary_database == 2) return

  ! user output
  if (myrank == 0) then
    write(IMAIN,*)
    write(IMAIN,*) 'Setting up mesh'
    call flush_IMAIN()
  endif

  ! generate the global numbering
  call setup_mesh_numbering()

  ! sets point coordinates
  call setup_mesh_coordinates()

  ! sets material properties on node points
  call setup_mesh_properties()

  ! for periodic edges
  call setup_mesh_periodic_edges()

  ! for acoustic forcing
  call setup_mesh_acoustic_forcing_edges()

  ! reads in external models and re-assigns material properties
  call setup_mesh_material_properties()

  ! checks domain flags
  call setup_mesh_basic_check()

  ! sets domain flags
  call setup_mesh_domains()

  ! sets up domain coupling, i.e. edge detection for domain coupling
  call get_coupling_edges()

  ! sets up MPI arrays and interfaces
  call get_MPI()

  ! user output
  if (myrank == 0) then
    write(IMAIN,*) 'All mesh setup done successfully'
    call flush_IMAIN()
  endif

  ! synchronizes all processes
  call synchronize_all()

  end subroutine setup_mesh

!
!-----------------------------------------------------------------------------------
!

  subroutine setup_mesh_numbering()

  use constants, only: IMAIN,FAST_NUMBERING
  use specfem_par

  implicit none

  ! local parameters
  integer :: ier
  ! to count the number of degrees of freedom
  integer :: nspec_acoustic_total,nspec_total,nglob_total
  integer :: nb_acoustic_DOFs,nb_elastic_DOFs
  double precision :: ratio_1DOF,ratio_2DOFs

  ! "slow and clean" or "quick and dirty" version
  if (FAST_NUMBERING) then
    call createnum_fast()
  else
    call createnum_slow()
  endif

  ! gets total numbers for all slices
  call sum_all_i(nspec_acoustic,nspec_acoustic_total)
  call sum_all_i(nspec,nspec_total)
  call sum_all_i(nglob,nglob_total)

  if (myrank == 0) then
    write(IMAIN,*) 'Mesh numbering:'
    write(IMAIN,*) '  Total number of elements: ',nspec_total
    write(IMAIN,*)
    write(IMAIN,*) '  Total number of acoustic elements           = ',nspec_acoustic_total
    write(IMAIN,*) '  Total number of elastic/visco/poro elements = ',nspec_total - nspec_acoustic_total
    write(IMAIN,*)
#ifdef WITH_MPI
    write(IMAIN,*) 'Approximate total number of grid points in the mesh'
    write(IMAIN,*) '(with a few duplicates coming from MPI buffers): ',nglob_total
#else
    write(IMAIN,*) 'Exact total number of grid points in the mesh: ',nglob_total
#endif
    write(IMAIN,*)

    ! percentage of elements with 2 degrees of freedom per point
    ratio_2DOFs = (nspec_total - nspec_acoustic_total) / dble(nspec_total)
    ratio_1DOF  = nspec_acoustic_total / dble(nspec_total)

    nb_acoustic_DOFs = nint(nglob_total*ratio_1DOF)

    ! elastic elements have two degrees of freedom per point
    nb_elastic_DOFs  = nint(nglob_total*ratio_2DOFs*2)

    if (P_SV) then
      write(IMAIN,*) 'Approximate number of acoustic degrees of freedom in the mesh: ',nb_acoustic_DOFs
      write(IMAIN,*) 'Approximate number of elastic degrees of freedom in the mesh: ',nb_elastic_DOFs
      write(IMAIN,*) '  (there are 2 degrees of freedom per point for elastic elements)'
      write(IMAIN,*)
      write(IMAIN,*) 'Approximate total number of degrees of freedom in the mesh'
      write(IMAIN,*) '(sum of the two values above): ',nb_acoustic_DOFs + nb_elastic_DOFs
      write(IMAIN,*)
      write(IMAIN,*) ' (for simplicity viscoelastic or poroelastic elements, if any,'
      write(IMAIN,*) '  are counted as elastic in the above three estimates;'
      write(IMAIN,*) '  in reality they have more degrees of freedom)'
      write(IMAIN,*)
    endif
    call flush_IMAIN()
  endif

  ! allocate temporary arrays
  allocate(integer_mask_ibool(nglob),stat=ier)
  if (ier /= 0 ) call stop_the_code('error allocating integer_mask_ibool')
  allocate(copy_ibool_ori(NGLLX,NGLLZ,nspec),stat=ier)
  if (ier /= 0 ) call stop_the_code('error allocating copy_ibool_ori')

  ! reduce cache misses by sorting the global numbering in the order in which it is accessed in the time loop.
  ! this speeds up the calculations significantly on modern processors
  call get_global()

  ! synchronizes all processes
  call synchronize_all()

  end subroutine setup_mesh_numbering

!
!-----------------------------------------------------------------------------------
!

  subroutine setup_mesh_coordinates()

  use constants, only: ZERO
  use specfem_par

  implicit none

  ! local parameters
  ! Jacobian matrix and determinant
  double precision :: xixl,xizl,gammaxl,gammazl,jacobianl
  double precision :: xi,gamma,x,z

  integer :: i,j,ispec,iglob,ier

  ! to help locate elements with a negative Jacobian using OpenDX
  logical :: found_a_negative_jacobian

  ! allocate other global arrays
  allocate(coord(NDIM,nglob),stat=ier)
  if (ier /= 0) call stop_the_code('Error allocating coord array')
  coord(:,:) = 0.d0

  ! sets the coordinates of the points of the global grid
  found_a_negative_jacobian = .false.
  do ispec = 1,nspec
    do j = 1,NGLLZ
      do i = 1,NGLLX
        xi = xigll(i)
        gamma = zigll(j)
        if (AXISYM) then
          if (is_on_the_axis(ispec)) then
            xi = xiglj(i)
          endif
        endif

        call recompute_jacobian_with_negative_stop(xi,gamma,x,z,xixl,xizl,gammaxl,gammazl,jacobianl, &
                                                   coorg,knods,ispec,NGNOD,nspec,npgeo, &
                                                   .false.)

        if (jacobianl <= ZERO) found_a_negative_jacobian = .true.

        ! coordinates of global nodes
        iglob = ibool(i,j,ispec)
        coord(1,iglob) = x
        coord(2,iglob) = z

        xix(i,j,ispec) = real(xixl,kind=CUSTOM_REAL)
        xiz(i,j,ispec) = real(xizl,kind=CUSTOM_REAL)
        gammax(i,j,ispec) = real(gammaxl,kind=CUSTOM_REAL)
        gammaz(i,j,ispec) = real(gammazl,kind=CUSTOM_REAL)
        jacobian(i,j,ispec) = real(jacobianl,kind=CUSTOM_REAL)

      enddo
    enddo
  enddo

! create an OpenDX file containing all the negative elements displayed in red, if any
! this allows users to locate problems in a mesh based on the OpenDX file created at the second iteration
! do not create OpenDX files if no negative Jacobian has been found, or if we are running in parallel
! (because writing OpenDX routines is much easier in serial)
  if (found_a_negative_jacobian .and. NPROC == 1) then
    call save_openDX_jacobian(nspec,npgeo,NGNOD,knods,coorg,xigll,zigll,AXISYM,is_on_the_axis,xiglj)
  endif

  ! stop the code at the first negative element found, because such a mesh cannot be computed
  if (found_a_negative_jacobian) then
    do ispec = 1,nspec
      do j = 1,NGLLZ
        do i = 1,NGLLX
          xi = xigll(i)
          gamma = zigll(j)
          if (AXISYM) then
            if (is_on_the_axis(ispec)) then
              xi = xiglj(i)
            endif
          endif

          call recompute_jacobian_with_negative_stop(xi,gamma,x,z,xixl,xizl,gammaxl,gammazl,jacobianl, &
                                                     coorg,knods,ispec,NGNOD,nspec,npgeo, &
                                                     .true.)
        enddo
      enddo
    enddo
  endif

  ! synchronizes all processes
  call synchronize_all()

  end subroutine setup_mesh_coordinates

!
!-----------------------------------------------------------------------------------
!

  subroutine setup_mesh_properties()

  use constants, only: IMAIN,OUTPUT_FILES
  use specfem_par
  use specfem_par_movie

  implicit none

  ! local parameters
  double precision :: xmin,xmax,zmin,zmax
  double precision :: xmin_local,xmax_local,zmin_local,zmax_local
  integer :: i,n

  ! determines mesh dimensions
  xmin_local = minval(coord(1,:))
  xmax_local = maxval(coord(1,:))
  zmin_local = minval(coord(2,:))
  zmax_local = maxval(coord(2,:))

  ! collect min/max
  call min_all_all_dp(xmin_local, xmin)
  call max_all_all_dp(xmax_local, xmax)
  call min_all_all_dp(zmin_local, zmin)
  call max_all_all_dp(zmax_local, zmax)

  ! user output
  if (myrank == 0) then
    write(IMAIN,*) 'Mesh dimensions:'
    write(IMAIN,*) '  Xmin,Xmax of the whole mesh = ',xmin,xmax
    write(IMAIN,*) '  Zmin,Zmax of the whole mesh = ',zmin,zmax
    write(IMAIN,*)
  endif

  ! mesh file output for visualization
  if (SAVE_MESH_FILES) then
    ! saves the grid of points in a file
    if (output_grid_ASCII .and. myrank == 0) then
       write(IMAIN,*)
       write(IMAIN,*) 'Saving the grid in an ASCII text file...'
       write(IMAIN,*)
       open(unit=55,file=trim(OUTPUT_FILES)//'ASCII_dump_of_grid_points.txt',status='unknown')
       write(55,*) nglob
       do n = 1,nglob
          write(55,*) (coord(i,n), i = 1,NDIM)
       enddo
       close(55)
    endif

    ! plots the GLL mesh in a Gnuplot file
    if (output_grid_Gnuplot .and. myrank == 0) then
      call plot_gll()
    endif
  endif

  ! synchronizes all processes
  call synchronize_all()

  end subroutine setup_mesh_properties

!
!-----------------------------------------------------------------------------------
!

  subroutine setup_mesh_periodic_edges()

  use constants, only: IMAIN,NGLLX,NGLLZ,HUGEVAL
  use specfem_par

  implicit none

  ! local parameters
  integer :: ispec,i,j,iglob,iglob2,ier
  double precision :: xmaxval,xminval,ymaxval,yminval,xtol,xtypdist
  integer :: counter,counter_all

! allocate an array to make sure that an acoustic free surface is not enforced on periodic edges
  allocate(this_ibool_is_a_periodic_edge(NGLOB),stat=ier)
  if (ier /= 0) call stop_the_code('Error allocating periodic edge array')

  this_ibool_is_a_periodic_edge(:) = .false.

! periodic conditions: detect common points between left and right edges and replace one of them with the other
  if (ADD_PERIODIC_CONDITIONS) then
    ! user output
    if (myrank == 0) then
      write(IMAIN,*) 'Periodic boundary conditions:'
      write(IMAIN,*) '  implementing periodic boundary conditions'
      write(IMAIN,*) '  in the horizontal direction with a periodicity distance of ',sngl(PERIODIC_HORIZ_DIST),' m'
      if (PERIODIC_HORIZ_DIST <= 0.d0) call stop_the_code( &
'PERIODIC_HORIZ_DIST should be greater than zero when using ADD_PERIODIC_CONDITIONS')
      write(IMAIN,*)
      write(IMAIN,*) '  *****************************************************************'
      write(IMAIN,*) '  *****************************************************************'
      write(IMAIN,*) '  **** BEWARE: because of periodic conditions, values computed ****'
      write(IMAIN,*) '  ****         by check_grid() below will not be reliable      ****'
      write(IMAIN,*) '  *****************************************************************'
      write(IMAIN,*) '  *****************************************************************'
      write(IMAIN,*)
      call flush_IMAIN()
    endif

    ! set up a local geometric tolerance
    xtypdist = +HUGEVAL

    do ispec = 1,nspec

      xminval = +HUGEVAL
      yminval = +HUGEVAL
      xmaxval = -HUGEVAL
      ymaxval = -HUGEVAL

      ! only loop on the four corners of each element to get a typical size
      do j = 1,NGLLZ,NGLLZ-1
        do i = 1,NGLLX,NGLLX-1
          iglob = ibool(i,j,ispec)
          xmaxval = max(coord(1,iglob),xmaxval)
          xminval = min(coord(1,iglob),xminval)
          ymaxval = max(coord(2,iglob),ymaxval)
          yminval = min(coord(2,iglob),yminval)
        enddo
      enddo

      ! compute the minimum typical "size" of an element in the mesh
      xtypdist = min(xtypdist,xmaxval-xminval)
      xtypdist = min(xtypdist,ymaxval-yminval)

    enddo

    ! define a tolerance, small with respect to the minimum size
    xtol = 1.d-4 * xtypdist

! detect the points that are on the same horizontal line (i.e. at the same height Z)
! and that have a value of the horizontal coordinate X that differs by exactly the periodicity length;
! if so, make them all have the same global number, which will then implement periodic boundary conditions automatically.
! We select the smallest value of iglob and assign it to all the points that are the same due to periodicity,
! this way the maximum value of the ibool() array will remain as small as possible.
!
! *** IMPORTANT: this simple algorithm will be slow for large meshes because it has a cost of NGLOB^2 / 2
! (where NGLOB is the number of points per MPI slice, not of the whole mesh though). This could be
! reduced to O(NGLOB log(NGLOB)) by using a quicksort algorithm on the coordinates of the points to detect the multiples
! (as implemented in routine createnum_fast() elsewhere in the code). This could be done one day if needed instead
! of the very simple double loop below.
    if (myrank == 0) then
      write(IMAIN,*) '  start detecting points for periodic boundary conditions '// &
                     '(the current algorithm can be slow and could be improved)...'
      call flush_IMAIN()
    endif

    counter = 0
    do iglob = 1,NGLOB-1
      do iglob2 = iglob + 1,NGLOB
        ! check if the two points have the exact same Z coordinate
        if (abs(coord(2,iglob2) - coord(2,iglob)) < xtol) then
          ! if so, check if their X coordinate differs by exactly the periodicity distance
          if (abs(abs(coord(1,iglob2) - coord(1,iglob)) - PERIODIC_HORIZ_DIST) < xtol) then
            ! if so, they are the same point, thus replace the highest value of ibool with the lowest
            ! to make them the same global point and thus implement periodicity automatically
            counter = counter + 1
            this_ibool_is_a_periodic_edge(iglob) = .true.
            this_ibool_is_a_periodic_edge(iglob2) = .true.
            do ispec = 1,nspec
              do j = 1,NGLLZ
                do i = 1,NGLLX
                  if (ibool(i,j,ispec) == iglob2) ibool(i,j,ispec) = iglob
                enddo
              enddo
            enddo
          endif
        endif
      enddo
    enddo

    if (myrank == 0) then
      write(IMAIN,*) '  done detecting points for periodic boundary conditions.'
      write(IMAIN,*)
      call flush_IMAIN()
    endif

    if (counter > 0) then
      write(IMAIN,*) '  implemented periodic conditions on ',counter,' grid points on proc ',myrank
    endif

    ! check if any points found
    call sum_all_i(counter,counter_all)

    if (myrank == 0) then
      write(IMAIN,*) '  total number of grid points found for periodic conditions = ',counter_all
      write(IMAIN,*)
      if (counter_all == 0) then
        write(IMAIN,*) '  No grid points found for periodic conditions.'
        write(IMAIN,*) '  Detection uses a typical element size ',xtypdist,'and position tolerance ',xtol
        write(IMAIN,*) '  Please check if periodic horizontal distance ',sngl(PERIODIC_HORIZ_DIST), &
                       'is coherent with mesh dimensions'
        write(IMAIN,*)
      endif
      call flush_IMAIN()
    endif

  endif ! of if (ADD_PERIODIC_CONDITIONS)

  end subroutine setup_mesh_periodic_edges

!
!-----------------------------------------------------------------------------------
!

  subroutine setup_mesh_acoustic_forcing_edges()

! acoustic forcing edge detection

  use constants, only: IMAIN,IBOTTOM,IRIGHT,ITOP,ILEFT
  use specfem_par

  implicit none

  ! local parameters
  integer :: ipoin1D

  ! acoustic forcing edge detection
  ! the elements forming an edge are already known (computed in meshfem2D),
  ! the common nodes forming the edge are computed here
  if (ACOUSTIC_FORCING) then

    ! user output
    if (myrank == 0) then
      write(IMAIN,*)
      write(IMAIN,*) 'Acoustic forcing simulation'
      write(IMAIN,*)
      write(IMAIN,*) 'Beginning of acoustic forcing edge detection'
      call flush_IMAIN()
    endif

    ! define i and j points for each edge
    do ipoin1D = 1,NGLLX

      ivalue(ipoin1D,IBOTTOM) = NGLLX - ipoin1D + 1
      ivalue_inverse(ipoin1D,IBOTTOM) = ipoin1D
      jvalue(ipoin1D,IBOTTOM) = NGLLZ
      jvalue_inverse(ipoin1D,IBOTTOM) = NGLLZ

      ivalue(ipoin1D,IRIGHT) = 1
      ivalue_inverse(ipoin1D,IRIGHT) = 1
      jvalue(ipoin1D,IRIGHT) = NGLLZ - ipoin1D + 1
      jvalue_inverse(ipoin1D,IRIGHT) = ipoin1D

      ivalue(ipoin1D,ITOP) = ipoin1D
      ivalue_inverse(ipoin1D,ITOP) = NGLLX - ipoin1D + 1
      jvalue(ipoin1D,ITOP) = 1
      jvalue_inverse(ipoin1D,ITOP) = 1

      ivalue(ipoin1D,ILEFT) = NGLLX
      ivalue_inverse(ipoin1D,ILEFT) = NGLLX
      jvalue(ipoin1D,ILEFT) = ipoin1D
      jvalue_inverse(ipoin1D,ILEFT) = NGLLZ - ipoin1D + 1

    enddo

  endif ! if (ACOUSTIC_FORCING)

  ! synchronizes all processes
  call synchronize_all()

  end subroutine setup_mesh_acoustic_forcing_edges

!
!-----------------------------------------------------------------------------------
!

  subroutine setup_mesh_material_properties()

! sets up velocity model arrays

  use constants, only: IMAIN,FOUR_THIRDS,TWO_THIRDS,HUGEVAL

  ! vtk output
  use constants, only: OUTPUT_FILES

  use specfem_par

  implicit none

  ! local parameters
  integer :: nspec_ext,nspec_tmp,nspec_all
  integer :: i,j,ispec,ier,imaterial
  ! temporary arrays for reading
  real(kind=CUSTOM_REAL), dimension(:,:,:), allocatable :: rhoext,vsext,vpext
  real(kind=CUSTOM_REAL), dimension(:,:,:), allocatable :: QKappa_attenuationext,Qmu_attenuationext
  real(kind=CUSTOM_REAL), dimension(:,:,:), allocatable :: c11ext,c12ext,c13ext,c15ext,c22ext,c23ext,c25ext, &
                                                           c33ext,c35ext,c55ext
  real(kind=CUSTOM_REAL), dimension(:,:,:,:), allocatable :: spermittivityext,sconductivityext
  real(kind=CUSTOM_REAL), dimension(:,:,:), allocatable :: inv_magpermeabilityext

  ! for shifting of velocities if needed in the case of viscoelasticity
  double precision :: vp,vs,rhol,mul,lambdal,kappal,qmul,qkappal
  double precision :: phi,tort,kappa_s,kappa_f,kappa_fr,mu_s,mu_fr
  double precision :: rho_s,rho_f,rho_bar,eta_f,w_c
  double precision :: D_biot,H_biot,C_biot,M_biot
  double precision :: cpIsquare,cpIIsquare,cssquare,vpII
  double precision :: perm_xx,perm_xz,perm_zz
  double precision :: condlxx,condlzz
  double precision :: permlxx,permlzz
  double precision :: two_inv_magpermeability
  double precision :: cpxsquare,cpzsquare
  double precision, dimension(2):: econdl,eperml

  ! stats
  double precision :: tmp_val
  double precision :: vpmin_glob,vpmax_glob,vsmin_glob,vsmax_glob,rhomin_glob,rhomax_glob
  double precision :: qkappamin_glob,qkappamax_glob,qmumin_glob,qmumax_glob
  double precision :: vpIImin_glob,vpIImax_glob,phimin_glob,phimax_glob
  double precision :: vEmin_glob,vEmax_glob
  double precision :: c11min_glob,c11max_glob,c12min_glob,c12max_glob,c13min_glob,c13max_glob,c15min_glob,c15max_glob
  double precision :: c22min_glob,c22max_glob,c23min_glob,c23max_glob,c25min_glob,c25max_glob
  double precision :: c33min_glob,c33max_glob,c35min_glob,c35max_glob
  double precision :: c55min_glob,c55max_glob

  logical :: has_elasticity, has_poroelasticity, has_anisotropy, has_electromagnetic, has_fluid

  ! vtk output
  character(len=MAX_STRING_LEN) :: filename,prname
  double precision,dimension(:,:,:),allocatable :: tmp_store
  double precision,dimension(:),allocatable :: xstore,zstore

  ! collects total number
  call sum_all_i(nspec,nspec_all)

  ! A tomography material selects the tomography reader only for the default
  ! model. Explicit models supply their own properties, e.g. during inversion.
  if (tomo_material > 0) then
    if (trim(MODEL) == 'default') then
      MODEL = 'tomo'
    else if (trim(MODEL) /= 'tomo' .and. myrank == 0) then
      write(IMAIN,*) 'Warning: explicit MODEL = ',trim(MODEL),' takes precedence over TOMOGRAPHY_FILE'
    endif
  endif

  ! user output
  if (myrank == 0) then
    write(IMAIN,*) 'Material properties:'
    write(IMAIN,*) '  MODEL                   : ',trim(MODEL)
    write(IMAIN,*) '  nspec                   : ',nspec_all
    write(IMAIN,*) '  external velocity model : ',use_external_velocity_model
    write(IMAIN,*)
    call flush_IMAIN()
  endif

  ! allocates material arrays
  if (use_external_velocity_model) then
    nspec_ext = nspec
  else
    ! dummy allocations
    nspec_ext = 1
  endif

  ! allocates temporary material arrays for reading external model values (vp vs rho QKappa Qmu)
  allocate(vpext(NGLLX,NGLLZ,nspec_ext), &
           vsext(NGLLX,NGLLZ,nspec_ext), &
           rhoext(NGLLX,NGLLZ,nspec_ext), &
           spermittivityext(2,NGLLX,NGLLZ,nspec_ext), &
           sconductivityext(2,NGLLX,NGLLZ,nspec_ext), &
           inv_magpermeabilityext(NGLLX,NGLLZ,nspec_ext), &
           QKappa_attenuationext(NGLLX,NGLLZ,nspec_ext), &
           Qmu_attenuationext(NGLLX,NGLLZ,nspec_ext),stat=ier)
  if (ier /= 0) call stop_the_code('Error allocating external model arrays for vp vs rho attenuation')
  vpext(:,:,:) = 0.0_CUSTOM_REAL; vsext(:,:,:) = 0.0_CUSTOM_REAL; rhoext(:,:,:) = 0.0_CUSTOM_REAL
  spermittivityext(:,:,:,:) = 0.0_CUSTOM_REAL; sconductivityext(:,:,:,:) = 0.0_CUSTOM_REAL
  inv_magpermeabilityext(:,:,:) = 0.0_CUSTOM_REAL
  QKappa_attenuationext(:,:,:) = 0.0_CUSTOM_REAL
  Qmu_attenuationext(:,:,:) = 0.0_CUSTOM_REAL

  ! allocates temporary material arrays for c11 c13 c15 c33 c35 c55 c12 c23 c25 c22
  allocate(c11ext(NGLLX,NGLLZ,nspec_ext), &
           c13ext(NGLLX,NGLLZ,nspec_ext), &
           c15ext(NGLLX,NGLLZ,nspec_ext), &
           c33ext(NGLLX,NGLLZ,nspec_ext), &
           c35ext(NGLLX,NGLLZ,nspec_ext), &
           c55ext(NGLLX,NGLLZ,nspec_ext), &
           c12ext(NGLLX,NGLLZ,nspec_ext), &
           c23ext(NGLLX,NGLLZ,nspec_ext), &
           c25ext(NGLLX,NGLLZ,nspec_ext), &
           c22ext(NGLLX,NGLLZ,nspec_ext),stat=ier)
  if (ier /= 0) call stop_the_code('Error allocating external model arrays for anisotropy')
  c11ext(:,:,:) = 0.0_CUSTOM_REAL; c13ext(:,:,:) = 0.0_CUSTOM_REAL; c15ext(:,:,:) = 0.0_CUSTOM_REAL
  c33ext(:,:,:) = 0.0_CUSTOM_REAL; c35ext(:,:,:) = 0.0_CUSTOM_REAL; c55ext(:,:,:) = 0.0_CUSTOM_REAL
  c12ext(:,:,:) = 0.0_CUSTOM_REAL; c23ext(:,:,:) = 0.0_CUSTOM_REAL; c25ext(:,:,:) = 0.0_CUSTOM_REAL
  c22ext(:,:,:) = 0.0_CUSTOM_REAL

  ! reads in external models
  if (use_external_velocity_model) then
    ! user output
    if (myrank == 0) then
      if (trim(MODEL) == 'tomo') then
        write(IMAIN,*) '  assigning an external tomography velocity and density model'
      else
        write(IMAIN,*) '  assigning an external velocity and density model'
      endif
      call flush_IMAIN()
    endif

    call read_external_model(rhoext,vpext,vsext,QKappa_attenuationext,Qmu_attenuationext, &
                             nspec_ext,c11ext,c12ext,c13ext,c15ext,c22ext,c23ext,c25ext,c33ext,c35ext,c55ext, &
                             spermittivityext,sconductivityext,inv_magpermeabilityext)
  endif


  ! allocates material arrays (acoustic/elastic/poroelastic - isotropic)
  allocate(kappastore(NGLLX,NGLLZ,nspec), &
           mustore(NGLLX,NGLLZ,nspec), &
           rhostore(NGLLX,NGLLZ,nspec), &
           qkappa_attenuation_store(NGLLX,NGLLZ,nspec), &
           qmu_attenuation_store(NGLLX,NGLLZ,nspec), &
           rho_vpstore(NGLLX,NGLLZ,nspec), &
           rho_vsstore(NGLLX,NGLLZ,nspec),stat=ier)
  if (ier /= 0) call stop_the_code('Error allocating material arrays')
  kappastore(:,:,:) = 0.0_CUSTOM_REAL
  mustore(:,:,:) = 0.0_CUSTOM_REAL
  rhostore(:,:,:) = 0.0_CUSTOM_REAL
  qkappa_attenuation_store(:,:,:) = 0.0_CUSTOM_REAL
  qmu_attenuation_store(:,:,:) = 0.0_CUSTOM_REAL
  rho_vpstore(:,:,:) = 0.0_CUSTOM_REAL
  rho_vsstore(:,:,:) = 0.0_CUSTOM_REAL

  ! poroelastic materials
  if (any_poroelastic) then
    nspec_tmp = nspec
  else
    nspec_tmp = 1  ! for dummy allocation
  endif

  ! allocates arrays (needed if poroelastic domains present in this slice)
  allocate(tortstore(NGLLX,NGLLZ,nspec_tmp), &
           phistore(NGLLX,NGLLZ,nspec_tmp), &
           rhoarraystore(2,NGLLX,NGLLZ,nspec_tmp), &
           kappaarraystore(3,NGLLX,NGLLZ,nspec_tmp), &
           permstore(3,NGLLX,NGLLZ,nspec_tmp), &
           etastore(NGLLX,NGLLZ,nspec_tmp), &
           vpIIstore(NGLLX,NGLLZ,nspec_tmp), &
           mufr_store(NGLLX,NGLLZ,nspec_tmp),stat=ier)
  if (ier /= 0) call stop_the_code('Error allocating poroelastic material arrays')
  tortstore(:,:,:) = 0.0_CUSTOM_REAL
  phistore(:,:,:) = 0.0_CUSTOM_REAL
  rhoarraystore(:,:,:,:) = 0.0_CUSTOM_REAL
  kappaarraystore(:,:,:,:) = 0.0_CUSTOM_REAL
  permstore(:,:,:,:) = 0.0_CUSTOM_REAL
  etastore(:,:,:) = 0.0_CUSTOM_REAL
  vpIIstore(:,:,:) = 0.0_CUSTOM_REAL
  mufr_store(:,:,:) = 0.0_CUSTOM_REAL

  ! for stats
  vpIImin_glob = +HUGEVAL
  vpIImax_glob = 0.d0
  phimin_glob = +HUGEVAL
  phimax_glob = 0.d0

 ! electromagnetic materials
  if (any_electromagnetic) then
    nspec_tmp = nspec
  else
    nspec_tmp = 1  ! for dummy allocation
  endif

! allocates arrays (needed if electromagnetic domains present in this slice)
  allocate(spermittivitystore(2,NGLLX,NGLLZ,nspec_tmp), &
           sconductivitystore(2,NGLLX,NGLLZ,nspec_tmp), &
           inv_magpermeabilitystore(NGLLX,NGLLZ,nspec_tmp), &
           vEstore(NGLLX,NGLLZ,nspec_tmp), stat=ier)
  if (ier /= 0) call stop_the_code('Error allocating electromagnetic material arrays')
  spermittivitystore(:,:,:,:) = 0.0_CUSTOM_REAL
  sconductivitystore(:,:,:,:) = 0.0_CUSTOM_REAL
  inv_magpermeabilitystore(:,:,:) = 0.0_CUSTOM_REAL
  vEstore(:,:,:) = 0.0_CUSTOM_REAL

  ! for stats
  vEmin_glob = +HUGEVAL
  vEmax_glob = 0.d0

  ! user output
  if (myrank == 0) then
    write(IMAIN,*) '  setting up material arrays'
    call flush_IMAIN()
  endif

  ! sets new material properties
  ! note: velocities might have been shifted by attenuation
  do ispec = 1,nspec

    ! material
    if (ispec_is_electromagnetic(ispec)) then
      ! material is electromagnetic
      do j = 1,NGLLZ
        do i = 1,NGLLX
          ! gets material values
          if (use_external_velocity_model) then
            ! external model
            permlxx = spermittivityext(1,i,j,ispec)  !e11
            permlzz = spermittivityext(2,i,j,ispec)  !e33
            condlxx = sconductivityext(1,i,j,ispec)  !sig11
            condlzz = sconductivityext(2,i,j,ispec)  !sig33
            two_inv_magpermeability = 2.d0 * inv_magpermeabilityext(i,j,ispec) !2mu0^-1
          else
            ! internal mesh
            permlxx = spermittivity(1,kmato(ispec))   !e11
            permlzz = spermittivity(2,kmato(ispec))   !e33
            condlxx = sconductivity(1,kmato(ispec))   !sig11
            condlzz = sconductivity(2,kmato(ispec))   !sig33
            two_inv_magpermeability = 2.d0 * inv_magpermeability(kmato(ispec)) !2mu0^-1
          endif

          call get_electromagnetic_velocities(cpxsquare,cpzsquare,econdl,eperml, &
                                              ATTENUATION_CONDUCTIVITY,ATTENUATION_PERMITTIVITY, &
                                              f0_electromagnetic, &
                                              Qe11_electromagnetic(kmato(ispec)),Qe33_electromagnetic(kmato(ispec)), &
                                              Qs11_electromagnetic(kmato(ispec)),Qs33_electromagnetic(kmato(ispec)), &
                                              permlxx,permlzz,condlxx,condlzz,two_inv_magpermeability)

          ! stores
          vEstore(i,j,ispec)=max(sqrt(cpxsquare),sqrt(cpzsquare))
          spermittivitystore(1,i,j,ispec)=permlxx
          spermittivitystore(2,i,j,ispec)=permlzz
          sconductivitystore(1,i,j,ispec)=condlxx
          sconductivitystore(2,i,j,ispec)=condlzz
          inv_magpermeabilitystore(i,j,ispec)=two_inv_magpermeability/2.d0

          vEmin_glob = min(vEmin_glob,max(sqrt(cpxsquare),sqrt(cpzsquare)))
          vEmax_glob = max(vEmax_glob,max(sqrt(cpxsquare),sqrt(cpzsquare)))
        enddo
      enddo

      ! element done, goto next one
      cycle
    endif

    ! acoustic/elastic/poroelastic elements
    do j = 1,NGLLZ
      do i = 1,NGLLX
        ! gets material values
        if (use_external_velocity_model) then
          ! external model
          rhol = rhoext(i,j,ispec)
          vp = vpext(i,j,ispec)
          vs = vsext(i,j,ispec)
          ! determins mu and kappa
          mul = rhol * vs * vs
          if (AXISYM) then ! CHECK kappa
            kappal = rhol * vp * vp - FOUR_THIRDS * mul   ! kappa derived from vp,vs
          else
            kappal = rhol * vp * vp - mul
          endif
          ! to compare:
          !lambdal = rhol * vp*vp - TWO * mul
          !if (AXISYM) then ! CHECK kappa
          !  kappal = lambdal + TWO_THIRDS * mul
          !  vp = sqrt((kappal + FOUR_THIRDS * mul)/rhol)
          !else
          !  kappal = lambdal + mul
          !  vp = sqrt((kappal + mul)/rhol)
          !endif
          !
          ! and/or:
          !if (AXISYM) then
          !  lambdal = kappal - TWO_THIRDS * mul
          !else
          !  lambdal = kappal - mul
          !endif
          !attenuation
          qmul = Qmu_attenuationext(i,j,ispec)
          qkappal = QKappa_attenuationext(i,j,ispec)
        else
          ! internal mesh
          imaterial = kmato(ispec)

          rhol = density(1,imaterial)
          lambdal = poroelastcoef(1,1,imaterial)
          mul = poroelastcoef(2,1,imaterial)

          if (AXISYM) then ! CHECK kappa
            kappal = lambdal + TWO_THIRDS * mul           ! kappa derived from lame parameters lambda,mu
            vp = sqrt((kappal + FOUR_THIRDS * mul)/rhol)
          else
            kappal = lambdal + mul
            vp = sqrt((kappal + mul)/rhol)
          endif
          ! attenuation
          qmul = Qmu_attenuationcoef(imaterial)
          qkappal = Qkappa_attenuationcoef(imaterial)
        endif

        ! note: poroelastic materials are only defined using internal meshes so far, no external model defines it yet.
        !       in future, this might change and the corresponding arrays might have to be taken below.

        ! overimposes values for poroelastic elements
        if (ispec_is_poroelastic(ispec)) then
          ! poroelastic material
          call get_poroelastic_material(ispec,phi,tort,mu_s,kappa_s,rho_s,kappa_f,rho_f,eta_f,mu_fr,kappa_fr,rho_bar)

          ! Biot coefficients for the input phi
          call get_poroelastic_Biot_coeff(phi,kappa_s,kappa_f,kappa_fr,mu_fr,D_biot,H_biot,C_biot,M_biot)

          ! permeability
          perm_xx = permeability(1,kmato(ispec))
          perm_xz = permeability(2,kmato(ispec))
          perm_zz = permeability(3,kmato(ispec))

          ! computes velocities
          call get_poroelastic_velocities(cpIsquare,cpIIsquare,cssquare,H_biot,C_biot,M_biot,mu_fr,phi, &
                                          tort,rho_s,rho_f,eta_f,perm_xx, &
                                          f0_source(1),freq0_poroelastic,Q0_poroelastic,w_c,ATTENUATION_PORO_FLUID_PART)

          vp = sqrt(cpIsquare)    ! vpI
          vpII = sqrt(cpIIsquare) ! vpII
          vs = sqrt(cssquare)

          rhol = rho_s                  ! for density array rhostore used in check_grid()
          mul = rhol * vs * vs          ! for shear modulus used in check_grid()
          kappal = rhol * vp * vp - mul ! for bulk modulus

          ! stores specific poroelastic properties
          phistore(i,j,ispec) = phi
          tortstore(i,j,ispec) = tort

          rhoarraystore(1,i,j,ispec) = rho_s    ! density for solid part
          rhoarraystore(2,i,j,ispec) = rho_f    ! density for fluid part

          kappaarraystore(1,i,j,ispec) = kappa_s  ! solid
          kappaarraystore(2,i,j,ispec) = kappa_f  ! fluid
          kappaarraystore(3,i,j,ispec) = kappa_fr ! frame

          mufr_store(i,j,ispec) = mu_fr   ! frame
          etastore(i,j,ispec) = eta_f     ! fluid

          permstore(1,i,j,ispec) = perm_xx
          permstore(2,i,j,ispec) = perm_xz
          permstore(3,i,j,ispec) = perm_zz

          vpIIstore(i,j,ispec) = vpII           ! for stacey and check_grid() routines

          ! stats
          vpIImin_glob = min(vpIImin_glob,vpII)
          vpIImax_glob = max(vpIImax_glob,vpII)
          phimin_glob = min(phimin_glob,phi)
          phimax_glob = max(phimax_glob,phi)
        endif

        ! stores moduli
        rhostore(i,j,ispec) = rhol
        mustore(i,j,ispec) = mul
        kappastore(i,j,ispec) = kappal

        qmu_attenuation_store(i,j,ispec) = qmul
        qkappa_attenuation_store(i,j,ispec) = qkappal

        ! stores density times vp and vs
        vs = sqrt(mul/rhol)

        rho_vpstore(i,j,ispec) = rhol * vp
        rho_vsstore(i,j,ispec) = rhol * vs
      enddo
    enddo

  enddo

  ! anisotropy
  if (any_anisotropy .or. nspec_ext == nspec) then
    nspec_tmp = nspec
  else
    nspec_tmp = 1  ! for dummy allocation
  endif

  ! allocates arrays in case of anisotropy (needed if anisotropic elements present in this slice)
  allocate(c11store(NGLLX,NGLLZ,nspec_tmp), &
           c12store(NGLLX,NGLLZ,nspec_tmp), &
           c13store(NGLLX,NGLLZ,nspec_tmp), &
           c15store(NGLLX,NGLLZ,nspec_tmp), &
           c22store(NGLLX,NGLLZ,nspec_tmp), &
           c23store(NGLLX,NGLLZ,nspec_tmp), &
           c25store(NGLLX,NGLLZ,nspec_tmp), &
           c33store(NGLLX,NGLLZ,nspec_tmp), &
           c35store(NGLLX,NGLLZ,nspec_tmp), &
           c55store(NGLLX,NGLLZ,nspec_tmp),stat=ier)
  if (ier /= 0) call stop_the_code('Error allocating aniso material arrays')
  c11store(:,:,:) = 0.0_CUSTOM_REAL
  c12store(:,:,:) = 0.0_CUSTOM_REAL
  c13store(:,:,:) = 0.0_CUSTOM_REAL
  c15store(:,:,:) = 0.0_CUSTOM_REAL
  c22store(:,:,:) = 0.0_CUSTOM_REAL
  c23store(:,:,:) = 0.0_CUSTOM_REAL
  c25store(:,:,:) = 0.0_CUSTOM_REAL
  c33store(:,:,:) = 0.0_CUSTOM_REAL
  c35store(:,:,:) = 0.0_CUSTOM_REAL
  c55store(:,:,:) = 0.0_CUSTOM_REAL

  ! sets anisotropic parameters
  if (any_anisotropy .or. nspec_tmp == nspec) then
    ! user output
    if (myrank == 0) then
      write(IMAIN,*) '  setting up anisotropic arrays'
      call flush_IMAIN()
    endif

    do ispec = 1,nspec
      ! checks anisotropic flag only valid for elastic elements
      if (.not. ispec_is_elastic(ispec)) then
        if (ispec_is_anisotropic(ispec)) then
          print *,'Error: element ',ispec,' has anisotropy but is not elastic! this is not supported yet!'
          print *,'  element ',ispec,' has flags acoustic: ',ispec_is_acoustic(ispec), &
                  'elastic: ',ispec_is_elastic(ispec),' poroelastic: ',ispec_is_poroelastic(ispec)
          stop 'Invalid anisotropy flag for non-elastic element'
        endif
      endif

      ! fills anisotropic store
      ! there's no need to distinguish between elastic and non-elastic elements
      ! for non-elastic elements, the values in arrays c11ext,.. or anistropycoef(..) are just zero
      do j = 1,NGLLZ
        do i = 1,NGLLX
          if (use_external_velocity_model) then
            c11store(i,j,ispec) = c11ext(i,j,ispec)
            c12store(i,j,ispec) = c12ext(i,j,ispec)
            c13store(i,j,ispec) = c13ext(i,j,ispec)
            c15store(i,j,ispec) = c15ext(i,j,ispec)
            c22store(i,j,ispec) = c22ext(i,j,ispec) ! for AXISYM
            c23store(i,j,ispec) = c23ext(i,j,ispec)
            c25store(i,j,ispec) = c25ext(i,j,ispec)
            c33store(i,j,ispec) = c33ext(i,j,ispec)
            c35store(i,j,ispec) = c35ext(i,j,ispec)
            c55store(i,j,ispec) = c55ext(i,j,ispec)
          else
            c11store(i,j,ispec) = real(anisotropycoef(1,kmato(ispec)),kind=CUSTOM_REAL)  ! c11
            c13store(i,j,ispec) = real(anisotropycoef(2,kmato(ispec)),kind=CUSTOM_REAL)  ! c13
            c15store(i,j,ispec) = real(anisotropycoef(3,kmato(ispec)),kind=CUSTOM_REAL)  ! c15
            c33store(i,j,ispec) = real(anisotropycoef(4,kmato(ispec)),kind=CUSTOM_REAL)  ! c33
            c35store(i,j,ispec) = real(anisotropycoef(5,kmato(ispec)),kind=CUSTOM_REAL)  ! c35
            c55store(i,j,ispec) = real(anisotropycoef(6,kmato(ispec)),kind=CUSTOM_REAL)  ! c55
            c12store(i,j,ispec) = real(anisotropycoef(7,kmato(ispec)),kind=CUSTOM_REAL)  ! c12
            c23store(i,j,ispec) = real(anisotropycoef(8,kmato(ispec)),kind=CUSTOM_REAL)  ! c23
            c25store(i,j,ispec) = real(anisotropycoef(9,kmato(ispec)),kind=CUSTOM_REAL)  ! c25
            c22store(i,j,ispec) = real(anisotropycoef(10,kmato(ispec)),kind=CUSTOM_REAL) ! c22 for AXISYM
          endif
        enddo
      enddo
    enddo
  endif

  ! free temporary arrays
  deallocate(rhoext,vpext,vsext)
  deallocate(QKappa_attenuationext,Qmu_attenuationext)
  deallocate(c11ext,c13ext,c15ext,c33ext,c35ext,c55ext,c12ext,c23ext,c25ext,c22ext)
  deallocate(spermittivityext,sconductivityext,inv_magpermeabilityext)

  ! stats
  ! check if any acoustic elements in domains
  call any_all_l(any_acoustic,has_fluid)
  if (has_fluid) then
    ! rho
    tmp_val = minval(rhostore)
    call min_all_dp(tmp_val, rhomin_glob)
    tmp_val = maxval(rhostore)
    call max_all_dp(tmp_val, rhomax_glob)
    ! vp
    if (AXISYM) then
      ! vp = sqrt( (kappa + FOUR_THIRDS * mu)/rho) )
      tmp_val = minval(sqrt((kappastore + FOUR_THIRDS * mustore)/rhostore))
      call min_all_dp(tmp_val, vpmin_glob)
      tmp_val = maxval(sqrt((kappastore + FOUR_THIRDS * mustore)/rhostore))
      call max_all_dp(tmp_val, vpmax_glob)
    else
      ! vp = sqrt( (kappa + mu)/rho) )
      tmp_val = minval(sqrt((kappastore + mustore)/rhostore))
      call min_all_dp(tmp_val, vpmin_glob)
      tmp_val = maxval(sqrt((kappastore + mustore)/rhostore))
      call max_all_dp(tmp_val, vpmax_glob)
    endif
    ! Qkappa
    tmp_val = minval(qkappa_attenuation_store)
    call min_all_dp(tmp_val, qkappamin_glob)
    tmp_val = maxval(qkappa_attenuation_store)
    call max_all_dp(tmp_val, qkappamax_glob)
  endif

  ! check if any (poro)elastic elements in domains
  call any_all_l(any_elastic,has_elasticity)
  if (has_elasticity) then
    ! rho
    tmp_val = minval(rhostore)
    call min_all_dp(tmp_val, rhomin_glob)
    tmp_val = maxval(rhostore)
    call max_all_dp(tmp_val, rhomax_glob)
    ! vs
    tmp_val = minval(sqrt(mustore/rhostore))   ! vs = sqrt(mu/rho)
    call min_all_dp(tmp_val, vsmin_glob)
    tmp_val = maxval(sqrt(mustore/rhostore))
    call max_all_dp(tmp_val, vsmax_glob)
    ! vp
    if (AXISYM) then
      ! vp = sqrt( (kappa + FOUR_THIRDS * mu)/rho) )
      tmp_val = minval(sqrt((kappastore + FOUR_THIRDS * mustore)/rhostore))
      call min_all_dp(tmp_val, vpmin_glob)
      tmp_val = maxval(sqrt((kappastore + FOUR_THIRDS * mustore)/rhostore))
      call max_all_dp(tmp_val, vpmax_glob)
    else
      ! vp = sqrt( (kappa + mu)/rho) )
      tmp_val = minval(sqrt((kappastore + mustore)/rhostore))
      call min_all_dp(tmp_val, vpmin_glob)
      tmp_val = maxval(sqrt((kappastore + mustore)/rhostore))
      call max_all_dp(tmp_val, vpmax_glob)
    endif
    ! Qkappa
    tmp_val = minval(qkappa_attenuation_store)
    call min_all_dp(tmp_val, qkappamin_glob)
    tmp_val = maxval(qkappa_attenuation_store)
    call max_all_dp(tmp_val, qkappamax_glob)
    ! Qmu
    tmp_val = minval(qmu_attenuation_store)
    call min_all_dp(tmp_val, qmumin_glob)
    tmp_val = maxval(qmu_attenuation_store)
    call max_all_dp(tmp_val, qmumax_glob)
  endif

  ! poroelasticity
  ! check if any poroelastic elements in domains
  call any_all_l(any_poroelastic,has_poroelasticity)
  if (has_poroelasticity) then
    ! vpII
    tmp_val = vpIImin_glob
    call min_all_dp(tmp_val, vpIImin_glob)
    tmp_val = vpIImax_glob
    call max_all_dp(tmp_val, vpIImax_glob)
    ! phi
    tmp_val = phimin_glob
    call min_all_dp(tmp_val, phimin_glob)
    tmp_val = phimax_glob
    call max_all_dp(tmp_val, phimax_glob)
  endif

  ! electromagnetic
  ! check if any electromagnetic elements in domains
  call any_all_l(any_electromagnetic,has_electromagnetic)
  if (has_electromagnetic) then
    ! vE
    tmp_val = vEmin_glob
    call min_all_dp(tmp_val, vEmin_glob)
    tmp_val = vEmax_glob
    call max_all_dp(tmp_val, vEmax_glob)
  endif

  ! anisotropy
  call any_all_l(any_anisotropy,has_anisotropy)
  if (has_anisotropy) then
    ! c11
    tmp_val = minval(c11store)
    call min_all_dp(tmp_val, c11min_glob)
    tmp_val = maxval(c11store)
    call max_all_dp(tmp_val, c11max_glob)
    ! c12
    tmp_val = minval(c12store)
    call min_all_dp(tmp_val, c12min_glob)
    tmp_val = maxval(c12store)
    call max_all_dp(tmp_val, c12max_glob)
    ! c13
    tmp_val = minval(c13store)
    call min_all_dp(tmp_val, c13min_glob)
    tmp_val = maxval(c13store)
    call max_all_dp(tmp_val, c13max_glob)
    ! c15
    tmp_val = minval(c15store)
    call min_all_dp(tmp_val, c15min_glob)
    tmp_val = maxval(c15store)
    call max_all_dp(tmp_val, c15max_glob)

    ! c22 - for Axisym
    tmp_val = minval(c22store)
    call min_all_dp(tmp_val, c22min_glob)
    tmp_val = maxval(c22store)
    call max_all_dp(tmp_val, c22max_glob)
    ! c23
    tmp_val = minval(c23store)
    call min_all_dp(tmp_val, c23min_glob)
    tmp_val = maxval(c23store)
    call max_all_dp(tmp_val, c23max_glob)
    ! c25
    tmp_val = minval(c25store)
    call min_all_dp(tmp_val, c25min_glob)
    tmp_val = maxval(c25store)
    call max_all_dp(tmp_val, c25max_glob)

    ! c33
    tmp_val = minval(c33store)
    call min_all_dp(tmp_val, c33min_glob)
    tmp_val = maxval(c33store)
    call max_all_dp(tmp_val, c33max_glob)
    ! c35
    tmp_val = minval(c35store)
    call min_all_dp(tmp_val, c35min_glob)
    tmp_val = maxval(c35store)
    call max_all_dp(tmp_val, c35max_glob)

    ! c55
    tmp_val = minval(c55store)
    call min_all_dp(tmp_val, c55min_glob)
    tmp_val = maxval(c55store)
    call max_all_dp(tmp_val, c55max_glob)
  endif

  ! user output
  if (myrank == 0) then
    if (has_fluid) then
      write(IMAIN,*) '  fluid:'
      write(IMAIN,*) '    rho : min/max = ',sngl(rhomin_glob),'/',sngl(rhomax_glob)
      write(IMAIN,*) '    vp  : min/max = ',sngl(vpmin_glob),'/',sngl(vpmax_glob)
      write(IMAIN,*)
    endif
    if (has_elasticity) then
      write(IMAIN,*) '  elasticitiy:'
      write(IMAIN,*) '    rho : min/max = ',sngl(rhomin_glob),'/',sngl(rhomax_glob)
      write(IMAIN,*) '    vs  : min/max = ',sngl(vsmin_glob),'/',sngl(vsmax_glob)
      write(IMAIN,*) '    vp  : min/max = ',sngl(vpmin_glob),'/',sngl(vpmax_glob)
      write(IMAIN,*)
    endif
    if (has_poroelasticity) then
      write(IMAIN,*) '  poroelasticity:'
      write(IMAIN,*) '    vpII: min/max = ',sngl(vpIImin_glob),'/',sngl(vpIImax_glob)
      write(IMAIN,*) '    phi : min/max = ',sngl(phimin_glob),'/',sngl(phimax_glob)
      write(IMAIN,*)
    endif
    if (has_electromagnetic) then
      write(IMAIN,*) '  electromagnetic:'
      write(IMAIN,*) '    vE: min/max = ',sngl(vEmin_glob),'/',sngl(vEmax_glob)
      write(IMAIN,*)
    endif
    if (has_anisotropy) then
      write(IMAIN,*) '  anisotropy:'
      write(IMAIN,*) '    c11: min/max = ',sngl(c11min_glob),'/',sngl(c11max_glob)
      write(IMAIN,*) '    c12: min/max = ',sngl(c12min_glob),'/',sngl(c12max_glob)
      write(IMAIN,*) '    c13: min/max = ',sngl(c13min_glob),'/',sngl(c13max_glob)
      write(IMAIN,*) '    c15: min/max = ',sngl(c15min_glob),'/',sngl(c15max_glob)
      if (AXISYM) &
        write(IMAIN,*) '    c22: min/max = ',sngl(c22min_glob),'/',sngl(c22max_glob),' -- for AXISYM'
      write(IMAIN,*) '    c23: min/max = ',sngl(c23min_glob),'/',sngl(c23max_glob)
      write(IMAIN,*) '    c25: min/max = ',sngl(c25min_glob),'/',sngl(c25max_glob)
      write(IMAIN,*) '    c33: min/max = ',sngl(c33min_glob),'/',sngl(c33max_glob)
      write(IMAIN,*) '    c35: min/max = ',sngl(c35min_glob),'/',sngl(c35max_glob)
      write(IMAIN,*) '    c55: min/max = ',sngl(c55min_glob),'/',sngl(c55max_glob)
      write(IMAIN,*)
    endif
    write(IMAIN,*) '  all material arrays done'
    write(IMAIN,*)
    call flush_IMAIN()
  endif

  ! VTK output
  if (SAVE_MESH_FILES) then
    allocate(tmp_store(NGLLX,NGLLZ,nspec), &
             xstore(nglob), &
             zstore(nglob),stat=ier)
    if (ier /= 0) call stop_the_code('Error allocating tmp_store array')
    tmp_store(:,:,:) = 0.d0
    xstore(:) = coord(1,:)
    zstore(:) = coord(2,:)
    write(prname,"(a,i5.5,a)") trim(OUTPUT_FILES)//'mesh',myrank,'_'

    if (any_elastic) then
      ! vs
      tmp_store(:,:,:) = sqrt( mustore / rhostore )
      filename = trim(prname) // 'vs'
      call write_VTK_data_gll_dp(nspec,nglob,ibool,xstore,zstore,tmp_store,filename)
      ! user output
      if (myrank == 0) write(IMAIN,*) '  written file: ',trim(filename) // '.vtk'

      ! vp
      if (AXISYM) then
        ! vp = sqrt( (kappa + FOUR_THIRDS * mu)/rho) )
        tmp_store(:,:,:) = sqrt( (kappastore + FOUR_THIRDS * mustore) / rhostore )
      else
        ! vp = sqrt( (kappa + mu)/rho) )
        tmp_store(:,:,:) = sqrt( (kappastore + mustore) / rhostore )
      endif
      filename = trim(prname) // 'vp'
      call write_VTK_data_gll_dp(nspec,nglob,ibool,xstore,zstore,tmp_store,filename)
      ! user output
      if (myrank == 0) write(IMAIN,*) '  written file: ',trim(filename) // '.vtk'

      ! rho
      tmp_store(:,:,:) = rhostore(:,:,:)
      filename = trim(prname) // 'rho'
      call write_VTK_data_gll_dp(nspec,nglob,ibool,xstore,zstore,tmp_store,filename)
      ! user output
      if (myrank == 0) write(IMAIN,*) '  written file: ',trim(filename) // '.vtk'
    endif

    if (any_poroelastic) then
      ! vpII
      tmp_store(:,:,:) = vpIIstore(:,:,:)
      filename = trim(prname) // 'vpII'
      call write_VTK_data_gll_dp(nspec,nglob,ibool,xstore,zstore,tmp_store,filename)
      ! user output
      if (myrank == 0) write(IMAIN,*) '  written file: ',trim(filename) // '.vtk'

      ! phi
      tmp_store(:,:,:) = phistore(:,:,:)
      filename = trim(prname) // 'phi'
      call write_VTK_data_gll_dp(nspec,nglob,ibool,xstore,zstore,tmp_store,filename)
      ! user output
      if (myrank == 0) write(IMAIN,*) '  written file: ',trim(filename) // '.vtk'
    endif

    if (any_electromagnetic) then
      ! vE
      tmp_store(:,:,:) = vEstore(:,:,:)
      filename = trim(prname) // 'vE'
      call write_VTK_data_gll_dp(nspec,nglob,ibool,xstore,zstore,tmp_store,filename)
      ! user output
      if (myrank == 0) write(IMAIN,*) '  written file: ',trim(filename) // '.vtk'
    endif

    if (any_anisotropy) then
      ! c11
      tmp_store(:,:,:) = c11store(:,:,:)
      filename = trim(prname) // 'c11'
      call write_VTK_data_gll_dp(nspec,nglob,ibool,xstore,zstore,tmp_store,filename)
      ! user output
      if (myrank == 0) write(IMAIN,*) '  written file: ',trim(filename) // '.vtk'

      if (AXISYM) then
        ! c22
        tmp_store(:,:,:) = c22store(:,:,:)
        filename = trim(prname) // 'c22'
        call write_VTK_data_gll_dp(nspec,nglob,ibool,xstore,zstore,tmp_store,filename)
        ! user output
        if (myrank == 0) write(IMAIN,*) '  written file: ',trim(filename) // '.vtk'
      endif
    endif

    ! finish user output
    if (myrank == 0) then
      write(IMAIN,*)
      call flush_IMAIN()
    endif

    ! free temporary arrays
    deallocate(tmp_store,xstore,zstore)
  endif

  ! synchronizes all processes
  call synchronize_all()

  end subroutine setup_mesh_material_properties

!
!-----------------------------------------------------------------------------------
!

  subroutine setup_mesh_basic_check()

! basic checks on mesh parameters

  use specfem_par

  implicit none

  ! local parameters
  integer :: ispec

  ! performs basic checks on parameters read
  ! mutually exclusive domain flags (element can only belong to a single domain)
  do ispec = 1,nspec
    ! exclusive domain flags
    if (ispec_is_acoustic(ispec) .and. ispec_is_elastic(ispec)) &
      call stop_the_code('Error invalid domain element found! element is acoustic and elastic, please check...')

    if (ispec_is_acoustic(ispec) .and. ispec_is_poroelastic(ispec)) &
      call stop_the_code('Error invalid domain element found! element is acoustic and poroelastic, please check...')

    if (ispec_is_acoustic(ispec) .and. ispec_is_electromagnetic(ispec)) &
      stop 'Error invalid domain element found! element is acoustic and electromagnetic, please check...'

    if (ispec_is_elastic(ispec) .and. ispec_is_poroelastic(ispec)) &
      call stop_the_code('Error invalid domain element found! element is elastic and poroelastic, please check...')

    if (ispec_is_elastic(ispec) .and. ispec_is_electromagnetic(ispec)) &
      stop 'Error invalid domain element found! element is elastic and electromagnetic, please check...'

    if (ispec_is_poroelastic(ispec) .and. ispec_is_electromagnetic(ispec)) &
      stop 'Error invalid domain element found! element is poroelastic and electromagnetic, please check...'

    ! un-assigned element
    if ((.not. ispec_is_acoustic(ispec)) .and. &
        (.not. ispec_is_elastic(ispec)) .and. &
        (.not. ispec_is_electromagnetic(ispec)) .and. &
        (.not. ispec_is_poroelastic(ispec))) &
      call stop_the_code('Error invalid domain element found! element has no domain (acoustic, elastic, poroelastic, &
                           & or electromagnetic), please check...')
  enddo

  ! synchronizes all processes
  call synchronize_all()

  end subroutine setup_mesh_basic_check

!
!-----------------------------------------------------------------------------------
!

  subroutine setup_mesh_domains()

! assigns global domain flags
!
! note: we call this routine only after we have read in a (possible) external model

  use constants, only: IMAIN
  use specfem_par

  implicit none

  ! local parameters
  integer :: nspec_acoustic_all,nspec_elastic_all,nspec_poroelastic_all,nspec_anisotropic_all,nspec_electromagnetic_all
  integer :: nspec_total,nspec_in_domains

  ! re-counts domain elements
  call get_simulation_domain_counts()

  ! gets total numbers for all slices (collected on main only)
  call sum_all_i(nspec_acoustic,nspec_acoustic_all)
  call sum_all_i(nspec_elastic,nspec_elastic_all)
  call sum_all_i(nspec_poroelastic,nspec_poroelastic_all)
  call sum_all_i(nspec_aniso,nspec_anisotropic_all)
  call sum_all_i(nspec_electromagnetic,nspec_electromagnetic_all)

  ! user output
  if (myrank == 0) then
    write(IMAIN,*) 'Domains:'
    write(IMAIN,*) '  total number of acoustic elements        = ',nspec_acoustic_all
    write(IMAIN,*) '  total number of elastic elements         = ',nspec_elastic_all
    if (nspec_anisotropic_all > 0) then
      write(IMAIN,*) '    with number of anisotropic elements         = ',nspec_anisotropic_all
    endif
    write(IMAIN,*) '  total number of poroelastic elements     = ',nspec_poroelastic_all
    write(IMAIN,*) '  total number of electromagnetic elements = ',nspec_electromagnetic_all
  endif

  nspec_in_domains = nspec_acoustic_all + nspec_elastic_all + nspec_poroelastic_all + nspec_electromagnetic_all

  ! checks with total
  call sum_all_i(nspec,nspec_total)
  if (myrank == 0) then
    if (nspec_total /= nspec_in_domains) then
      write(IMAIN,*) 'Error invalid total number of elements from domains ',nspec_in_domains,'instead of',nspec_total
      call exit_MPI(myrank,'Invalid total number of domain elements')
    endif
  endif

  ! purely anisotropic
  all_anisotropic = .false.
  if (count(ispec_is_anisotropic(:) .eqv. .true.) == nspec) all_anisotropic = .true.

  ! global domain flags
  ! (sets global flag for all slices)
  call any_all_l(any_elastic, ELASTIC_SIMULATION)
  call any_all_l(any_acoustic, ACOUSTIC_SIMULATION)
  call any_all_l(any_poroelastic, POROELASTIC_SIMULATION)
  call any_all_l(any_electromagnetic, ELECTROMAGNETIC_SIMULATION)

  ! check for solid attenuation
  if (.not. ELASTIC_SIMULATION .and. .not. ACOUSTIC_SIMULATION) then
    if (ATTENUATION_VISCOELASTIC) call exit_MPI(myrank,'currently cannot have attenuation if poroelastic simulation only')
  endif

  ! safety check
  if (POROELASTIC_SIMULATION) then
    if (ATTENUATION_PORO_FLUID_PART .and. time_stepping_scheme /= 1) &
      call stop_the_code('RK and LDDRK time scheme not supported for poroelastic simulations with attenuation')
    if (GRAVITY) &
      call stop_the_code('GRAVITY not supported for poroelastic simulations')
    if (GPU_MODE) &
      call stop_the_code('poroelastic not implemented in GPU MODE yet')
  endif

  if (ELECTROMAGNETIC_SIMULATION) then
    if (GRAVITY) &
      call stop_the_code('GRAVITY not supported for electromagnetic simulations')
    if (GPU_MODE) &
      call stop_the_code('electromagnetic not implemented in GPU MODE yet')
  endif

! absorbing boundaries work, but not perfect for anisotropic
!  if (all_anisotropic .and. anyabs) &
!    call exit_MPI(myrank,'Cannot put absorbing boundaries if anisotropic materials along edges')

  if (ATTENUATION_VISCOELASTIC .and. all_anisotropic) then
    call exit_MPI(myrank,'Cannot turn attenuation on in anisotropic materials for now (not implemented yet, but could be done)')
  endif

  ! synchronizes all processes
  call synchronize_all()

  end subroutine setup_mesh_domains
