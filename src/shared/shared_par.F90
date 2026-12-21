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

! note: the filename ending is .F90 to have pre-compilation with pragmas
!            (like #ifndef WITH_MPI) working properly

module constants

  implicit none

  include "constants.h"

  ! proc number for MPI process
  integer :: myrank

  ! a negative initial value is a convention that indicates that groups (i.e. sub-communicators, one per run) are off by default
  integer :: mygroup = -1

  ! create a copy of the original output file path, to which we may add a "run0001/", "run0002/", "run0003/" prefix later
  ! if NUMBER_OF_SIMULTANEOUS_RUNS > 1
  character(len=MAX_STRING_LEN) :: OUTPUT_FILES = OUTPUT_FILES_BASE

  ! if doing simultaneous runs for the same mesh and model, see who should read the mesh and the model and broadcast it to others
  ! we put a default value here
  logical :: I_should_read_the_database = .true.

end module constants

!
!========================================================================
!

module shared_input_parameters

! holds input parameters given in DATA/Par_file

  use constants, only: MAX_STRING_LEN, RegInt_K, STANDARD_GRAVITY

  implicit none

  !--------------------------------------------------------------
  ! variables for preparation for compuation (simulation type, mesher, et al)
  !--------------------------------------------------------------
  ! name assigned to the running example
  character(len=MAX_STRING_LEN) :: title

  ! simulation type
  integer :: SIMULATION_TYPE = 1

  ! NOISE_TOMOGRAPHY = 0 - turn noise tomography subroutines off; setting
  ! NOISE_TOMOGRAPHY equal to 0, in other words, results in an earthquake
  ! simulation rather than a noise simulation
  !
  ! NOISE_TOMOGRAPHY = 1 - compute "generating" wavefield and store the result;
  ! this stored wavefield is then used to compute the "ensemble forward"
  ! wavefield in the next noise simulation
  !
  ! NOISE_TOMOGRAPHY = 2 - compute "ensemble forward" wavefield and store the
  ! result; if an adjoint simulation is planned, users need to store
  ! seismograms (actually, cross-correlograms) for later processing
  !
  ! NOISE_TOMOGRAPHY = 3 - carry out adjoint simulation; users need to supply
  ! adjoint sources constructed from cross-correlograms computed during the
  ! "ensemble forward" step
  !
  ! For an explanation of terms and concepts in noise tomography, see "Tromp et
  ! al., 2011, Noise Cross-Correlation Sensitivity Kernels, Geophysical Journal
  ! International"
  integer :: NOISE_TOMOGRAPHY = 0

  ! save forward arrays at the end of the simulation
  logical :: SAVE_FORWARD = .false.

  ! variables used for partitioning
  integer :: NPROC = 1
  integer :: PARTITIONING_TYPE = 3     ! default SCOTCH == 3

  ! number of control nodes
  integer :: NGNOD = 4

  ! number of time steps
  integer (kind=RegInt_K) :: NSTEP = 0

  ! time step size
  double precision :: DT = 0.d0

  ! value of time_stepping_scheme to decide which time scheme will be used
  ! 1 = Newmark (2nd order),
  ! 2 = LDDRK4-6 (4th-order 6-stage low storage Runge-Kutta),
  ! 3 = classical 4th-order 4-stage Runge-Kutta
  integer :: time_stepping_scheme = 1

  ! simulation
  logical :: AXISYM = .false.

  logical :: P_SV = .true.

  ! computational platform type
  logical :: GPU_MODE = .false.

  ! creates/reads a binary database that allows to skip all time consuming setup steps in initialization
  ! 0 = does not read/create database
  ! 1 = creates database
  ! 2 = reads database
  integer :: setup_with_binary_database = 0

  ! mesh files when using external mesh
  character(len=MAX_STRING_LEN) :: MODEL = "default"
  character(len=MAX_STRING_LEN) :: SAVE_MODEL = "default"

  !#-----------------------------------------------------------------------------
  !#
  !# attenuation
  !#
  !#-----------------------------------------------------------------------------
  ! variables used for attenuation
  logical :: ATTENUATION_VISCOELASTIC     = .false.
  logical :: ATTENUATION_PORO_FLUID_PART  = .false.
  logical :: ATTENUATION_VISCOACOUSTIC    = .false.
  logical :: ATTENUATION_PERMITTIVITY     = .false.
  logical :: ATTENUATION_CONDUCTIVITY     = .false.
  double precision :: Q0_poroelastic = 9999.d0
  double precision :: freq0_poroelastic = 1.d0

  integer :: N_SLS = 3
  double precision :: ATTENUATION_f0_REFERENCE = 1.d0
  double precision :: f0_electromagnetic = 1.d0
  logical :: READ_VELOCITIES_AT_f0 = .false.
  logical :: USE_SOLVOPT = .false.

  logical :: COMPUTE_FREQ_BAND_AUTOMATIC = .true.
  double precision :: MIN_ATTENUATION_PERIOD = 9999.d0
  double precision :: MAX_ATTENUATION_PERIOD = 9999.d0

  ! undo attenuation
  logical :: UNDO_ATTENUATION_AND_OR_PML = .false.
  ! variables used for iteration
  integer :: NT_DUMP_ATTENUATION = 0

  ! gravity
  logical :: GRAVITY = .false.
  double precision :: GRAVITY_CONST = STANDARD_GRAVITY

  ! modal filter for acoustic gravity free surface
  logical :: GRAVITY_MODAL_FILTER = .false.
  double precision :: MODAL_FILTER_DAMPING_RATE = 0.0d0   ! eta (1/s)
  integer :: MODAL_FILTER_NLAYERS = 1                     ! number of damped surface element layers
  integer :: MODAL_FILTER_CUTOFF = -1                     ! N_c for 2D box profile (-1 => N - 1)

  !#-----------------------------------------------------------------------------
  !#
  !# sources
  !#
  !#-----------------------------------------------------------------------------
  ! variables used for source-receiver geometry
  integer :: NSOURCES = 0
  logical :: force_normal_to_surface = .false.

  ! variables used for plane wave incidence
  logical :: initialfield = .false.
  logical :: add_Bielak_conditions_bottom = .false.
  logical :: add_Bielak_conditions_right  = .false.
  logical :: add_Bielak_conditions_top    = .false.
  logical :: add_Bielak_conditions_left   = .false.

  ! acoustic forcing of an acoustic medium at a rigid interface
  logical :: ACOUSTIC_FORCING = .false.

  ! noise simulations - source time function type
  integer :: noise_source_time_function_type = 0

  ! Flag for writing moving source databases or not
  logical :: write_moving_sources_database = .false.

  ! outputs source time function to file
  logical :: PRINT_SOURCE_TIME_FUNCTION = .false.

  !#-----------------------------------------------------------------------------
  !#
  !# receivers
  !#
  !#-----------------------------------------------------------------------------
  integer :: NSIGTYPE = 0
  character(len=MAX_STRING_LEN) :: seismotype = ""

  ! subsampling
  integer :: NTSTEP_BETWEEN_OUTPUT_SAMPLE = 1 ! depreated: subsamp_seismos, renamed to NTSTEP_BETWEEN_OUTPUT_SAMPLE

  ! for better accuracy of pressure output (uses 2nd time-derivatives of the initial source time function)
  logical :: USE_TRICK_FOR_BETTER_PRESSURE = .false.

  integer :: NTSTEP_BETWEEN_OUTPUT_SEISMOS = 100000 ! deprecated: NSTEP_BETWEEN_OUTPUT_SEISMOS has been renamed

  ! Integrated energy field output
  logical :: COMPUTE_INTEGRATED_ENERGY_FIELD = .false.

  ! use this t0 as earliest starting time rather than the automatically calculated one
  ! (must be positive and bigger than the automatically one to be effective;
  !  simulation will start at t = - t0)
  double precision :: USER_T0 = 0.d0

  ! seismogram format
  logical :: save_ASCII_seismograms = .false.
  logical :: save_binary_seismograms_single = .false.
  logical :: save_binary_seismograms_double = .false.
  ! output seismograms in Seismic Unix format (adjoint traces will be read in the same format)
  logical :: SU_FORMAT = .false.

  logical :: use_existing_STATIONS = .false.

  integer :: nreceiversets = 0

  double precision :: anglerec = 0.d0
  logical :: rec_normal_to_surface = .false.

  ! receiver sets
  integer, dimension(:),allocatable :: nrec_line
  double precision, dimension(:),allocatable :: xdeb,zdeb,xfin,zfin
  logical, dimension(:),allocatable :: record_at_surface_same_vertical

  !#-----------------------------------------------------------------------------
  !#
  !# adjoint kernel outputs
  !#
  !#-----------------------------------------------------------------------------
  ! kernel output in case of adjoint simulation
  logical :: save_ASCII_kernels = .false.
  logical :: SAVE_KERNEL_WEIGHTS = .false.
  integer :: NTSTEP_BETWEEN_COMPUTE_KERNELS = 1
  logical :: APPROXIMATE_HESS_KL = .false.
  logical :: NO_BACKWARD_RECONSTRUCTION = .false.

  !#-----------------------------------------------------------------------------
  !#
  !# boundary conditions
  !#
  !#-----------------------------------------------------------------------------

  ! PML
  logical :: PML_BOUNDARY_CONDITIONS = .false.
  integer :: NELEM_PML_THICKNESS = 0
  logical :: ROTATE_PML_ACTIVATE = .false.
  double precision :: ROTATE_PML_ANGLE = 0.d0
  double precision :: K_MIN_PML = 1.d0
  double precision :: K_MAX_PML = 1.d0
  double precision :: damping_change_factor_acoustic = 0.5d0
  double precision :: damping_change_factor_elastic = 1.d0
  logical :: PML_PARAMETER_ADJUSTMENT = .false.

  ! Stacey
  logical :: STACEY_ABSORBING_CONDITIONS = .false.

  ! for horizontal periodic conditions: detect common points between left and right edges
  logical :: ADD_PERIODIC_CONDITIONS = .false.
  ! horizontal periodicity distance for periodic conditions
  double precision :: PERIODIC_HORIZ_DIST = 0.d0

  !#-----------------------------------------------------------------------------
  !#
  !# velocity and density models
  !#
  !#-----------------------------------------------------------------------------
  ! to store density and velocity model
  ! (actual material table will be read in in src/meshfem2D/read_material_table.f90)
  integer :: nbmodels = 0

  ! input file name of TOMOGRAPHY
  character(len=MAX_STRING_LEN) :: TOMOGRAPHY_FILE = ""

  logical :: read_external_mesh = .false.

  !#-----------------------------------------------------------------------------
  !#
  !# PARAMETERS FOR EXTERNAL MESHING
  !#
  !#-----------------------------------------------------------------------------
  character(len=MAX_STRING_LEN) :: mesh_file = "mesh_file"
  character(len=MAX_STRING_LEN) :: nodes_coords_file = "nodes_coords_file"
  character(len=MAX_STRING_LEN) :: materials_file = "materials_file"
  character(len=MAX_STRING_LEN) :: free_surface_file = "free_surface_file"
  character(len=MAX_STRING_LEN) :: absorbing_surface_file = "absorbing_surface_file"
  character(len=MAX_STRING_LEN) :: acoustic_forcing_surface_file = "acoustic_forcing_surface_file"
  character(len=MAX_STRING_LEN) :: axial_elements_file = "axial_elements_file"
  character(len=MAX_STRING_LEN) :: absorbing_cpml_file = "absorbing_cpml_file"
  character(len=MAX_STRING_LEN) :: tangential_detection_curve_file = "tangential_detection_curve_file"

  character(len=MAX_STRING_LEN) :: nummaterial_velocity_file = "nummaterial_velocity_file"
  logical :: has_nummaterial_velocity_file = .false.

  !#-----------------------------------------------------------------------------
  !#
  !# PARAMETERS FOR INTERNAL MESHING
  !#
  !#-----------------------------------------------------------------------------
  ! input parameter for in-house mesher
  character(len=MAX_STRING_LEN) :: interfacesfile = "interfaces.dat"

  double precision :: xmin_param = 0.d0
  double precision :: xmax_param = 0.d0
  integer :: nx_param = 0

  ! variables used for absorbing boundary condition
  logical :: absorbbottom = .false.
  logical :: absorbright = .false.
  logical :: absorbtop = .false.
  logical :: absorbleft = .false.

  ! number of regions
  ! (see reading in of regions table in read_regions.f90 file)
  integer :: nbregions = 0

  !#-----------------------------------------------------------------------------
  !#
  !# display parameters
  !#
  !#-----------------------------------------------------------------------------
  ! general information during the computation and for information of the stability behavior during the simulation
  integer :: NTSTEP_BETWEEN_OUTPUT_INFO = 1000

  ! saves mesh files for visualization
  logical :: SAVE_MESH_FILES = .false.

  ! for later check of the grid
  logical :: output_grid_Gnuplot = .false.
  logical :: output_grid_ASCII = .false.

  ! for plotting the curve of energy
  logical :: OUTPUT_ENERGY = .false.
  integer :: NTSTEP_BETWEEN_OUTPUT_ENERGY = 100

  !#-----------------------------------------------------------------------------
  !#
  !# movies/images/snaphots
  !#
  !#-----------------------------------------------------------------------------
  ! time step interval for image output
  integer :: NTSTEP_BETWEEN_OUTPUT_IMAGES = 100

  ! threshold value
  double precision :: cutsnaps = 1.d0

  ! JPEG image
  logical :: output_color_image = .false.
  integer :: imagetype_JPEG = 3   ! default 3 = displ_norm
  ! factor to subsample color images output by the code (useful for very large models)
  double precision :: factor_subsample_image = 1.d0
  ! by default the code normalizes each image independently to its maximum; use this option to use the global maximum below instead
  logical :: USE_CONSTANT_MAX_AMPLITUDE = .false.
  ! constant maximum amplitude to use for all color images if the USE_CONSTANT_MAX_AMPLITUDE option is true
  double precision :: CONSTANT_MAX_AMPLITUDE_TO_USE = 0.d0
  ! nonlinear display to enhance small amplitudes in color images
  double precision :: POWER_DISPLAY_COLOR = 0.3d0
  logical :: DRAW_SOURCES_AND_RECEIVERS = .false.
  ! display acoustic layers as constant blue, because they likely correspond to water in the case of ocean acoustics
  ! or in the case of offshore oil industry experiments.
  ! (if off, display them as greyscale, as for elastic or poroelastic elements)
  logical :: DRAW_WATER_IN_BLUE = .false.
  ! use snapshot number in the file name of JPG color snapshots instead of the time step
  logical :: USE_SNAPSHOT_NUMBER_IN_FILENAME = .false.

  ! VTI data
  logical :: output_VTI
  integer,allocatable :: field_ids_VTI(:)
  integer :: nfield_ids_VTI
  ! factor to subsample VTI output by the code (useful for very large models)
  double precision :: factor_subsample_VTI

  ! Postscript image
  logical :: output_postscript_snapshot = .false.
  integer :: imagetype_postscript = 1  ! default 1 = displ vector
  logical :: meshvect = .false.
  logical :: modelvect = .false.
  logical :: boundvect = .false.
  logical :: interpol = .false.
  ! number of interpolation points
  integer :: pointsdisp = 1
  ! subsampling
  integer :: subsamp_postscript = 1
  double precision :: sizemax_arrows = 1.d0
  ! US letter paper or European A4
  logical :: US_LETTER = .false.

  ! Wave field dumps
  logical :: output_wavefield_dumps = .false.
  integer :: imagetype_wavefield_dumps = 1  ! default 1 = displ vector
  logical :: use_binary_for_wavefield_dumps = .false.

  ! NUMBER_OF_SIMULTANEOUS_RUNS
  integer :: NUMBER_OF_SIMULTANEOUS_RUNS = 1
  logical :: BROADCAST_SAME_MESH_AND_MODEL = .true.

end module shared_input_parameters

!
!========================================================================
!

module shared_parameters

! for now, this just holds all input parameters given in DATA/Par_file
! in future, we might want both mesher and solver to read in the Par_file, similar to how 3D versions are handled

  use shared_input_parameters

  implicit none

  ! for Bielak condition
  logical :: add_Bielak_conditions = .false.

  ! for PML or Stacey boundary condition
  logical :: any_abs = .false.

  ! for interpolated snapshot
  logical :: plot_lowerleft_corner_only = .false.

  ! to store density and velocity model
  integer, dimension(:),allocatable :: num_material
  integer, dimension(:),allocatable :: icodemat

  double precision, dimension(:),allocatable :: rho_s_read
  double precision, dimension(:),allocatable :: rho_f_read

  ! acoustic/elastic
  double precision, dimension(:),allocatable :: cp,cs,QKappa,Qmu

  ! anisotropic
  double precision, dimension(:),allocatable :: &
    aniso3,aniso4,aniso5,aniso6,aniso7,aniso8,aniso9,aniso10,aniso11,aniso12

  ! poroelastic
  ! note: adds ending _read to indicate these are readin values and to distinguish from solver arrays
  !       one could check if the solver arrays could be omitted and replaced with this ones in future...
  double precision, dimension(:),allocatable :: phi_read,tortuosity_read,permxx_read,permxz_read, &
       permzz_read,kappa_s_read,kappa_f_read,kappa_fr_read,eta_f_read,mu_fr_read

  ! electromagnetic (EM)
  double precision, dimension(:),allocatable :: mu0_read,e0_read,e11_read,e33_read,sig11_read,sig33_read, &
                              Qe11_read,Qe33_read,Qs11_read,Qs33_read

  ! compaction gradient
  ! (in particular for Marmousi2 which defines a compaction gradient to increase velocities with depth)
  double precision, dimension(:),allocatable :: compaction_grad

  ! mesh setup
  ! total number of elements
  integer :: nelmnts = 0

  ! interface file data
  integer :: nx_elem_internal = 0
  integer :: nz_elem_internal = 0
  integer :: nxread = 0
  integer :: nzread = 0

  ! from interfaces file
  integer :: max_npoints_interface = 0
  integer :: number_of_interfaces = 0
  integer, dimension(:), allocatable :: npoints_of_interfaces
  double precision, dimension(:,:), allocatable :: xinterface_coords,zinterface_coords

  ! vertical layers
  integer :: number_of_layers = 0
  integer, dimension(:), allocatable :: nz_layer

  ! seismogram output
  logical, parameter :: WRITE_SEISMOGRAMS_BY_MAIN = .true.

end module shared_parameters

!
!========================================================================
!

module source_file_par

  use constants, only: MAX_STRING_LEN

  implicit none

  ! source type parameters
  integer, dimension(:),allocatable ::  source_type,time_function_type

  ! location
  double precision, dimension(:),allocatable :: x_source,z_source

  ! moment tensor
  double precision, dimension(:),allocatable :: Mxx,Mzz,Mxz

  ! force
  double precision, dimension(:),allocatable :: anglesource
  double precision, dimension(:),allocatable :: factor

  ! source parameters
  double precision, dimension(:),allocatable :: tshift_src
  double precision, dimension(:),allocatable :: f0_source,burst_band_width

  ! horizontal and vertical velocities (for moving sources)
  double precision, dimension(:),allocatable :: vx_source,vz_source

  ! flag for fixation to surface (works only for internal meshes, not external ones)
  logical, dimension(:),allocatable ::  source_surf

  ! File name can't exceed MAX_STRING_LEN characters
  character(len=MAX_STRING_LEN), dimension(:),allocatable :: name_of_source_file

  ! Flag for moving sources
  logical :: SOURCE_IS_MOVING = .false.

end module source_file_par
