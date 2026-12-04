!  Copyright (C) 2002 Regents of the University of Michigan,
!  portions used with permission
!  For more information, see http://csem.engin.umich.edu/tools/swmf
module SP_ModPerpDiffusion

  ! Solve the perpendicular diffusion term in the Parker equation.
  ! Dperp acts on the mu-averaged f on the spherical mesh. The additional
  ! source term is split into gain and relative loss rates and applied at
  ! every mu on the field lines.
  !
  ! Step 1, in a meridional plane unrolled: r to the right, latitude
  ! up. Dotted: the sphere r = RPerp_C(iR) at the center of shell iR.
  ! A field line (o = node) meets it at the point * between two
  ! nodes (linear in r).
  !
  ! Sun   shell iR =  1           2             3       ...     nRPerp
  !  |                .           .   o---------*-----o-----------*-------o
  !  |                .   o-------*--/          .                 .
  !  |         o------*--/        .             .                 .
  !  |   o----/       .           .             .                 .
  !  o--/             .           .             .                 .
  !  o------o---------*-----o-----*-------o-----*---------o-------*-------o
  !  o--\             .           .             .                 .
  !  |   o----\       .           .             .                 .
  !  |         o------*--\        .             .                 .
  !  |                .   o-------*--\          .                 .
  !  |                .           .   o---------*-----o-----------*-------o
  !  +---------+-------------------------------------------------------+----> r
  !         RMinPerp                                                RMaxPerp
  !
  ! Part of one shell iR, unrolled in phi (right) and theta (down).
  ! *: intersection points (and the 2 poles if UsePoleTri); lines:
  ! their triangles (build_trmesh); x: cell centers (ThetaPerp_C,
  ! PhiPerp_C) of the uniform grid, nThetaPerp x nPhiPerp on every
  ! shell (XyzPerp_CB).
  !
  !   *-----------------------*-----------------------------*     +--> phi
  !   |  \                   /   \                        / |     |
  !   |    \ x       x     / x     \ x       x       x /    |     v
  !   |       \           /           \              /      |   theta
  !   |         \       /               \         /         |
  !   |      x     \ x /     x       x     \ x  /    x      |
  !   |              *-----------------------*              |
  !   |           /    \                  /     \           |
  !   |      x /     x   \   x       x /     x     \ x      |
  !   |     /             \         /                 \     |
  !   |  /                  \    /                       \  |
  !   *-----------------------*-----------------------------*
  !
  ! Flow of one call (o, * and x as above), with the arrays:
  !
  !   o line nodes                                     o line nodes
  !   |   Distribution_CB, DPerp_CB                    ^   Distribution_CB
  !   |                                                |
  !   |   Step 1                                       |   Step 7
  !   v                                                |
  !   * intersections                                  * intersections
  !   |   DistrR_IIBI, DPerp_IBI, XyzOrig_DII          ^   Gain_IV, LossRel_IV
  !   |                                                |
  !   |   Steps 2-3                                    |   Step 6
  !   v                                                |
  !   x cell centers --- Step 4 ---> x --- Step 5 ---> x
  !     DPerp_4D,                    source_4D         Gain_4D,
  !     DistrPerp_4D                                   LossRel_4D
  !
  ! Step 1: field lines => intersection points on multiple uniform layers
  !   (intersect_surf: each rank does its own lines; rank 0 gets the
  !   sum and broadcasts XyzOrig_DII)
  ! Step 2: Get DPerp at the cell center (uniform grid; ONLY 1st time)
  ! Step 3: Triangulation skeleton => Interpolate the VDF
  !   (Steps 2-3 on rank 0: each x from the 3 corners * of its
  !   triangle, f averaged over mu; then broadcast to all ranks)
  ! Step 4: Solve DPerp on the spherical mesh by FVM
  !   (in r, theta and phi; each rank does its contiguous shells
  !   iRPerpStart_I(iProc) to iRPerpEnd_I(iProc), with a ghost shell
  !   from each neighbor, and broadcasts its part of source_4D = df/dt)
  ! Step 5: Additional source term
  !   (every rank, all shells: split source_4D into Gain_4D >= 0 and
  !   LossRel_4D <= 0, the loss divided by DistrOld_4D, the f before
  !   Step 4)
  ! Step 6: Return the rates from the mesh to the intersections
  !   (each rank does its shells: each * from the 4 x around it,
  !   bilinear; then broadcast to all ranks)
  ! Step 7: Return the rates to the field-line nodes and apply them
  !   (each rank does its own lines; at every mu
  !   f = f*max(0, 1 + dt*LossRel) + dt*Gain)
  ! Steps 1-2 run only if IsFirstCall; ModAdvance passes .true. on
  ! every call.
  ! Public routines of the steps, also called by the drift test of
  ! test_transport.f90: Step 1 interp_distr_intersect, Step 3
  ! interp_distr_uniform, Steps 5-7 apply_source_linenode, Step 6
  ! interp_source_intersect and Step 7 interp_source_linenode.
  !
  ! Step 7 along one line, the inner boundary: f does not change
  ! below RMinGhostPerp = 1.105 Rs or above RPerp_C(nRPerp); the
  ! nodes from RMinGhostPerp up to RPerp_C(1) take the shell-1 rates,
  ! and the other nodes are linear in r between the 2 shells around
  ! them.
  !
  !  o----o----o----o----o----o--*-o----o----o--*-o---- ... -----o-*--o----o
  !  | unchanged |    shell 1    |   linear in r between shells    | unchanged
  !  +-----------+---------------+--------------+------ ... -------+-----> r
  !        RMinGhostPerp     RPerp_C(1)     RPerp_C(2)      RPerp_C(nRPerp)
  !
  ! Source-first coupling (time-accurate run, SP_ModAdvance::advance):
  ! prepare_perp_source(DtFull), once per time step before the line loop,
  ! does Steps 1-4 and 6 above from the f before the step, keeps the
  ! signed source (no gain/loss split) and returns it to the line nodes
  ! with the radial rules of Step 7 (Distribution_CB is not changed);
  ! apply_perp_source(iLine, nX, Dt) adds it in each accepted sub-step of
  ! the line loop, before the implicit parallel solve, as
  ! f = max(0, f + Dt*Rate); clear_perp_source drops it after the loop.
  ! diffuseperp_distribution (above) is unchanged and is still used by
  ! the steady state, the tests, and if UsePerpSourceFirst is false.
  use ModMpi
  use ModNumConst, ONLY: cPi, cTwoPi, cTiny
  use ModUtilities, ONLY: CON_stop
  use SP_ModDistribution, ONLY: Distribution_CB, IsDistNeg, check_dist_neg
  use SP_ModGrid, ONLY: nP, nMu, nLine, nLineAll, State_VIB, R_, X_, Z_
  use SP_ModSize, ONLY: nVertexMax
  use SP_ModTime, ONLY: IsSteadyState
  use SP_ModProc, ONLY: nProc, iProc, iComm, iError
  use SP_ModUnit, ONLY: Io2Si_V, Si2Io_V, UnitX_
  use SP_ModTurbulence, ONLY: DPerp_CB

  implicit none

  PRIVATE ! Except

  SAVE

  ! Public members:
  public :: read_param, init, diffuseperp_distribution, &
       interp_source_intersect, interp_source_linenode
  public :: solver_fvm_diffuse3d ! 3D FVM solver (test_transport.f90)
  ! Steps 1, 3 and 5-7 of diffuseperp_distribution (line f to the
  ! uniform grid, and a grid change back to the line nodes)
  public :: interp_distr_intersect, interp_distr_uniform, &
       apply_source_linenode
  ! Source-first coupling of the time-accurate run (see above)
  public :: prepare_perp_source, apply_perp_source, clear_perp_source
  ! Diffusion in space
  interface diffuseperp_distribution
     ! Global time step Dt
     module procedure diffuseperp_distribution_s
     ! DtLocal for (nP, nVertexMax, nLine)
     module procedure diffuseperp_distribution_c
  end interface diffuseperp_distribution

  ! Whether to include Perpendicular Diffusion
  logical, public :: UseDiffusionPerp = .false.
  character(len=15), public :: TypeDPerp = 'UseDPerpRatio'
  real, public      :: DPerpRatio = 0.01        ! Simple ratio of Dperp/Dpara
  logical, public :: DoTestDPerp = .false.

  ! Grid of the triangulated mesh for solving perp. term: nR * nTheta * nPhi
  integer, public :: nRPerp, nThetaPerp, nPhiPerp
  real            :: dThetaPerp, dPhiPerp       ! dTheta and dPhi
  real, allocatable:: dRPerpMesh_I(:), dRPerpFace_I(:) ! dR of cell center+face
  real            :: RMinPerp = 1.2, RMaxPerp = 240.0  ! RMin and RMax of Grid
  ! Line nodes below RMinGhostPerp (in Rs) are not changed by the perp.
  ! update; nodes from there up to RPerp_C(1) take the shell-1 values
  real, parameter :: RMinGhostPerp = 1.105
  real            :: dLogRFacePerp = 0.0        ! Geometric Sequence for RMesh
  character(len=15):: ScaleRPerp                ! Scale (Linear/Log) along R_
  integer, allocatable :: iRPerpStart_I(:), iRPerpEnd_I(:)
  real, public, allocatable:: RPerp_C(:), ThetaPerp_C(:), PhiPerp_C(:), &
       RPerp_F(:), ThetaPerp_F(:), PhiPerp_F(:), XyzPerp_CB(:,:,:,:) ! SI units

  ! For the FVM solver on the uniform grid: face areas and cell volumes
  real, allocatable:: dVolumeR_I(:), dRPerpFace2_I(:)   ! radial direction
  real, allocatable:: ThetaPerpSin_C(:), dCosTheta_I(:) ! theta direction
  real, allocatable:: &
       AreaR_IIF(:,:,:), AreaTheta_IFI(:,:,:), AreaPhi_FII(:,:,:)    ! faces
  real, public, allocatable :: Volume_CB(:,:,:)                      ! volume
  real, public, allocatable :: Dt_CB(:,:,:)

  ! TEST_PERPDIFF/pos prototype (positivity-preserving line coupling):
  ! a grid node with f at or below DistrTiny gets no relative loss rate
  real, parameter :: DistrTiny = tiny(1.0)

  ! Source-first coupling: SP_ModAdvance::advance uses it if UseDiffusion,
  ! UseDiffusionPerp and UsePerpSourceFirst are all true; with
  ! UsePerpSourceFirst = .false. it calls diffuseperp_distribution after
  ! the line loop, as before
  logical, public :: UsePerpSourceFirst = .true.
  ! True from a successful prepare_perp_source to clear_perp_source
  logical, public, protected :: IsPerpSourceReady = .false.
  ! Signed rate df/dt of Dperp (from the mu-averaged f, so the same for
  ! every mu) at the active nodes of the lines of this processor, packed:
  ! RatePerp_II(:,i) is at node iNodePerp_I(i) of line iLine for
  ! i = iPerpStart_B(iLine) to iPerpStart_B(iLine+1)-1. nVertexPerp_B is
  ! nVertex_B at prepare time (0 for a line not in use), nLinePerp is nLine
  real,    allocatable :: RatePerp_II(:,:)
  integer, allocatable :: iNodePerp_I(:), iPerpStart_B(:), nVertexPerp_B(:)
  integer :: nLinePerp = 0
contains
  !============================================================================
  subroutine read_param(NameCommand)
    use ModReadParam, ONLY: read_var
    character(len=*), intent(in) :: NameCommand ! From PARAM.in
    character(len=*), parameter:: NameSub = 'read_param'
    !--------------------------------------------------------------------------
    select case(NameCommand)
    case('#DIFFUSIONPERP')
       call read_var('UseDiffusionPerp', UseDiffusionPerp)
       ! Read in perpendicular diffusion information only when using it
       if(UseDiffusionPerp) then
          call read_var('TypeDPerp', TypeDPerp)
          select case(trim(TypeDPerp))
          case('UseDPerpRatio')
             ! Simply assume DPerp/DPara = DPerpRatio
             call read_var('DPerpRatio', DPerpRatio)
          case default
             call CON_stop(NameSub//": Unknown type of DPerp")
          end select

          ! Handle triangulated mesh in radial direction
          call read_var('nRPerp', nRPerp)
          call read_var('RMinPerp', RMinPerp)
          call read_var('RMaxPerp', RMaxPerp)
          if(nRPerp<=1 .or. RMinPerp<=0.0 .or. RMaxPerp<RMinPerp) RETURN
          if(nRPerp<nProc) then
             write(*,*) "nRPerp = ", nRPerp, "< nProc = ", nProc, &
                  "now set nRPerp = nProc = ", nProc
             ! Ensure every processor owns at least one radial shell
             nRPerp = nProc
          end if

          ! From RMinPerp to RMaxPerp: Distribution of multiple spheres
          call read_var('ScaleRPerp', ScaleRPerp)

          ! Handle lon-lat grid in the triangulated mesh
          call read_var('nThetaPerp', nThetaPerp)
          call read_var('nPhiPerp', nPhiPerp)
          if(nThetaPerp<=0 .or. nPhiPerp<=0) RETURN
          ! Theta: nThetaPerp, dThetaPerp and ThetaPerp_C
          if(mod(nThetaPerp, 2) > 0) then
             write(*,*) "nThetaPerp reads", nThetaPerp, "and becomes", &
                  nThetaPerp+1, "to avoid singularity when theta=0"
             nThetaPerp = nThetaPerp + 1
          end if

          ! Print out test information
          call read_var('DoTestDPerp', DoTestDPerp)
       end if
    case default
       call CON_stop('SP:'//NameSub//': unknown command '//NameCommand)
    end select
  end subroutine read_param
  !============================================================================
  subroutine init
    ! setup the uniform spheres and time stepping in perpendicular diffusion

    integer :: iProcChunk, iRPerpRemainder, iPE
    character(len=*), parameter:: NameSub = 'init'
    !--------------------------------------------------------------------------
    ! setup the mesh arrays for triangulation used in perpendicular diffusion
    ! Grid
    if(allocated(RPerp_C)) &
         deallocate(RPerp_C, RPerp_F, &
         dRPerpMesh_I, dRPerpFace_I, XyzPerp_CB)
    allocate(RPerp_C(nRPerp), RPerp_F(nRPerp+1), &
         dRPerpMesh_I(nRPerp-1), dRPerpFace_I(nRPerp), &
         XyzPerp_CB(X_:Z_, nPhiPerp, nThetaPerp, nRPerp))
    XyzPerp_CB = 0.0

    ! Faces and volume used in the FVM solver
    if(allocated(Volume_CB)) &
         deallocate(dVolumeR_I, dRPerpFace2_I, &
         ThetaPerpSin_C, dCosTheta_I, &
         AreaR_IIF, AreaTheta_IFI, AreaPhi_FII, Volume_CB)
    allocate(dVolumeR_I(nRPerp), dRPerpFace2_I(nRPerp), &
         ThetaPerpSin_C(nThetaPerp), dCosTheta_I(nThetaPerp), &
         AreaR_IIF(nPhiPerp, nThetaPerp, nRPerp+1), &
         AreaTheta_IFI(nPhiPerp, nThetaPerp+1, nRPerp), &
         AreaPhi_FII(nPhiPerp+1, nThetaPerp, nRPerp), &
         Volume_CB(nPhiPerp, nThetaPerp, nRPerp))

    ! DPerp coefficient
    if(allocated(DPerp_CB)) deallocate(DPerp_CB)
    allocate(DPerp_CB(nP, nVertexMax, nLine), stat=iError)
    DPerp_CB = 0.0

    ! Determine chunk size, start and end indices for each processor
    if(allocated(iRPerpStart_I)) deallocate(iRPerpStart_I)
    if(allocated(iRPerpEnd_I)) deallocate(iRPerpEnd_I)
    allocate(iRPerpStart_I(0:nProc-1), iRPerpEnd_I(0:nProc-1))
    iProcChunk = nRPerp/nProc             ! Base chunk size
    iRPerpRemainder = mod(nRPerp, nProc)  ! Leftover elements
    ! Loop over processors to compute start and end indices
    do iPE = 0, nProc-1
       if(iPE < iRPerpRemainder) then
          iRPerpStart_I(iPE) = iPE*(iProcChunk+1) + 1
          iRPerpEnd_I(iPE)   = iRPerpStart_I(iPE) + iProcChunk
       else
          iRPerpStart_I(iPE) = iPE*iProcChunk + iRPerpRemainder+1
          iRPerpEnd_I(iPE)   = iRPerpStart_I(iPE) + iProcChunk-1
       end if
    end do

    ! Initialize the uniform grid
    call init_uniform_grid
    ! Precompute the face area and volume of the uniform grid
    call calc_uniform_grid_area_volume

    ! Allocate Dt_CB
    if(IsSteadyState) allocate(Dt_CB(nP, nVertexMax, nLine), stat=iError)

  contains
    !==========================================================================
    subroutine init_uniform_grid
      ! Initialize the uniform grid

      use ModCoordTransform, ONLY: sph_to_xyz
      integer :: iRPerp, iThetaPerp, iPhiPerp ! loop variables
      !------------------------------------------------------------------------
      ! R: radial direction
      select case(trim(ScaleRPerp))
      case("Linear", "linear")
         ! Linear (i.e., Uniform) Grid
         dRPerpMesh_I = (RMaxPerp - RMinPerp)/real(nRPerp) ! Same=Const.
         dRPerpFace_I = dRPerpMesh_I(1) ! Same=Const.
         do iRPerp = 1, nRPerp
            RPerp_F(iRPerp) = RMinPerp + (real(iRPerp)-1.0)*dRPerpMesh_I(1)
         end do
         RPerp_F(nRPerp+1) = RMaxPerp
         RPerp_C = 0.5*(RPerp_F(1:nRPerp) + RPerp_F(2:nRPerp+1))
      case("Exp", "exp", "Exponential", "exponential")
         ! Exponential Grid
         dLogRFacePerp = log(RMaxPerp/RMinPerp)/real(nRPerp)
         do iRPerp = 1, nRPerp+1
            RPerp_F(iRPerp) = RMinPerp * exp((real(iRPerp)-1.0)*dLogRFacePerp)
         end do
         RPerp_C = 0.5*(RPerp_F(1:nRPerp) + RPerp_F(2:nRPerp+1))
         dRPerpFace_I = RPerp_F(2:nRPerp+1) - RPerp_F(1:nRPerp)
         dRPerpMesh_I = RPerp_C(2:nRPerp) - RPerp_C(1:nRPerp-1)
      case("HalfExp", "halfexp", "HalfLinear", "halflinear")
         ! Half Exponential + Half Linear Grid -- From Experience
         dLogRFacePerp = log(RMaxPerp/RMinPerp)/real(nRPerp)
         dRPerpMesh_I = (RMaxPerp - RMinPerp)/real(nRPerp) ! Same=Const.
         do iRPerp = 1, nRPerp+1
            RPerp_F(iRPerp) = &
                 0.5*RMinPerp * exp((real(iRPerp)-1.0)*dLogRFacePerp) + &
                 0.5*(RMinPerp + (real(iRPerp)-1.0)*dRPerpMesh_I(1))
         end do
         RPerp_C = 0.5*(RPerp_F(1:nRPerp) + RPerp_F(2:nRPerp+1))
         dRPerpFace_I = RPerp_F(2:nRPerp+1) - RPerp_F(1:nRPerp)
         dRPerpMesh_I = RPerp_C(2:nRPerp) - RPerp_C(1:nRPerp-1)
      case default
         call CON_stop(NameSub// &
              'Error in ScaleRPerp for Perpendicular Diffusion.')
      end select
      dRPerpMesh_I = dRPerpMesh_I*Io2Si_V(UnitX_)
      dRPerpFace_I = dRPerpFace_I*Io2Si_V(UnitX_)
      RPerp_C = RPerp_C*Io2Si_V(UnitX_)
      RPerp_F = RPerp_F*Io2Si_V(UnitX_)

      ! Theta: zenith/latitudinal direction
      dThetaPerp = cPi/real(nThetaPerp)
      if(allocated(ThetaPerp_C)) deallocate(ThetaPerp_C, ThetaPerp_F)
      allocate(ThetaPerp_C(nThetaPerp), ThetaPerp_F(nThetaPerp+1))
      do iThetaPerp = 1, nThetaPerp
         ThetaPerp_C(iThetaPerp) = (real(iThetaPerp)-0.5)*dThetaPerp
      end do
      ThetaPerp_F(2:nThetaPerp) = 0.5*(ThetaPerp_C(1:nThetaPerp-1) + &
           ThetaPerp_C(2:nThetaPerp))
      ThetaPerp_F(1) = ThetaPerp_C(1) - 0.5*dThetaPerp
      ThetaPerp_F(nThetaPerp+1) = ThetaPerp_C(nThetaPerp) + 0.5*dThetaPerp

      ! Phi: azimuthal/longitudinal direction
      dPhiPerp = cTwoPi/real(nPhiPerp)
      if(allocated(PhiPerp_C)) deallocate(PhiPerp_C, PhiPerp_F)
      allocate(PhiPerp_C(nPhiPerp), PhiPerp_F(nPhiPerp+1))
      do iPhiPerp = 1, nPhiPerp
         PhiPerp_C(iPhiPerp) = (real(iPhiPerp)-0.5)*dPhiPerp
      end do
      PhiPerp_F(2:nPhiPerp) = 0.5*(PhiPerp_C(1:nPhiPerp-1) + &
           PhiPerp_C(2:nPhiPerp))
      PhiPerp_F(1) = PhiPerp_C(1) - 0.5*dPhiPerp
      PhiPerp_F(nPhiPerp+1) = PhiPerp_C(nPhiPerp) + 0.5*dPhiPerp

      ! (R, Theta, Phi) => (X, Y, Z) + Parallelization
      do iRPerp = iRPerpStart_I(iProc), iRPerpEnd_I(iProc)
         do iThetaPerp = 1, nThetaPerp
            do iPhiPerp = 1, nPhiPerp
               call sph_to_xyz(RPerp_C(iRPerp), &
                    ThetaPerp_C(iThetaPerp), PhiPerp_C(iPhiPerp), &
                    XyzPerp_CB(:, iPhiPerp, iThetaPerp, iRPerp))
            end do
         end do
      end do
      if(nProc > 1) call MPI_ALLREDUCE(MPI_IN_PLACE, XyzPerp_CB, &
           3*nPhiPerp*nThetaPerp*nRPerp, MPI_REAL, MPI_SUM, iComm, iError)

    end subroutine init_uniform_grid
    !==========================================================================
    subroutine calc_uniform_grid_area_volume
      ! Pre-calculate the face areas and cell volumes

      integer :: i, j
      !------------------------------------------------------------------------
      ! Grids
      ! Radial: RPerp_C, RPerp_F, dRPerpMesh_I, dRPerpFace_I, dRPerpFace2_I
      dRPerpFace2_I = 0.5*(RPerp_F(2:nRPerp+1)**2 - RPerp_F(1:nRPerp)**2)
      ! Theta: ThetaPerp_C, ThetaPerp_F, dThetaPerp
      ThetaPerpSin_C = sin(ThetaPerp_C) ! needed also in FVM internal fluxes
      ! Phi: PhiPerp_C, PhiPerp_F, dPhiPerp -- Ready

      ! Precompute: Face area and cell volume
      dVolumeR_I = (RPerp_F(2:nRPerp+1)**3 - RPerp_F(1:nRPerp)**3)/3.0
      dCosTheta_I = cos(ThetaPerp_F(1:nThetaPerp)) - &
           cos(ThetaPerp_F(2:nThetaPerp+1))
      do i = 1, nRPerp+1
         do j = 1, nThetaPerp
            AreaR_IIF(:,j,i) = RPerp_F(i)**2*dCosTheta_I(j)*dPhiPerp
         end do
      end do
      do i = 1, nRPerp
         do j = 1, nThetaPerp
            Volume_CB(:,j,i) = dVolumeR_I(i)*dCosTheta_I(j)*dPhiPerp
            AreaTheta_IFI(:,j,i) = dRPerpFace2_I(i)* &
                 sin(ThetaPerp_F(j))*dPhiPerp
         end do
         AreaTheta_IFI(:,nThetaPerp+1,i) = dRPerpFace2_I(i)* &
              sin(ThetaPerp_F(nThetaPerp+1))*dPhiPerp
         AreaPhi_FII(:,:,i) = dRPerpFace2_I(i)*dThetaPerp
      end do

    end subroutine calc_uniform_grid_area_volume
    !==========================================================================
  end subroutine init
  !============================================================================
  subroutine diffuseperp_distribution_s(IsFirstCall, dtIn)
    logical, intent(in) :: IsFirstCall
    real, intent(in)    :: dtIn
    real :: dtFake_C(nP, nVertexMax, nLine)
    !--------------------------------------------------------------------------
    dtFake_C = dtIn
    call diffuseperp_distribution_c(IsFirstCall, dtFake_C)
  end subroutine diffuseperp_distribution_s
  !============================================================================
  subroutine diffuseperp_distribution_c(IsFirstCall, dtIn_CB)
    ! cross-field (perpendicular) diffusion related steps and manipulations

    use SP_ModTriangulate, ONLY: build_trmesh, interpolate_trmesh

    ! inputs
    logical, intent(in) :: IsFirstCall
    real, intent(in)    :: dtIn_CB(nP, nVertexMax, nLine)
    ! loop variables
    integer :: iRPerp, iThetaPerp, iPhiPerp, iPE
    ! mu-averaged VDF and the source term (4D)
    !--------------------------------------------------------------------------
    real, dimension(0:nP+1, nPhiPerp, nThetaPerp, nRPerp)&
         :: DistrPerp_4D, source_4D
    ! DPerp coefficients (4D)
    real :: DPerp_4D(nP, nPhiPerp, nThetaPerp, nRPerp)
    ! Positivity-preserving coupling: grid f before the sub-steps (Steps
    ! 5-7 split source_4D into gain and relative loss rates per unit of it)
    real :: DistrOld_4D(nP, nPhiPerp, nThetaPerp, nRPerp)
    character(len=*), parameter:: NameSub = 'diffuseperp_distribution_c'
    !--------------------------------------------------------------------------
    if(IsFirstCall) then
       ! In the 1st call of DPerp: we set up the skeleton, coefficient, and VDF
       DistrPerp_4D = 0.0; DPerp_4D = 0.0

       ! Step 1: field lines => intersection points on multiple uniform layers
       call interp_distr_intersect

       if(iProc == 0) then
          ! Step 2: Get DPerp at the cell center (uniform grid; ONLY 1st time)
          ! Now, iProc is for sub-slices/layers in the `DistrPerp_4D` array
          do iRPerp = 1, nRPerp
             ! intersection points => construct the triangulation skeleton
             ! (also fix DPerp at the polar nodes before interpolating it)
             call build_trmesh(iRPerp, IsIncludeDPerpIn=.true.)
             do iThetaPerp = 1, nThetaPerp
                do iPhiPerp = 1, nPhiPerp
                   ! Get DPerp coefficient at the cell center (uniform grid)
                   call interpolate_trmesh(XyzPerp_CB(:,             &
                        iPhiPerp,iThetaPerp,iRPerp)*Si2Io_V(UnitX_), &
                        iRIn = iRPerp, DPerp_I =                     &
                        DPerp_4D(:,iPhiPerp,iThetaPerp,iRPerp))
                end do
             end do
          end do
       end if
       ! Broadcast DPerp coefficient to all processes
       if(nProc > 1) then
          do iPE = 0, nProc-1
             call MPI_BCAST(DPerp_4D, nPhiPerp*nThetaPerp*nRPerp* &
                  nP, MPI_REAL, iPE, iComm, iError)
          end do
       end if
       ! Check the error message from after interpolate_trmesh
       if(iError /= 0) then
          write(*,*) 'iProc = ', iProc, NameSub//&
               ': interpolate_trmesh for DPerp_4D failed, DPerp stopped'
          RETURN
       end if

       ! Output test information
       if(DoTestDPerp) write(*,*) NameSub//'Finish FirstCall: '// &
            'Triangulation skeleton and DPerp Coef in the uniform grid'
    end if

    ! Step 3: Triangulation skeleton => Interpolate the VDF
    call interp_distr_uniform(DistrPerp_4D)

    ! Save the grid f before the sub-steps (the same on all processors)
    DistrOld_4D = DistrPerp_4D(1:nP,:,:,:)

    ! Step 4: Solve DPerp on the spherical mesh by FVM
    source_4D = 0.0
    ! Pass the shells of this processor only, so that the dummy shell
    ! range iRStart:iREnd refers to the same global shells
    call solver_fvm_diffuse3d(DPerp_4D,                 &
         iRPerpStart_I(iProc), iRPerpEnd_I(iProc),      &
         IsSteadyState, dtIn_CB(1,1,1),                 &
         DistrPerp_4D(:,:,:,iRPerpStart_I(iProc):iRPerpEnd_I(iProc)), &
         source_4D(:,:,:,iRPerpStart_I(iProc):iRPerpEnd_I(iProc)))
    ! Broadcast source_4D (uniform grid) to all processes
    if(nProc > 1) then
       do iPE = 0, nProc-1
          call MPI_BCAST(source_4D(:,:,:,               &
               iRPerpStart_I(iPE):iRPerpEnd_I(iPE)),    &
               (iRPerpEnd_I(iPE)-iRPerpStart_I(iPE)+1)* &
               (nP+2)*nPhiPerp*nThetaPerp, MPI_REAL, iPE, iComm, iError)
       end do
    end if
    ! Check the error message from after interpolate_trmesh
    if(iError /= 0) then
       write(*,*) 'iProc = ', iProc, NameSub//&
            ': interpolate_trmesh for source_4D failed, DPerp stopped'
       RETURN
    end if

    ! Steps 5-7: Additional source term (gain and relative loss rates),
    ! returned to the intersections and to the field-line nodes
    call apply_source_linenode(source_4D, DistrOld_4D, dtIn_CB)

  end subroutine diffuseperp_distribution_c
  !============================================================================
  subroutine interp_distr_intersect
    ! Step 1: field lines => intersection points on multiple uniform layers.
    ! Each processor does its own lines: intersect_surf finds the point
    ! where a line crosses the sphere r = RPerp_C(iRPerp) and interpolates
    ! f and Dperp there (linear in r between the 2 nodes around it); rank 0
    ! gets the sum, and the points of all lines (XyzOrig_DII) are
    ! broadcast to all processors. Uses Distribution_CB and DPerp_CB.

    use SP_ModTriangulate, ONLY: reset_intersect_surf, intersect_surf, &
         nTriMesh_I, XyzOrig_DII

    ! loop variables
    integer :: iRPerp, iPE
    !--------------------------------------------------------------------------
    ! here, iProc is for field lines, not for sub-slices/layers.
    ! In fact, this step of getting the intersection points is needed ONLY
    ! the 1st time, since MHData would be changed every coupling interval.
    call reset_intersect_surf(nRPerp)
    do iRPerp = 1, nRPerp
       call intersect_surf(RPerp_C(iRPerp)*Si2Io_V(UnitX_), &
            0, iRPerp, IsIncludeDPerpIn=.true.)
    end do
    if(nProc > 1) then
       do iPE = 0, nProc-1
          call MPI_BCAST(nTriMesh_I, nRPerp, &
               MPI_INTEGER, iPE, iComm, iError)
       end do
       ! Intersection points of all lines are complete only on the
       ! root (0) of intersect_surf; interp_source_intersect needs
       ! them on every processor
       call MPI_BCAST(XyzOrig_DII, size(XyzOrig_DII), &
            MPI_REAL, 0, iComm, iError)
    end if

  end subroutine interp_distr_intersect
  !============================================================================
  subroutine interp_distr_uniform(DistrPerp_4D)
    ! Step 3: Triangulation skeleton => Interpolate the VDF.
    ! On rank 0, for each shell: triangulate the intersection points of
    ! Step 1 (interp_distr_intersect) and interpolate f to each cell center
    ! XyzPerp_CB from the 3 corners of its triangle, then average over mu;
    ! broadcast the result to all processors.

    use SP_ModTriangulate, ONLY: build_trmesh, interpolate_trmesh

    ! mu-averaged VDF at the cell centers of the uniform grid (all shells)
    real, intent(out) :: DistrPerp_4D(0:nP+1, nPhiPerp, nThetaPerp, nRPerp)
    ! loop variables
    integer :: iRPerp, iThetaPerp, iPhiPerp, iPE
    ! VDF interpolated to a grid cell for every mu (before the mu-average)
    real :: DistrMu_II(0:nP+1, nMu)
    !--------------------------------------------------------------------------
    if(iProc == 0) then
       do iRPerp = 1, nRPerp
          call build_trmesh(iRPerp)
          do iThetaPerp = 1, nThetaPerp
             do iPhiPerp = 1, nPhiPerp
                ! Get VDF at the cell center in the uniform grid
                call interpolate_trmesh(XyzPerp_CB(:,             &
                     iPhiPerp,iThetaPerp,iRPerp)*Si2Io_V(UnitX_), &
                     iRIn = iRPerp, DistrInterp_II = DistrMu_II)
                ! mu-average of f: the mu grid is uniform (DeltaMu), so
                ! all weights are equal; f itself for nMu = 1 (bitwise)
                if(nMu == 1) then
                   DistrPerp_4D(:,iPhiPerp,iThetaPerp,iRPerp) = &
                        DistrMu_II(:,1)
                else
                   DistrPerp_4D(:,iPhiPerp,iThetaPerp,iRPerp) = &
                        sum(DistrMu_II, DIM=2)/real(nMu)
                end if
             end do
          end do
       end do
    end if
    ! Broadcast the mu-averaged VDF on the mesh to all processes
    if(nProc > 1) then
       do iPE = 0, nProc-1
          call MPI_BCAST(DistrPerp_4D, nPhiPerp*nThetaPerp*nRPerp* &
               (nP+2), MPI_REAL, iPE, iComm, iError)
       end do
    end if

  end subroutine interp_distr_uniform
  !============================================================================
  subroutine solver_fvm_diffuse3d(DPerp_4D, iRStart, iREnd, &
       IsSteadyStateIn, dtIn, DistrPerp_4D, source_4D)
    ! FVM solver for pure 3d diffusion equation: df/dt = div (DPerp grad_f)

    integer, intent(in) :: iRStart, iREnd
    logical, intent(in) :: IsSteadyStateIn
    real,    intent(in) :: dtIn
    real,    intent(in) :: DPerp_4D(1:nP,nPhiPerp,nThetaPerp,nRPerp)
    real, intent(inout) :: DistrPerp_4D(0:nP+1, &
         nPhiPerp, nThetaPerp, iRStart:iREnd)
    real, intent(out):: source_4D(0:nP+1,nPhiPerp,nThetaPerp,iRStart:iREnd)

    ! Proc index used for exchanging ghost VDF
    integer :: iProcPrev, iProcNext
    ! loop variables
    integer :: i, j, k, iStep
    ! time step and iterations
    real :: dt
    real :: dtLocal_III(nPhiPerp,nThetaPerp,nRPerp)
    integer :: nStep
    ! smallest radial spacing in the radial stencil of a cell
    real :: dRMin
    ! largest Dperp in a cell; largest sum of the FVM face coefficients of
    ! a cell (the update keeps f >= 0 if dt*LambdaMax <= 1); smallest grid
    ! f over all sub-steps (diagnostic)
    real :: DPerpMax, LambdaMax, DistrMinGrid

    ! ghost VDF when sendrecv across prev-current-next processors
    real :: DistrPrevProc_G(0:nP+1, nPhiPerp, nThetaPerp), &
         DistrNextProc_G(0:nP+1, nPhiPerp, nThetaPerp)
    real :: sourceIncrement_4D(nP,nPhiPerp,nThetaPerp,iRStart:iREnd)
    character(len=*), parameter:: NameSub = 'solver_fvm_diffuse3d'
    !--------------------------------------------------------------------------
    iProcPrev = iProc - 1
    iProcNext = iProc + 1
    source_4D = 0.0

    if(IsSteadyStateIn) then
       ! Steady-state mode: Only 1 step, no use of dt indeed
       nStep = 1
       dt = 0.0
    else
       ! Time-accurate mode: Use exact dt; otherwise, no time marching
       ! Stability check: Determine maximal allowed global time step:
       ! dt <= 0.5*min_{i,j,k} [D_{ijk} * (
       !       1/DeltaR_i**2 + 1/(R_i*Delta(theta_j))**2 +
       !       1/(R_i*sin(theta_j)*Delta(phi_k))**2 )]^{-1}
       dtLocal_III = 0.0
       do i = 1, nRPerp
          ! DeltaR_i: smallest of the cell width and the centre-to-centre
          ! spacings of the inner radial faces of cell i (as used in
          ! calc_fvm_netflux); it equals dRPerpFace_I(i) on Linear grid
          dRMin = dRPerpFace_I(i)
          if(i > 1) dRMin = min(dRMin, dRPerpMesh_I(i-1))
          if(i < nRPerp) dRMin = min(dRMin, dRPerpMesh_I(i))
          do j = 1, nThetaPerp
             do k = 1, nPhiPerp
                ! A cell with no Dperp > 0 does not limit dt (no division
                ! by Dperp = 0, e.g. for DPerpRatio = 0)
                DPerpMax = maxval(DPerp_4D(:,k,j,i))
                if(DPerpMax > 0.0) dtLocal_III(k,j,i) = 0.5/(1.0/dRMin**2 + &
                     1.0/(RPerp_C(i)*dThetaPerp)**2 + &
                     1.0/(RPerp_C(i)*ThetaPerpSin_C(j)*dPhiPerp)**2)/DPerpMax
             end do
          end do
       end do
       if(any(dtLocal_III > 0.0) .and. dtIn > 0.0) then
          dt = minval(dtLocal_III, mask=(dtLocal_III>0))
          nStep = int(dtIn/dt) + 1
       else
          ! Dperp = 0 everywhere, or dtIn <= 0: one sub-step, which does
          ! not change DistrPerp_4D (never nStep = 0, so no 0/0 below)
          nStep = 1
       end if
       dt = dtIn/real(nStep)

       ! Positivity check of the explicit update (all processors compute
       ! the same LambdaMax from the full DPerp_4D)
       call calc_lambda_max
       if(DoTestDPerp .and. iProc == 0) write(*,*) 'DPerp pos: LambdaMax=', &
            LambdaMax, ' dt*LambdaMax (stability dt)=', dt*LambdaMax
       ! The stability dt above can exceed 1/LambdaMax slightly on the
       ! spherical grid; if so, use the fewest extra sub-steps that give
       ! dt*LambdaMax < 1 (no change if the bound already holds)
       if(dtIn*LambdaMax >= real(nStep)) then
          nStep = int(dtIn*LambdaMax) + 1
          dt = dtIn/real(nStep)
       end if

       ! Output test information
       if(DoTestDPerp) &
            write(*,*) 'DPerp: Stable (Used) dt=', dt, 'with nStep=', nStep
    end if
    ! Smallest grid f before and during the sub-steps (diagnostic)
    DistrMinGrid = minval(DistrPerp_4D(1:nP,:,:,:))

    ! Time stepping: Diffusion in 3D by FVM
    DIFFUSE3D:do iStep = 1, nStep
       ! Exchange ghostVDF: iProcPrev |<=| (Start) iProc (End) |=>| iProcNext
       call exchange_ghostVDF
       ! Compute internal fluxes of the FVM solver = source term of df/dt
       call calc_fvm_netflux
       ! Update source_4D (= df/dt) and DistrPerp_4D
       source_4D(1:nP,:,:,:) = source_4D(1:nP,:,:,:) + sourceIncrement_4D
       DistrPerp_4D(1:nP,:,:,:) = DistrPerp_4D(1:nP,:,:,:) + &
            sourceIncrement_4D*dt   ! f^{n+1} = f^{n} + (df/dt)*delta_t
       DistrMinGrid = min(DistrMinGrid, minval(DistrPerp_4D(1:nP,:,:,:)))
    end do DIFFUSE3D
    ! Average df/dt over the nStep sub-steps, so that source_4D*dtIn
    ! equals the change of DistrPerp_4D over the full time step dtIn
    source_4D(1:nP,:,:,:) = source_4D(1:nP,:,:,:)/real(nStep)

    ! Report the smallest grid f over all shells and sub-steps
    if(DoTestDPerp) then
       if(nProc > 1) call MPI_ALLREDUCE(MPI_IN_PLACE, DistrMinGrid, 1, &
            MPI_REAL, MPI_MIN, iComm, iError)
       if(iProc == 0) write(*,*) &
            'DPerp pos: grid min f over all sub-steps=', DistrMinGrid
    end if

  contains
    !==========================================================================
    subroutine calc_lambda_max
      ! LambdaMax = max over cells and p of the sum, over the faces
      ! with a nonzero gradient, of DPerp_face*Area_face/(dX_face*Volume),
      ! exactly as used in calc_fvm_netflux. The update
      ! f_c + dt*sum_f c_f*(f_nb - f_c) = (1 - dt*Lambda_c)*f_c + dt*sum ...
      ! keeps f >= 0 if dt*LambdaMax <= 1 (all c_f >= 0 since Dperp >= 0).
      ! Zero-gradient faces (radial ends, theta=0 and pi) are skipped.

      integer :: kP, kM
      real    :: Lambda_I(nP)
      !------------------------------------------------------------------------
      LambdaMax = 0.0
      do i = 1, nRPerp
         do j = 1, nThetaPerp
            do k = 1, nPhiPerp
               Lambda_I = 0.0
               ! Radial faces (i, i+1) and (i-1, i)
               if(i < nRPerp) Lambda_I = Lambda_I + &
                    0.5*(DPerp_4D(:,k,j,i) + DPerp_4D(:,k,j,i+1)) &
                    /dRPerpMesh_I(i)*AreaR_IIF(k,j,i+1)
               if(i > 1) Lambda_I = Lambda_I + &
                    0.5*(DPerp_4D(:,k,j,i) + DPerp_4D(:,k,j,i-1)) &
                    /dRPerpMesh_I(i-1)*AreaR_IIF(k,j,i)
               ! Theta faces (j, j+1) and (j-1, j)
               if(j < nThetaPerp) Lambda_I = Lambda_I + &
                    0.5*(DPerp_4D(:,k,j,i) + DPerp_4D(:,k,j+1,i)) &
                    /(RPerp_C(i)*dThetaPerp)*AreaTheta_IFI(k,j+1,i)
               if(j > 1) Lambda_I = Lambda_I + &
                    0.5*(DPerp_4D(:,k,j-1,i) + DPerp_4D(:,k,j,i)) &
                    /(RPerp_C(i)*dThetaPerp)*AreaTheta_IFI(k,j,i)
               ! Phi faces (periodic)
               kP = mod(k,nPhiPerp)+1
               kM = mod(k-2+nPhiPerp,nPhiPerp)+1
               Lambda_I = Lambda_I + &
                    (0.5*(DPerp_4D(:,k,j,i) + DPerp_4D(:,kP,j,i)) &
                    *AreaPhi_FII(kP,j,i) &
                    + 0.5*(DPerp_4D(:,kM,j,i) + DPerp_4D(:,k,j,i)) &
                    *AreaPhi_FII(kM,j,i)) &
                    /(RPerp_C(i)*ThetaPerpSin_C(j)*dPhiPerp)
               LambdaMax = max(LambdaMax, maxval(Lambda_I)/Volume_CB(k,j,i))
            end do
         end do
      end do
    end subroutine calc_lambda_max
    !==========================================================================
    subroutine exchange_ghostVDF
      ! Exchange ghostVDF: iProcPrev |<=| (Start) iProc (End) |=>| iProcNext
      !------------------------------------------------------------------------
      ! Exchange VDF at ghost cells 1: iProc End |=>| iProcNext Start
      if(iProcNext < nProc) then
         call MPI_SENDRECV(DistrPerp_4D(:,:,:,iREnd), &
              (nP+2)*nPhiPerp*nThetaPerp, &
              MPI_REAL, iProcNext, 0, &
              DistrNextProc_G, (nP+2)*nPhiPerp*nThetaPerp, &
              MPI_REAL, iProcNext, 1, &
              iComm, MPI_STATUS_IGNORE, iError)
      else
         ! zero-gradient (Neumann BC) at outer boundary
         DistrNextProc_G = DistrPerp_4D(:,:,:,iREnd)
      end if

      ! Exchange VDF at ghost cells 2: iProcPrev End |<=| iProc Start
      if(iProcPrev >= 0) then
         call MPI_SENDRECV(DistrPerp_4D(:,:,:,iRStart), &
              (nP+2)*nPhiPerp*nThetaPerp, &
              MPI_REAL, iProcPrev, 1, &
              DistrPrevProc_G, (nP+2)*nPhiPerp*nThetaPerp, &
              MPI_REAL, iProcPrev, 0, &
              iComm, MPI_STATUS_IGNORE, iError)
      else
         ! zero-gradient (Neumann BC) at inner boundary
         DistrPrevProc_G = DistrPerp_4D(:,:,:,iRStart)
      end if

    end subroutine exchange_ghostVDF
    !==========================================================================
    subroutine calc_fvm_netflux
      ! calculate internal net fluxes in the FVM solver

      integer :: jPlus, jMinus, kPlus, kMinus
      real    :: VolumeInv
      ! radial distance used in gradF at face(i, ip) and face(im, i)
      real    :: dRPlus, dRMinus
      real, dimension(1:nP) :: DPerpPlus_I, DPerpMinus_I
      real, dimension(0:nP+1) :: DistrPlus_I, DistrMinus_I
      !------------------------------------------------------------------------
      sourceIncrement_4D = 0.0
      do i = iRStart, iREnd
         do j = 1, nThetaPerp
            ! Ready for Theta fluxes
            jPlus = min(j+1, nThetaPerp) ! j or nThetaPerp
            jMinus = max(j-1, 1) ! j or 1

            do k = 1, nPhiPerp
               VolumeInv = 1.0/Volume_CB(k,j,i)

               ! Part 1 -- Face_r: Radial fluxes
               ! VDF at i+1 (ip)
               if(i < iREnd) then
                  DistrPlus_I = DistrPerp_4D(:,k,j,i+1)
               else
                  DistrPlus_I = DistrNextProc_G(:,k,j)
               end if
               ! VDF at i-1 (im)
               if(i > iRStart) then
                  DistrMinus_I = DistrPerp_4D(:,k,j,i-1)
               else
                  DistrMinus_I = DistrPrevProc_G(:,k,j)
               end if
               ! DPerp coefficient at face(i, i+1)
               ! gradF at an inner face uses the centre-to-centre spacing
               ! (conservative flux); at the outer boundary face the
               ! gradient is zero (Neumann BC), so keep the cell width
               if(i < nRPerp) then
                  DPerpPlus_I = 0.5*(Dperp_4D(:,k,j,i) &
                       + Dperp_4D(:,k,j,i+1))
                  dRPlus = dRPerpMesh_I(i)
               else
                  DPerpPlus_I = Dperp_4D(:,k,j,i) + &
                       0.5*(Dperp_4D(:,k,j,i) - Dperp_4D(:,k,j,i-1))
                  dRPlus = dRPerpFace_I(i)
               end if
               ! DPerp coefficient at face(i-1, i)
               ! (same spacing choice; zero gradient at the inner boundary)
               if(i > 1) then
                  DPerpMinus_I = 0.5*(Dperp_4D(:,k,j,i) &
                       + Dperp_4D(:,k,j,i-1))
                  dRMinus = dRPerpMesh_I(i-1)
               else
                  DPerpMinus_I = Dperp_4D(:,k,j,i) - &
                       0.5*(Dperp_4D(:,k,j,i+1) - Dperp_4D(:,k,j,i))
                  dRMinus = dRPerpFace_I(i)
               end if
               ! FVM net flux: sourceIncrement_4D += (flux_ip - flux_im)
               sourceIncrement_4D(:,k,j,i) = sourceIncrement_4D(:,k,j,i)+ &
                    DPerpPlus_I &         ! + DPerp at face(i, ip)
                    *(DistrPlus_I(1:nP) - DistrPerp_4D(1:nP,k,j,i))&
                    /dRPlus &             ! * gradF at face(i, ip)
                    *AreaR_IIF(k,j,i+1) & ! * area of face(i, ip)
                    *VolumeInv            ! / volume of (k, j, i)
               sourceIncrement_4D(:,k,j,i) = sourceIncrement_4D(:,k,j,i)- &
                    DPerpMinus_I &        ! - DPerp at face(im, i)
                    *(DistrPerp_4D(1:nP,k,j,i) - DistrMinus_I(1:nP))&
                    /dRMinus &            ! * gradF at face(im, i)
                    *AreaR_IIF(k,j,i) &   ! * area of face(im, i)
                    *VolumeInv            ! / volume of (k, j, i)

               ! Part 2 -- Face_theta: Theta fluxes
               ! DPerp coefficient at face(j, j+1)
               if(j < nThetaPerp) then
                  DPerpPlus_I = 0.5*(Dperp_4D(:,k,j,i) &
                       + Dperp_4D(:,k,j+1,i))
               else
                  DPerpPlus_I = Dperp_4D(:,k,j,i) + &
                       0.5*(Dperp_4D(:,k,j,i) - Dperp_4D(:,k,j-1,i))
               end if
               ! DPerp coefficient at face(j-1, j)
               if(j > 1) then
                  DPerpMinus_I = 0.5*(Dperp_4D(:,k,j-1,i) &
                       + Dperp_4D(:,k,j,i))
               else
                  DPerpMinus_I = Dperp_4D(:,k,j,i) - &
                       0.5*(Dperp_4D(:,k,j+1,i) - Dperp_4D(:,k,j,i))
               end if
               ! FVM net flux: sourceIncrement_4D += (flux_jp - flux_jm)
               sourceIncrement_4D(:,k,j,i) = sourceIncrement_4D(:,k,j,i)+ &
                    DPerpPlus_I &               ! + DPerp at face(j, jp)
                    *(DistrPerp_4D(1:nP,k,jPlus,i)&
                    -DistrPerp_4D(1:nP,k,j,i))&
                    /(RPerp_C(i)*dThetaPerp) &  ! * gradF at face(j, jp)
                    *AreaTheta_IFI(k,j+1,i) &   ! * area of face(j, jp)
                    *VolumeInv                  ! / volume of (k, j, i)
               sourceIncrement_4D(:,k,j,i) = sourceIncrement_4D(:,k,j,i)- &
                    DPerpMinus_I &              ! - DPerp at face(jm, j)
                    *(DistrPerp_4D(1:nP,k,j,i)&
                    -DistrPerp_4D(1:nP,k,jMinus,i))&
                    /(RPerp_C(i)*dThetaPerp) &  ! * gradF at face(jm, j)
                    *AreaTheta_IFI(k,j,i) &     ! * area of face(jm, j)
                    *VolumeInv                  ! / volume of (k, j, i)

               ! Part 3 -- Face_phi: Phi fluxes
               kPlus = mod(k,nPhiPerp)+1              ! next index with wrap
               kMinus = mod(k-2+nPhiPerp,nPhiPerp)+1  ! prev index with wrap
               ! DPerp coefficient at face(k, k+1)
               DPerpPlus_I = 0.5*(Dperp_4D(:,k,j,i) &
                    + Dperp_4D(:,kPlus,j,i))
               ! DPerp coefficient at face(k-1, k)
               DPerpMinus_I = 0.5*(Dperp_4D(:,kMinus,j,i) &
                    + Dperp_4D(:,k,j,i))
               ! FVM net flux: sourceIncrement_4D += (flux_kp - flux_km)
               sourceIncrement_4D(:,k,j,i) = sourceIncrement_4D(:,k,j,i)+ &
                    DPerpPlus_I &               ! + DPerp at face(k, kp)
                    *(DistrPerp_4D(1:nP,kPlus,j,i)& ! * gradF at face(k, kp)
                    -DistrPerp_4D(1:nP,k,j,i))&
                    /(RPerp_C(i)*ThetaPerpSin_C(j)*dPhiPerp) &
                    *AreaPhi_FII(kPlus,j,i) &   ! * area of face(k, kp)
                    *VolumeInv                  ! / volume of (k, j, i)
               sourceIncrement_4D(:,k,j,i) = sourceIncrement_4D(:,k,j,i)- &
                    DPerpMinus_I &              ! - DPerp at face(km, k)
                    *(DistrPerp_4D(1:nP,k,j,i)& ! * gradF at face(km, k)
                    -DistrPerp_4D(1:nP,kMinus,j,i))&
                    /(RPerp_C(i)*ThetaPerpSin_C(j)*dPhiPerp) &
                    *AreaPhi_FII(kMinus,j,i) &  ! * area of face(km, k)
                    *VolumeInv                  ! / volume of (k, j, i)
            end do
         end do
      end do

    end subroutine calc_fvm_netflux
    !==========================================================================
  end subroutine solver_fvm_diffuse3d
  !============================================================================
  subroutine apply_source_linenode(source_4D, DistrOld_4D, dtIn_CB)
    ! Steps 5-7: split the change of the mu-averaged f on the uniform grid,
    ! source_4D = df/dt averaged over the time step, into gain and relative
    ! loss rates (Step 5), return them to the intersections (Step 6) and to
    ! the field-line nodes and apply them there (Step 7). source_4D and
    ! DistrOld_4D (the grid f before the change) cover all shells and are
    ! the same on all processors.

    real, intent(in) :: source_4D(0:nP+1, nPhiPerp, nThetaPerp, nRPerp)
    real, intent(in) :: DistrOld_4D(nP, nPhiPerp, nThetaPerp, nRPerp)
    real, intent(in) :: dtIn_CB(nP, nVertexMax, nLine)
    ! Positivity-preserving coupling: the split of the averaged df/dt
    ! (source_4D) into an absolute gain rate Gain >= 0 and a relative loss
    ! rate LossRel <= 0 (per unit f), on the uniform grid (4D) and at the
    ! line-shell intersections (IV)
    real, dimension(nP, nPhiPerp, nThetaPerp, nRPerp) :: Gain_4D, LossRel_4D
    real, dimension(nP, nLineAll, nRPerp) :: Gain_IV, LossRel_IV
    !--------------------------------------------------------------------------
    ! Step 5: Additional source term. Split df/dt from the mesh solve into
    ! absolute gain and relative loss rates at each cell. Each processor
    ! holds the full source_4D and DistrOld_4D, so the split is identical.
    Gain_4D = max(source_4D(1:nP,:,:,:), 0.0)
    where(DistrOld_4D > DistrTiny)
       LossRel_4D = min(source_4D(1:nP,:,:,:), 0.0)/DistrOld_4D
    elsewhere
       LossRel_4D = 0.0
    end where
    ! Time-accurate: a node cannot lose more than it had, dt*LossRel >= -1
    ! (interp_source_linenode also clips 1 + dt*LossRel at 0 on every node)
    if(.not.IsSteadyState .and. dtIn_CB(1,1,1) > 0.0) &
         LossRel_4D = max(LossRel_4D, -1.0/dtIn_CB(1,1,1))

    ! Step 6: Return the rates from the mesh to the intersections
    ! (pass the shells of this processor, matching the dummy shell range)
    call interp_source_intersect(                                     &
         Gain_4D(:,:,:,iRPerpStart_I(iProc):iRPerpEnd_I(iProc)),      &
         LossRel_4D(:,:,:,iRPerpStart_I(iProc):iRPerpEnd_I(iProc)),   &
         Gain_IV, LossRel_IV)
    ! Step 7: Return the rates to the field-line nodes and apply them
    call interp_source_linenode(Gain_IV, LossRel_IV, dtIn_CB)

  end subroutine apply_source_linenode
  !============================================================================
  subroutine interp_source_intersect(Gain_4D, LossRel_4D, Gain_IV, LossRel_IV)
    ! Interpolate the gain and relative loss rates from the uniform grid to
    ! all intersection points of the lines and multiple slices, bilinearly
    ! in (lon, colat) with convex weights: each in [0,1], summing to 1

    use ModCoordTransform, ONLY: xyz_to_rlonlat
    use SP_ModTriangulate, ONLY: XyzOrig_DII
    real, intent(in), dimension(nP, nPhiPerp, nThetaPerp, &
         iRPerpStart_I(iProc):iRPerpEnd_I(iProc)) :: Gain_4D, LossRel_4D
    real, intent(out), dimension(nP, nLineAll, nRPerp) :: &
         Gain_IV, LossRel_IV
    integer :: iRPerp, iLine, iPE, nSize
    integer :: iLon1, iLon2, iColat1, iColat2
    real    :: XyzPoint_D(X_:Z_), rPoint, lonPoint, latPoint, colatPoint
    real    :: lonFrac, colatFrac, Weight_I(4)
    character(len=*), parameter:: NameSub = 'interp_source_intersect'
    !--------------------------------------------------------------------------
    do iRPerp = iRPerpStart_I(iProc), iRPerpEnd_I(iProc)
       do iLine = 1, nLineAll
          ! Extract the intersection point coordinates
          XyzPoint_D = XyzOrig_DII(:, iLine, iRPerp)
          if(sum(XyzPoint_D**2) > cTiny) then
             ! CoordTransform: XyzPoint_D => (rPoint, lonPoint, latPoint)
             call xyz_to_rlonlat(XyzPoint_D, rPoint, lonPoint, latPoint)
             colatPoint = 0.5*cPi - latPoint

             ! Longitude (periodic; cell centres PhiPerp_C): measure from
             ! PhiPerp_C(1) with modulo, so that a point at
             ! lon < PhiPerp_C(1) lies between nPhiPerp and 1 (lon seam)
             lonFrac = modulo(lonPoint - PhiPerp_C(1), cTwoPi)/dPhiPerp
             iLon1 = min(max(floor(lonFrac), 0), nPhiPerp-1)
             lonFrac = min(max(lonFrac - real(iLon1), 0.0), 1.0)
             iLon1 = iLon1 + 1
             iLon2 = mod(iLon1, nPhiPerp) + 1

             ! Colatitude (not periodic): in the polar caps outside
             ! ThetaPerp_C(1) ... ThetaPerp_C(nThetaPerp) the fraction is
             ! clamped to [0,1], i.e. the nearest ring is used
             colatFrac = (colatPoint - ThetaPerp_C(1))/dThetaPerp
             iColat1 = min(max(floor(colatFrac), 0), nThetaPerp-2)
             colatFrac = min(max(colatFrac - real(iColat1), 0.0), 1.0)
             iColat1 = iColat1 + 1
             iColat2 = iColat1 + 1

             ! Convex bilinear weights on the uniform LON-COLAT grid
             Weight_I = [(1.0-lonFrac)*(1.0-colatFrac), &
                  (1.0-lonFrac)*colatFrac, lonFrac*(1.0-colatFrac), &
                  lonFrac*colatFrac]
             Gain_IV(:,iLine,iRPerp) = &
                  Weight_I(1)*Gain_4D(:,iLon1,iColat1,iRPerp) + &
                  Weight_I(2)*Gain_4D(:,iLon1,iColat2,iRPerp) + &
                  Weight_I(3)*Gain_4D(:,iLon2,iColat1,iRPerp) + &
                  Weight_I(4)*Gain_4D(:,iLon2,iColat2,iRPerp)
             LossRel_IV(:,iLine,iRPerp) = &
                  Weight_I(1)*LossRel_4D(:,iLon1,iColat1,iRPerp) + &
                  Weight_I(2)*LossRel_4D(:,iLon1,iColat2,iRPerp) + &
                  Weight_I(3)*LossRel_4D(:,iLon2,iColat1,iRPerp) + &
                  Weight_I(4)*LossRel_4D(:,iLon2,iColat2,iRPerp)
          else
             Gain_IV(:,iLine,iRPerp) = 0.0
             LossRel_IV(:,iLine,iRPerp) = 0.0
          end if
       end do
    end do

    ! Broadcast Gain_IV and LossRel_IV (line intersections) to all processes
    if(nProc > 1) then
       do iPE = 0, nProc-1
          nSize = (iRPerpEnd_I(iPE)-iRPerpStart_I(iPE)+1)*nP*nLineAll
          call MPI_BCAST(Gain_IV(:,:,                   &
               iRPerpStart_I(iPE):iRPerpEnd_I(iPE)),    &
               nSize, MPI_REAL, iPE, iComm, iError)
          call MPI_BCAST(LossRel_IV(:,:,                &
               iRPerpStart_I(iPE):iRPerpEnd_I(iPE)),    &
               nSize, MPI_REAL, iPE, iComm, iError)
       end do
    end if
    ! Check the error message from after interpolate_trmesh
    if(iError /= 0) then
       write(*,*) 'iProc = ', iProc, NameSub//&
            ': interpolate_trmesh for source_IV failed, DPerp stopped'
       RETURN
    end if
  end subroutine interp_source_intersect
  !============================================================================
  subroutine interp_source_linenode(Gain_IV, LossRel_IV, dtIn_CB)
    ! Interpolate the gain and relative loss rates from the intersection
    ! points of the lines and multiple slices to the original points along
    ! the field line (convex radial weights), and update the VDF there as
    !    f = f*max(0, 1 + dt*LossRel) + dt*Gain
    ! which keeps f >= 0 for any Dperp, and leaves f unchanged for Dperp=0

    use SP_ModGrid, ONLY: Used_B, nVertex_B, iLineAll0
    real, intent(in), dimension(nP, nLineAll, nRPerp) :: &
         Gain_IV, LossRel_IV
    real, intent(in):: dtIn_CB(nP, nVertexMax, nLine)
    integer :: iLine, iX, iPoint, iLineAll, iMu
    real :: rNode, r1, r2, Weight
    real :: Gain_I(nP), LossRel_I(nP)
    ! Diagnostics: smallest f right after the update (before check_dist_neg
    ! drops a line); number of f < 0 values, flagged lines, unused lines
    real :: DistrMin
    integer :: nCount_I(3)
    character(len=*), parameter:: NameSub = 'interp_source_linenode'
    !--------------------------------------------------------------------------
    DistrMin = huge(1.0); nCount_I = 0
    ! Loop over all field lines on this processor
    LINE:do iLine = 1, nLine
       if(.not.Used_B(iLine)) CYCLE LINE
       iLineAll = iLine + iLineAll0
       ! Loop over all nodes along the valid field line
       do iX = 1, nVertex_B(iLine)
          ! Extract the radial coordinate of the current node
          rNode = State_VIB(R_, iX, iLine)*Io2Si_V(UnitX_)

          ! Nodes above the last shell centre are not changed
          if(rNode > RPerp_C(nRPerp)) CYCLE
          ! Nodes below RMinGhostPerp (inner boundary) are not changed either
          if(rNode < RMinGhostPerp*Io2Si_V(UnitX_)) CYCLE

          if(rNode <= RPerp_C(1)) then
             ! rNode is at or below the first shell centre: use shell 1
             Gain_I    = Gain_IV(:, iLineAll, 1)
             LossRel_I = LossRel_IV(:, iLineAll, 1)
          else
             ! RPerp_C(iPoint) < rNode <= RPerp_C(iPoint+1); this also
             ! covers rNode = RPerp_C(nRPerp), which used to get shell 1
             iPoint = count(RPerp_C(1:nRPerp) < rNode)
             r1 = RPerp_C(iPoint)
             r2 = RPerp_C(iPoint+1)
             ! Linear interpolation between r1 and r2, weight in [0,1]
             Weight = min(max((rNode - r1)/(r2 - r1), 0.0), 1.0)
             Gain_I = (1.0 - Weight)*Gain_IV(:, iLineAll, iPoint) &
                  + Weight*Gain_IV(:, iLineAll, iPoint+1)
             LossRel_I = (1.0 - Weight)*LossRel_IV(:, iLineAll, iPoint) &
                  + Weight*LossRel_IV(:, iLineAll, iPoint+1)
          end if
          ! Positivity-preserving update: relative loss, then absolute gain,
          ! with the same Gain_I and LossRel_I (from the mu-averaged f) for
          ! every mu; it keeps f >= 0 and, while 1 + dt*LossRel_I >= 0,
          ! changes the mu-average of f by dt*(Gain_I + LossRel_I*fAvg).
          ! Alternative (same mu-averaged change), same term for every mu:
          ! f(1:nP,iMu) = f(1:nP,iMu) + dt*(Gain_I + LossRel_I*fAvg)
          do iMu = 1, nMu
             Distribution_CB(1:nP, iMu, iX, iLine) = &
                  Distribution_CB(1:nP, iMu, iX, iLine)* &
                  max(0.0, 1.0 + dtIn_CB(:, iX, iLine)*LossRel_I) + &
                  dtIn_CB(:, iX, iLine)*Gain_I
          end do
       end do

       if(DoTestDPerp) then
          ! Own check right after the perp update of this line
          DistrMin = min(DistrMin, &
               minval(Distribution_CB(:, :, 1:nVertex_B(iLine), iLine)))
          nCount_I(1) = nCount_I(1) + &
               count(Distribution_CB(:, :, 1:nVertex_B(iLine), iLine) < 0.0)
       end if
       ! Check if the VDF includes negative values after Dperp
       call check_dist_neg(NameSub// &
            ' after perpendicular diffusion', 1, nVertex_B(iLine), iLine)
       if(.not.Used_B(iLine)) nCount_I(2) = nCount_I(2) + 1
       ! Was RETURN, which skipped the perp update of all remaining lines
       ! on this processor (rank-dependent results)
       if(IsDistNeg) CYCLE LINE
    end do LINE

    if(DoTestDPerp) then
       ! Lines not in use (dropped now or earlier) on this processor
       nCount_I(3) = count(.not.Used_B(1:nLine))
       if(nProc > 1) then
          call MPI_ALLREDUCE(MPI_IN_PLACE, DistrMin, 1, MPI_REAL, MPI_MIN, &
               iComm, iError)
          call MPI_ALLREDUCE(MPI_IN_PLACE, nCount_I, 3, MPI_INTEGER, &
               MPI_SUM, iComm, iError)
       end if
       if(iProc == 0) write(*,*) 'DPerp pos: after perp update: min f=', &
            DistrMin, ' nNegative=', nCount_I(1), ' nFlaggedLine=', &
            nCount_I(2), ' nUnusedLine=', nCount_I(3)
    end if
  end subroutine interp_source_linenode
  !============================================================================
  subroutine prepare_perp_source(DtFull)
    ! Source-first coupling of Dperp in the time-accurate run, once per
    ! time step DtFull, before the line loop: the signed mesh source of
    ! Dperp from the current f on the lines (Distribution_CB, which is NOT
    ! changed) and the current DPerp_CB (set by the caller), returned to
    ! the line nodes and kept for the time step. The steps and routines of
    ! diffuseperp_distribution, with the same grid and interpolations:
    !   Step 1: interp_distr_intersect (f, Dperp at the intersections)
    !   Step 2: interp_dperp_uniform (Dperp at the cell centers)
    !   Step 3: interp_distr_uniform (mu-averaged f at the cell centers)
    !   Step 4: solver_fvm_diffuse3d, time-accurate over DtFull; its
    !           source_4D = (change of the mesh f over DtFull)/DtFull is
    !           the signed source, not split into gain and loss
    !   Step 6: interp_source_intersect (to all intersections)
    !   Step 7: set_source_linenode (the radial rules of
    !           interp_source_linenode, to the nodes of this processor)
    ! apply_perp_source adds the rate in each accepted sub-step of the line
    ! loop; clear_perp_source drops it after the loop.
    ! Collective (MPI): call it on all processors, also with nLine = 0,
    ! and never inside the line loop. It starts with clear_perp_source, so
    ! no rate of an earlier time step is kept. A failure on any processor
    ! (MPI error code, non-finite rate) leaves no source on all processors
    ! for this time step (as diffuseperp_distribution returns without an
    ! update when interpolate_trmesh fails).

    real, intent(in) :: DtFull

    ! Shells of this processor
    integer :: iRStart, iREnd
    ! Mu-averaged f, the source and Dperp on the uniform grid
    real, allocatable :: DistrPerp_4D(:,:,:,:), source_4D(:,:,:,:), &
         DPerp_4D(:,:,:,:)
    ! The source on the shells of this processor, and at the intersections
    ! of all lines (RateCopy_IV: the second rate of interp_source_intersect)
    real, allocatable :: Rate_4D(:,:,:,:), Rate_IV(:,:,:), RateCopy_IV(:,:,:)
    ! Failure on this processor, and on any processor (0 or 1)
    logical :: IsFailed
    integer :: iFailed
    ! DoTestDPerp: number of active nodes, -(min rate) and max rate
    integer :: nNodeActive
    real :: RateMinMax_I(2)
    character(len=*), parameter:: NameSub = 'prepare_perp_source'
    !--------------------------------------------------------------------------
    ! No rate of an earlier time step
    call clear_perp_source
    ! The same on all processors, so no MPI call is skipped on one only
    if(.not.UseDiffusionPerp .or. DtFull <= 0.0) RETURN

    iRStart = iRPerpStart_I(iProc)
    iREnd   = iRPerpEnd_I(iProc)
    allocate(DistrPerp_4D(0:nP+1,nPhiPerp,nThetaPerp,nRPerp), &
         source_4D(0:nP+1,nPhiPerp,nThetaPerp,nRPerp), &
         DPerp_4D(nP,nPhiPerp,nThetaPerp,nRPerp))
    DistrPerp_4D = 0.0; source_4D = 0.0; DPerp_4D = 0.0
    ! A failed step does not RETURN here: all processors make the same
    ! MPI calls, and agree on the failure at the end
    IsFailed = .false.

    ! Step 1: field lines => intersection points on the shells
    call interp_distr_intersect
    ! Step 2: Dperp at the cell centers
    call interp_dperp_uniform(DPerp_4D)
    IsFailed = IsFailed .or. iError /= 0
    ! Step 3: mu-averaged f at the cell centers
    call interp_distr_uniform(DistrPerp_4D)
    IsFailed = IsFailed .or. iError /= 0
    ! Step 4: time-accurate FVM solve over DtFull on the shells of this
    ! processor (stable sub-steps); source_4D = averaged df/dt, signed
    call solver_fvm_diffuse3d(DPerp_4D, iRStart, iREnd, .false., DtFull, &
         DistrPerp_4D(:,:,:,iRStart:iREnd), source_4D(:,:,:,iRStart:iREnd))
    IsFailed = IsFailed .or. iError /= 0

    ! Step 6: the source of the shells of this processor to the
    ! intersections of all lines (each shell from its owner). The same
    ! rate is passed for both rates of interp_source_intersect.
    allocate(Rate_4D(nP,nPhiPerp,nThetaPerp,iRStart:iREnd))
    Rate_4D = source_4D(1:nP,:,:,iRStart:iREnd)
    deallocate(DistrPerp_4D, source_4D, DPerp_4D)
    allocate(Rate_IV(nP,nLineAll,nRPerp), RateCopy_IV(nP,nLineAll,nRPerp))
    call interp_source_intersect(Rate_4D, Rate_4D, Rate_IV, RateCopy_IV)
    IsFailed = IsFailed .or. iError /= 0
    deallocate(Rate_4D, RateCopy_IV)

    ! Step 7: the rate at the active nodes of the lines of this processor
    call set_source_linenode(Rate_IV)
    deallocate(Rate_IV)
    ! Finite rates only (also false for NaN)
    IsFailed = IsFailed .or. .not.all(abs(RatePerp_II) <= huge(1.0))

    ! All processors keep the source, or none
    iFailed = 0
    if(IsFailed) iFailed = 1
    if(nProc > 1) call MPI_ALLREDUCE(MPI_IN_PLACE, iFailed, 1, &
         MPI_INTEGER, MPI_MAX, iComm, iError)
    if(iFailed /= 0) then
       if(iProc == 0) write(*,*) NameSub// &
            ': failed, no perpendicular diffusion in this time step'
       call clear_perp_source
       RETURN
    end if
    IsPerpSourceReady = .true.

    if(DoTestDPerp) then
       ! Active nodes and the range of the rate over all processors
       nNodeActive = size(iNodePerp_I)
       RateMinMax_I = -huge(1.0)
       if(nNodeActive > 0) RateMinMax_I = &
            [-minval(RatePerp_II), maxval(RatePerp_II)]
       if(nProc > 1) then
          call MPI_ALLREDUCE(MPI_IN_PLACE, nNodeActive, 1, MPI_INTEGER, &
               MPI_SUM, iComm, iError)
          call MPI_ALLREDUCE(MPI_IN_PLACE, RateMinMax_I, 2, MPI_REAL, &
               MPI_MAX, iComm, iError)
       end if
       if(iProc == 0) write(*,*) 'DPerp source-first: active nodes=', &
            nNodeActive, ' min rate=', -RateMinMax_I(1), &
            ' max rate=', RateMinMax_I(2)
    end if

  end subroutine prepare_perp_source
  !============================================================================
  subroutine interp_dperp_uniform(DPerp_4D)
    ! Step 2 of prepare_perp_source, with the calls of Step 2 of
    ! diffuseperp_distribution: on rank 0, for each shell, the triangulation
    ! of the intersections of Step 1 with their Dperp (pole values fixed)
    ! and Dperp at each cell center; then broadcast from rank 0

    use SP_ModTriangulate, ONLY: build_trmesh, interpolate_trmesh

    real, intent(out) :: DPerp_4D(nP, nPhiPerp, nThetaPerp, nRPerp)
    integer :: iRPerp, iThetaPerp, iPhiPerp
    !--------------------------------------------------------------------------
    DPerp_4D = 0.0
    if(iProc == 0) then
       do iRPerp = 1, nRPerp
          call build_trmesh(iRPerp, IsIncludeDPerpIn=.true.)
          do iThetaPerp = 1, nThetaPerp
             do iPhiPerp = 1, nPhiPerp
                call interpolate_trmesh(XyzPerp_CB(:,             &
                     iPhiPerp,iThetaPerp,iRPerp)*Si2Io_V(UnitX_), &
                     iRIn = iRPerp, DPerp_I =                     &
                     DPerp_4D(:,iPhiPerp,iThetaPerp,iRPerp))
             end do
          end do
       end do
    end if
    if(nProc > 1) call MPI_BCAST(DPerp_4D, nP*nPhiPerp*nThetaPerp*nRPerp, &
         MPI_REAL, 0, iComm, iError)

  end subroutine interp_dperp_uniform
  !============================================================================
  subroutine set_source_linenode(Rate_IV)
    ! Step 7 of prepare_perp_source: the signed rate at the intersections
    ! of all lines with the shells (Rate_IV) to the nodes of the lines of
    ! this processor, with the radial rules of interp_source_linenode: a
    ! node below RMinGhostPerp or above RPerp_C(nRPerp) is not active (no
    ! source); an active node up to RPerp_C(1) takes the rate of shell 1,
    ! any other is linear in r between the 2 shells around it. Only the
    ! active nodes of the lines in use are kept (RatePerp_II).

    use SP_ModGrid, ONLY: Used_B, nVertex_B, iLineAll0

    real, intent(in) :: Rate_IV(nP, nLineAll, nRPerp)
    integer :: iLine, iLineAll, iX, iPoint, iNode
    real :: rNode, r1, r2, Weight
    !--------------------------------------------------------------------------
    nLinePerp = nLine
    allocate(iPerpStart_B(nLine+1), nVertexPerp_B(nLine))
    ! Count the active nodes of each line in use
    iNode = 0
    do iLine = 1, nLine
       iPerpStart_B(iLine) = iNode + 1
       nVertexPerp_B(iLine) = 0
       if(.not.Used_B(iLine)) CYCLE
       nVertexPerp_B(iLine) = nVertex_B(iLine)
       do iX = 1, nVertex_B(iLine)
          if(is_active_node(iX, iLine)) iNode = iNode + 1
       end do
    end do
    iPerpStart_B(nLine+1) = iNode + 1
    allocate(iNodePerp_I(iNode), RatePerp_II(nP,iNode))

    ! The rate at each active node, as Gain_I in interp_source_linenode
    iNode = 0
    do iLine = 1, nLine
       if(.not.Used_B(iLine)) CYCLE
       iLineAll = iLine + iLineAll0
       do iX = 1, nVertex_B(iLine)
          if(.not.is_active_node(iX, iLine)) CYCLE
          iNode = iNode + 1
          iNodePerp_I(iNode) = iX
          rNode = State_VIB(R_, iX, iLine)*Io2Si_V(UnitX_)
          if(rNode <= RPerp_C(1)) then
             ! rNode is at or below the first shell centre: use shell 1
             RatePerp_II(:,iNode) = Rate_IV(:, iLineAll, 1)
          else
             ! RPerp_C(iPoint) < rNode <= RPerp_C(iPoint+1)
             iPoint = count(RPerp_C(1:nRPerp) < rNode)
             r1 = RPerp_C(iPoint)
             r2 = RPerp_C(iPoint+1)
             ! Linear interpolation between r1 and r2, weight in [0,1]
             Weight = min(max((rNode - r1)/(r2 - r1), 0.0), 1.0)
             RatePerp_II(:,iNode) = &
                  (1.0 - Weight)*Rate_IV(:, iLineAll, iPoint) &
                  + Weight*Rate_IV(:, iLineAll, iPoint+1)
          end if
       end do
    end do

  contains
    !==========================================================================
    logical function is_active_node(iX, iLine)
      ! Not one of the 2 unchanged nodes of interp_source_linenode
      integer, intent(in) :: iX, iLine
      real :: rNode
      !------------------------------------------------------------------------
      rNode = State_VIB(R_, iX, iLine)*Io2Si_V(UnitX_)
      is_active_node = .not.(rNode > RPerp_C(nRPerp) .or. &
           rNode < RMinGhostPerp*Io2Si_V(UnitX_))
    end function is_active_node
    !==========================================================================
  end subroutine set_source_linenode
  !============================================================================
  subroutine apply_perp_source(iLine, nX, Dt)
    ! Source-first coupling of Dperp: in an accepted sub-step Dt of the
    ! line iLine (nX nodes) in the line loop, after the advection and
    ! before the implicit parallel solve, add the rate of
    ! prepare_perp_source at the active nodes, physical momenta and every
    ! mu, once:
    !     f = max(0, f + Dt*Rate)
    ! The momentum ghost cells, the inactive nodes and any other array
    ! (halos, end spectra) are not changed. No MPI. Nothing is done without
    ! a prepared source, on a line not in use, or for Dt <= 0.

    use SP_ModGrid, ONLY: Used_B

    integer, intent(in) :: iLine, nX
    real,    intent(in) :: Dt
    integer :: iNode, iX, iMu
    character(len=100) :: String
    character(len=*), parameter:: NameSub = 'apply_perp_source'
    !--------------------------------------------------------------------------
    if(.not.IsPerpSourceReady) RETURN
    if(iLine < 1 .or. iLine > nLinePerp)then
       write(String,'(a,i0,a,i0)') ': iLine=', iLine, &
            ' is not in 1..nLine of prepare_perp_source, nLine=', nLinePerp
       call CON_stop(NameSub//trim(String))
    end if
    if(.not.Used_B(iLine) .or. Dt <= 0.0) RETURN
    if(nX /= nVertexPerp_B(iLine))then
       ! Stale rate: the line has changed since prepare_perp_source
       write(String,'(a,i0,a,i0,a,i0)') ': iLine=', iLine, ' nX=', nX, &
            ' but nVertex_B at prepare_perp_source=', nVertexPerp_B(iLine)
       call CON_stop(NameSub//trim(String))
    end if
    do iNode = iPerpStart_B(iLine), iPerpStart_B(iLine+1) - 1
       iX = iNodePerp_I(iNode)
       do iMu = 1, nMu
          Distribution_CB(1:nP, iMu, iX, iLine) = max(0.0, &
               Distribution_CB(1:nP, iMu, iX, iLine) &
               + Dt*RatePerp_II(:,iNode))
       end do
    end do

  end subroutine apply_perp_source
  !============================================================================
  subroutine clear_perp_source
    ! Drop the rate of prepare_perp_source (after the line loop of the time
    ! step): apply_perp_source does nothing until the next prepare. No MPI.
    !--------------------------------------------------------------------------
    IsPerpSourceReady = .false.
    nLinePerp = 0
    if(allocated(RatePerp_II))   deallocate(RatePerp_II)
    if(allocated(iNodePerp_I))   deallocate(iNodePerp_I)
    if(allocated(iPerpStart_B))  deallocate(iPerpStart_B)
    if(allocated(nVertexPerp_B)) deallocate(nVertexPerp_B)

  end subroutine clear_perp_source
  !============================================================================
end module SP_ModPerpDiffusion
!==============================================================================
