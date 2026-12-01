!  Copyright (C) 2002 Regents of the University of Michigan,
!  portions used with permission
!  For more information, see http://csem.engin.umich.edu/tools/swmf
module SP_ModDrift

  ! Spatial GCR drift at fixed momentum: v_d = (p*v/3q) curl(B/|B|^2).
  ! Grid operator only. The transport driver does not yet supply B and f on
  ! this mesh or remap the update back to field lines.
  !
  ! Steps (the same numbers and names are used in the report):
  !   Step 1: Field to mesh. B at the edge midpoints, cell-average f
  !           (transport driver; not yet wired)
  !   Step 2: Edge circulations of B/|B|^2 (build_drift_mesh)
  !   Step 3: Face integrals and cell volumes (build_drift_mesh)
  !   Step 4: Face fluxes, scaled by p*v/(3*q) (iterate_drift)
  !   Step 5: CFL limit on Dt (iterate_drift)
  !   Step 6: Poisson-bracket update with ghost cells (iterate_drift)
  !   Step 7: Mesh to field lines. Remap Delta f to the nodes
  !           (transport driver; not yet wired)
  ! Steps 2-3 run once per B snapshot; Steps 4-6 for each p and substep.
  !
  ! Computational grid. Storage order is (phi, theta, r) with indices
  ! (i, j, k); cell (i,j,k) spans PhiFace_I(i:i+1), ThetaFace_I(j:j+1) and
  ! RFace_I(k:k+1). One cell, unwrapped (+ = grid node):
  !
  !    (i,j+1,k+1) +-------P-------+     r (k)
  !               /|              /|     ^
  !              T |             T |     |   theta (j)
  !             /  R            /  R     |  /
  !  (i,j,k+1) +-------P-------+   |     | /
  !            |   |     f     |   |     |/
  !            |   +-------P---|---+     +-----> phi (i)
  !            R  /            R  /
  !            | T             | T
  !            |/              |/
  !    (i,j,k) +-------P-------+ (i+1,j,k)
  !
  ! R, T, P: edges along r, theta and phi. Step 1 supplies B at their
  !   midpoints; Step 2 stores the circulation of B/|B|^2 on each edge.
  !   The edges that start at node (i,j,k) are EdgeR_FFI(i,j,k),
  !   EdgeTheta_FIF(i,j,k) and EdgePhi_IFF(i,j,k), sampled from
  !   BxyzR_DIII(:,i,j,k), BxyzTheta_DIII(:,i,j,k) and BxyzPhi_DIII(:,i,j,k).
  ! Faces: Step 3 sums the 4 edges around a face (right-hand rule about its
  !   +phi, +theta or +r normal); Step 4 scales the sum to the flux Q. The
  !   lower faces of cell (i,j,k) are CurlPhi_FII(i,j,k) (left),
  !   CurlTheta_IFI(i,j,k) (front) and CurlR_IIF(i,j,k) (bottom).
  ! f: cell average Distr_C(i,j,k) in the volume Volume_C(i,j,k); Step 6
  !   returns its change Delta_C(i,j,k).
  !
  ! Meridional cut (fixed phi): each cell is a wedge, so its outer r face
  ! is larger than its inner one. Volume_C is the exact wedge volume.
  !
  !        \_________/   r face k+1 (outer)
  !         \       /
  !          \  f  /     theta faces j and j+1 lie along the two rays
  !           \___/      r face k (inner)
  !            \ /
  !             O        r = 0 (not part of the grid)
  !
  ! Rows j = 1 and j = nTheta touch a pole: their polar theta face and phi
  ! edges have zero size, and all longitudes share one radial edge there.
  ! Longitude is periodic; Step 6 fills ghost cells across the seam.
  use, intrinsic :: ieee_arithmetic, ONLY: ieee_is_finite
  use ModNumConst, ONLY: cPi, cTwoPi
  use ModPoissonBracket, ONLY: explicit
  use ModUtilities, ONLY: CON_stop

  implicit none
  private

  public :: read_param, init, build_drift_mesh, iterate_drift

  logical, public :: UseDrift = .false.

  ! Storage order is (phi, theta, r). A face entry is an oriented surface
  ! integral of curl(B/|B|^2) [m/T], NOT a pointwise normal velocity. The
  ! p*v/(3*q) factor changes with energy/species, not with position.
  type, public :: DriftMesh
     real, allocatable :: CurlPhi_FII(:,:,:), CurlTheta_IFI(:,:,:), CurlR_IIF(:,:,:)
     real, allocatable :: Volume_C(:,:,:)  ! exact spherical cell volumes [m^3]
  end type DriftMesh

contains
  !============================================================================
  subroutine read_param(NameCommand)
    use ModReadParam, ONLY: read_var
    character(len=*), intent(in) :: NameCommand
    !--------------------------------------------------------------------------
    select case(NameCommand)
    case('#DRIFT')
       call read_var('UseDrift', UseDrift)
       ! Reject activation before ModMain tries to initialize a shared mesh.
       if(UseDrift) call init
    case default
       call CON_stop('SP_ModDrift: unknown command '//NameCommand)
    end select
  end subroutine read_param
  !============================================================================
  subroutine init
    ! Keep the existing ModMain entry point. Do not silently accept #DRIFT T
    ! when there is no advance/remap call in the production driver.
    if(UseDrift) call CON_stop('SP_ModDrift: #DRIFT is not yet wired to the transport advance')
  end subroutine init
  !============================================================================
  subroutine build_drift_mesh(RFace_I, ThetaFace_I, PhiFace_I, &
       BxyzR_DIII, BxyzTheta_DIII, BxyzPhi_DIII, Mesh, BMinSi)
    ! Steps 2-3 (see the module header), once per magnetic-field snapshot.
    ! The caller samples all three Cartesian components of B [T] at each
    ! edge midpoint. If regridding, interpolate B before projecting or dividing
    ! by |B|^2. PhiFace_I includes both endpoints of one turn, but the B arrays
    ! store the periodic seam only once. Distances are in m, angles in rad.
    real, intent(in) :: RFace_I(:), ThetaFace_I(:), PhiFace_I(:)
    real, intent(in) :: BxyzR_DIII(:,:,:,:), BxyzTheta_DIII(:,:,:,:), BxyzPhi_DIII(:,:,:,:)
    type(DriftMesh), intent(out) :: Mesh
    real, optional, intent(in) :: BMinSi  ! floor for |B| in denominator [T]
    integer :: nPhi, nTheta, nR, i, j, k, iNext
    real :: BFloor, BPole_D(3), Chord_D(3), Phi, Theta, R, dR, dR3, dCos, TolAngle
    real, allocatable :: dPhi_I(:), dTheta_I(:), SinTheta_F(:), Theta_C(:)
    real, allocatable :: EdgeR_FFI(:,:,:), EdgeTheta_FIF(:,:,:), EdgePhi_IFF(:,:,:)
    !--------------------------------------------------------------------------
    ! Inputs from Step 1 (caller): check the grid and the edge-midpoint B.
    nPhi = size(PhiFace_I)-1; nTheta = size(ThetaFace_I)-1; nR = size(RFace_I)-1
    if(min(nPhi,nTheta,nR) < 2) call CON_stop('SP_ModDrift: need at least two cells per direction')
    if(any(shape(BxyzR_DIII) /= [3,nPhi,nTheta+1,nR]) .or. &
         any(shape(BxyzTheta_DIII) /= [3,nPhi,nTheta,nR+1]) .or. &
         any(shape(BxyzPhi_DIII) /= [3,nPhi,nTheta+1,nR+1])) &
         call CON_stop('SP_ModDrift: wrong shape for edge B')
    if(.not. all(ieee_is_finite(RFace_I)) .or. .not. all(ieee_is_finite(ThetaFace_I)) .or. &
         .not. all(ieee_is_finite(PhiFace_I))) call CON_stop('SP_ModDrift: nonfinite grid coordinate')
    if(RFace_I(1) <= 0.0 .or. any(RFace_I(2:) <= RFace_I(:nR)) .or. &
         any(ThetaFace_I(2:) <= ThetaFace_I(:nTheta)) .or. &
         any(PhiFace_I(2:) <= PhiFace_I(:nPhi))) call CON_stop('SP_ModDrift: invalid face ordering')
    TolAngle = 64.0*epsilon(1.0)*cTwoPi
    if(abs(ThetaFace_I(1)) > TolAngle .or. abs(ThetaFace_I(nTheta+1)-cPi) > TolAngle .or. &
         ThetaFace_I(2) <= 0.0 .or. ThetaFace_I(nTheta) >= cPi .or. &
         abs(PhiFace_I(nPhi+1)-PhiFace_I(1)-cTwoPi) > TolAngle) &
         call CON_stop('SP_ModDrift: expected colatitude 0 to pi and one longitude turn')
    BFloor = 0.0
    if(present(BMinSi)) BFloor = BMinSi
    if(.not. ieee_is_finite(BFloor)) call CON_stop('SP_ModDrift: nonfinite BMinSi')
    if(BFloor < 0.0) call CON_stop('SP_ModDrift: negative BMinSi')

    allocate(dPhi_I(nPhi), dTheta_I(nTheta), SinTheta_F(nTheta+1), Theta_C(nTheta))
    dPhi_I = PhiFace_I(2:) - PhiFace_I(:nPhi)
    dTheta_I = ThetaFace_I(2:) - ThetaFace_I(:nTheta)
    dTheta_I(1) = ThetaFace_I(2); dTheta_I(nTheta) = cPi-ThetaFace_I(nTheta)
    SinTheta_F = sin(ThetaFace_I); SinTheta_F(1) = 0.0; SinTheta_F(nTheta+1) = 0.0
    Theta_C = 0.5*(ThetaFace_I(:nTheta) + ThetaFace_I(2:))
    ! The two polar colatitudes are exact in the metric, even for rounded input.
    Theta_C(1) = 0.5*ThetaFace_I(2)
    Theta_C(nTheta) = 0.5*(ThetaFace_I(nTheta) + cPi)
    allocate(EdgeR_FFI(nPhi,nTheta+1,nR), EdgeTheta_FIF(nPhi,nTheta,nR+1), &
         EdgePhi_IFF(nPhi,nTheta+1,nR+1))

    ! Step 2: Edge circulations of B/|B|^2 along the oriented chords.
    ! Edge cochains: approximate integral (B/|B|^2) . dx by midpoint B/|B|^2
    ! dotted with the oriented chord. The chord integrates a constant Cartesian
    ! vector exactly; on a smooth field the rule is second-order on curved edges.
    if(.not. all(ieee_is_finite(BxyzR_DIII))) call CON_stop('SP_ModDrift: nonfinite radial-edge B')
    do k = 1, nR
       dR = RFace_I(k+1) - RFace_I(k)
       do j = 2, nTheta
          do i = 1, nPhi
             Phi = PhiFace_I(i)
             Chord_D = dR*[SinTheta_F(j)*cos(Phi), SinTheta_F(j)*sin(Phi), cos(ThetaFace_I(j))]
             EdgeR_FFI(i,j,k) = edge_circulation(BxyzR_DIII(:,i,j,k), Chord_D, BFloor)
          end do
       end do
       ! At each pole all longitudes share one physical radial edge. Average
       ! redundant Cartesian samples there and broadcast the same circulation.
       BPole_D = sum(BxyzR_DIII(:,:,1,k)/real(nPhi), DIM=2)
       EdgeR_FFI(:,1,k) = edge_circulation(BPole_D, [0.0,0.0,dR], BFloor)
       BPole_D = sum(BxyzR_DIII(:,:,nTheta+1,k)/real(nPhi), DIM=2)
       EdgeR_FFI(:,nTheta+1,k) = edge_circulation(BPole_D, [0.0,0.0,-dR], BFloor)
    end do
    EdgePhi_IFF = 0.0  ! the phi edges at the poles have zero length
    do k = 1, nR+1
       R = RFace_I(k)
       do j = 1, nTheta
          Theta = Theta_C(j)
          do i = 1, nPhi
             Phi = PhiFace_I(i)
             Chord_D = 2.0*R*sin(0.5*dTheta_I(j))* &
                  [cos(Theta)*cos(Phi), cos(Theta)*sin(Phi), -sin(Theta)]
             EdgeTheta_FIF(i,j,k) = edge_circulation(BxyzTheta_DIII(:,i,j,k), Chord_D, BFloor)
          end do
       end do
       do j = 2, nTheta
          do i = 1, nPhi
             Phi = PhiFace_I(i) + 0.5*dPhi_I(i)
             Chord_D = 2.0*R*SinTheta_F(j)*sin(0.5*dPhi_I(i))*[-sin(Phi),cos(Phi),0.0]
             EdgePhi_IFF(i,j,k) = edge_circulation(BxyzPhi_DIII(:,i,j,k), Chord_D, BFloor)
          end do
       end do
    end do

    ! Step 3: Face integrals (discrete Stokes) and exact cell volumes.
    allocate(Mesh%Volume_C(nPhi,nTheta,nR), Mesh%CurlPhi_FII(nPhi,nTheta,nR), &
         Mesh%CurlTheta_IFI(nPhi,nTheta+1,nR), Mesh%CurlR_IIF(nPhi,nTheta,nR+1))
    ! Discrete Stokes: sum the four oriented edges once per face. The discrete
    ! divergence of these face integrals telescopes (boundary of a boundary).
    do k = 1, nR+1
       do j = 1, nTheta
          do i = 1, nPhi
             iNext = modulo(i,nPhi) + 1
             Mesh%CurlR_IIF(i,j,k) = (EdgePhi_IFF(i,j+1,k)-EdgePhi_IFF(i,j,k)) &
                  - (EdgeTheta_FIF(iNext,j,k)-EdgeTheta_FIF(i,j,k))
          end do
       end do
    end do
    Mesh%CurlTheta_IFI = 0.0  ! pole faces have zero area (and zero circulation)
    do k = 1, nR
       do j = 2, nTheta
          do i = 1, nPhi
             iNext = modulo(i,nPhi) + 1
             Mesh%CurlTheta_IFI(i,j,k) = (EdgeR_FFI(iNext,j,k)-EdgeR_FFI(i,j,k)) &
                  - (EdgePhi_IFF(i,j,k+1)-EdgePhi_IFF(i,j,k))
          end do
       end do
       dR = RFace_I(k+1) - RFace_I(k)
       dR3 = dR*(RFace_I(k+1)**2 + RFace_I(k+1)*RFace_I(k) + RFace_I(k)**2)/3.0
       do j = 1, nTheta
          dCos = 2.0*sin(Theta_C(j))*sin(0.5*dTheta_I(j))
          Mesh%Volume_C(:,j,k) = dR3*dCos*dPhi_I
          Mesh%CurlPhi_FII(:,j,k) = (EdgeTheta_FIF(:,j,k+1)-EdgeTheta_FIF(:,j,k)) &
               - (EdgeR_FFI(:,j+1,k)-EdgeR_FFI(:,j,k))
       end do
    end do
    if(.not. all(ieee_is_finite(Mesh%Volume_C)) .or. any(Mesh%Volume_C <= 0.0)) &
         call CON_stop('SP_ModDrift: invalid cell volume')
  end subroutine build_drift_mesh
  !============================================================================
  real function edge_circulation(B_D, Chord_D, BFloor) result(Integral)
    real, intent(in) :: B_D(3), Chord_D(3), BFloor
    real :: Scale, BScaled_D(3), Denom
    !--------------------------------------------------------------------------
    if(.not. all(ieee_is_finite(B_D))) call CON_stop('SP_ModDrift: nonfinite edge B')
    Scale = max(maxval(abs(B_D)), BFloor)
    if(Scale <= 0.0) call CON_stop('SP_ModDrift: B=0 at an edge; supply a physical BMinSi or revise B')
    ! Scale the denominator before squaring to avoid underflow for small B.
    BScaled_D = B_D/Scale
    Denom = max(sum(BScaled_D**2), (BFloor/Scale)**2)
    Integral = (dot_product(BScaled_D,Chord_D)/Denom)/Scale
    if(.not. ieee_is_finite(Integral)) call CON_stop('SP_ModDrift: nonfinite edge circulation')
  end function edge_circulation
  !============================================================================
  subroutine iterate_drift(Mesh, MomentumSi, SpeedSi, ChargeSi, CflIn, Dt, &
       Distr_C, Delta_C, LowerBc_II, UpperBc_II, UseParabolicPhi)
    ! Steps 4-6 (see the module header), for one momentum and substep.
    ! One time-accurate drift substep on the mesh, at one p for isotropic f.
    ! Return f(t+Dt)-f(t), not df/dt; Dt is reduced to satisfy the CFL bound.
    ! To advance multiple p bins on a common clock the caller must use a
    ! common step that satisfies the CFL bounds for all bins (or subcycle).
    type(DriftMesh), intent(in) :: Mesh
    real, intent(in) :: MomentumSi, SpeedSi, ChargeSi, CflIn
    real, intent(inout) :: Dt
    real, intent(in) :: Distr_C(:,:,:)
    real, intent(out) :: Delta_C(:,:,:)
    real, optional, intent(in) :: LowerBc_II(:,:), UpperBc_II(:,:)
    ! Opt in for smooth distributions on uniform, longitude-only rings.
    ! Without this request, iterate_drift always uses the traditional TVD path.
    logical, optional, intent(in) :: UseParabolicPhi
    integer :: nPhi, nTheta, nR, i, j, k, iSrc, jSrc, kSrc
    real :: FluxScale, RateMax, Rate
    logical :: DidAdvance
    real, allocatable :: Distr_G(:,:,:), Volume_G(:,:,:)
    real, allocatable :: QPhi_FII(:,:,:), QTheta_IFI(:,:,:), QR_IIF(:,:,:)
    !--------------------------------------------------------------------------
    if(.not. all(ieee_is_finite([MomentumSi,SpeedSi,ChargeSi,CflIn,Dt]))) &
         call CON_stop('SP_ModDrift: nonfinite p, v, q, CFL or Dt')
    if(ChargeSi == 0.0 .or. min(MomentumSi,SpeedSi,Dt) < 0.0 .or. &
         CflIn <= 0.0 .or. CflIn > 1.0) call CON_stop('SP_ModDrift: invalid p, v, q, CFL or Dt')
    if(.not. allocated(Mesh%Volume_C) .or. .not. allocated(Mesh%CurlPhi_FII) .or. &
         .not. allocated(Mesh%CurlTheta_IFI) .or. .not. allocated(Mesh%CurlR_IIF)) &
         call CON_stop('SP_ModDrift: build mesh before iterating')
    if(any(shape(Distr_C) /= shape(Mesh%Volume_C)) .or. any(shape(Delta_C) /= shape(Distr_C))) &
         call CON_stop('SP_ModDrift: f shape differs from drift mesh')
    if(.not. all(ieee_is_finite(Distr_C))) call CON_stop('SP_ModDrift: nonfinite mesh f')
    if(any(Distr_C < 0.0)) call CON_stop('SP_ModDrift: negative mesh f')

    Delta_C = 0.0
    if(Dt == 0.0 .or. MomentumSi == 0.0 .or. SpeedSi == 0.0) RETURN
    ! Step 4: Face fluxes Q = (p*v/(3*q))*(face integral) [m^3/s].
    FluxScale = (MomentumSi/ChargeSi)*(SpeedSi/3.0)  ! SI [T m^2/s]; keep sign(q)
    if(.not. ieee_is_finite(FluxScale)) call CON_stop('SP_ModDrift: nonfinite drift scale')
    nPhi = size(Distr_C,1); nTheta = size(Distr_C,2); nR = size(Distr_C,3)
    if(present(LowerBc_II)) call check_boundary(LowerBc_II, nPhi, nTheta)
    if(present(UpperBc_II)) call check_boundary(UpperBc_II, nPhi, nTheta)

    ! Only truly longitude-only uniform rings take the parabolic path.
    ! The full multidimensional update (including radial BCs) is unchanged.
    if(present(UseParabolicPhi)) then
       if(UseParabolicPhi .and. .not.(present(LowerBc_II) .or. present(UpperBc_II))) then
          call try_advance_phi_rings(Mesh, FluxScale, CflIn, Dt, Distr_C, Delta_C, DidAdvance)
          if(DidAdvance) RETURN
       end if
    end if

    ! Prescribed face increments for ModPoissonBracket's (phi,theta,r)
    ! ordering. Its index i=0 denotes the lower face of physical cell i=1;
    ! similarly for j and k. The argument is area*normal velocity [m^3/s].
    allocate(QPhi_FII(-1:nPhi+1,0:nTheta+1,0:nR+1), &
         QTheta_IFI(0:nPhi+1,-1:nTheta+1,0:nR+1), &
         QR_IIF(0:nPhi+1,0:nTheta+1,-1:nR+1))
    QPhi_FII = 0.0; QTheta_IFI = 0.0; QR_IIF = 0.0
    do i = -1, nPhi+1
       QPhi_FII(i,1:nTheta,1:nR) = FluxScale*Mesh%CurlPhi_FII(modulo(i,nPhi)+1,:,:)
    end do
    do i = 0, nPhi+1
       iSrc = modulo(i-1,nPhi)+1
       QTheta_IFI(i,0:nTheta,1:nR) = FluxScale*Mesh%CurlTheta_IFI(iSrc,:,:)
       QR_IIF(i,1:nTheta,0:nR) = FluxScale*Mesh%CurlR_IIF(iSrc,:,:)
    end do
    ! Continue only the normal flux into each radial ghost strip. There
    ! are no transverse fluxes in that strip or through either pole.
    QR_IIF(:,:, -1) = QR_IIF(:,:,0)
    QR_IIF(:,:,nR+1) = QR_IIF(:,:,nR)
    if(.not. all(ieee_is_finite(QPhi_FII)) .or. .not. all(ieee_is_finite(QTheta_IFI)) .or. &
         .not. all(ieee_is_finite(QR_IIF))) call CON_stop('SP_ModDrift: nonfinite face flux')

    ! Step 5: CFL limit: lower Dt if the incoming-flux rate requires it.
    ! Same incoming-flux CFL rate as the bracket solver, before any tiny
    ! flux clipping in that solver. No division by zero for a zero curl.
    RateMax = 0.0
    do k = 1, nR; do j = 1, nTheta; do i = 1, nPhi
       Rate = (max(0.0,QPhi_FII(i-1,j,k)) + max(0.0,-QPhi_FII(i,j,k)) &
             + max(0.0,QTheta_IFI(i,j-1,k)) + max(0.0,-QTheta_IFI(i,j,k)) &
             + max(0.0,QR_IIF(i,j,k-1)) + max(0.0,-QR_IIF(i,j,k)))/Mesh%Volume_C(i,j,k)
       RateMax = max(RateMax,Rate)
    end do; end do; end do
    if(RateMax == 0.0) RETURN
    if(.not. ieee_is_finite(RateMax)) call CON_stop('SP_ModDrift: nonfinite CFL rate')
    if(Dt >= 1.0) then
       if(RateMax > CflIn/Dt) Dt = CflIn/RateMax
    else
       if(Dt*RateMax > CflIn) Dt = CflIn/RateMax
    end if

    ! Step 6: Poisson-bracket update: fill ghost cells, then call the solver.
    allocate(Distr_G(-1:nPhi+2,-1:nTheta+2,-1:nR+2), &
         Volume_G(0:nPhi+1,0:nTheta+1,0:nR+1))
    do k = -1, nR+2; do j = -1, nTheta+2; do i = -1, nPhi+2
       ! Longitude alone is periodic. The polar rows just pad the stencil
       ! (their normal flux vanishes). Float radially unless given a fixed
       ! exterior spectrum. The exterior f is used at radial inflow faces.
       iSrc = modulo(i-1,nPhi)+1
       jSrc = max(1,min(j,nTheta)); kSrc = max(1,min(k,nR))
       Distr_G(i,j,k) = Distr_C(iSrc,jSrc,kSrc)
       ! Limiters read downwind ghosts too. Keep the floated state at outflow.
       if(k < 1 .and. present(LowerBc_II)) then
          if(QR_IIF(iSrc,jSrc,0) > 0.0) Distr_G(i,j,k) = LowerBc_II(iSrc,jSrc)
       end if
       if(k > nR .and. present(UpperBc_II)) then
          if(QR_IIF(iSrc,jSrc,nR) < 0.0) Distr_G(i,j,k) = UpperBc_II(iSrc,jSrc)
       end if
       if(i >= 0 .and. i <= nPhi+1 .and. j >= 0 .and. j <= nTheta+1 .and. k >= 0 .and. k <= nR+1) &
            Volume_G(i,j,k) = Mesh%Volume_C(iSrc,jSrc,kSrc)
    end do; end do; end do
    ! Use the existing limited Poisson-bracket update with pre-integrated
    ! face increments. Do not use its steady-state/local pseudo-time mode.
    call explicit(nPhi, nTheta, nR, Distr_G, Volume_G, Delta_C, &
         dHamiltonian01_FX=QPhi_FII, dHamiltonian02_FY=QTheta_IFI, dHamiltonian03_FZ=QR_IIF, &
         DtIn=Dt, IsPeriodicIn_D=[.true.,.false.,.false.])
    ! Step 7 (Mesh to field lines) belongs to the caller: remap Delta_C.
  end subroutine iterate_drift
  !============================================================================
  subroutine try_advance_phi_rings(Mesh, FluxScale, CflIn, Dt, Distr_C, Delta_C, DidAdvance)
    ! A logically uniform periodic longitude ring with phi-independent flux
    ! and no transverse flux is a constant-speed scalar transport problem.
    ! Integrate a conservative parabola over the part swept through a face
    ! in Dt. Limit the amount exported to [0,cell amount], not the peak
    ! to a neighboring cell average. This is positive but not strictly TVD.
    type(DriftMesh), intent(in) :: Mesh
    real, intent(in) :: FluxScale, CflIn, Distr_C(:,:,:)
    real, intent(inout) :: Dt, Delta_C(:,:,:)
    logical, intent(out) :: DidAdvance
    real, parameter :: RelTol = min(512.0*epsilon(1.0),1.0e-12)
    integer :: nPhi, nTheta, nR, i, j, k, iUp, iDown, iUp2, iDown2, iSign
    real :: Curl, MaxCurl, Tol, Vol, RateMax, Q, Mu, FScale, F, FUp, FDown
    real :: FUp2, FDown2, Slope, Curv, CurvUp, CurvDown, CurvBound
    real :: FLo, FHi, DevLo, DevHi, Xi, Dev, Limit
    real, allocatable :: Export_I(:)
    !--------------------------------------------------------------------------
    DidAdvance = .false.
    nPhi = size(Distr_C,1); nTheta = size(Distr_C,2); nR = size(Distr_C,3)
    if(nPhi < 4) RETURN
    ! Test the discrete fluxes, not the name or coordinates of the test.
    ! Scale the zero-flux check locally to each adjacent longitude ring;
    ! even a small transverse flux in a slow ring selects the general path.
    RateMax = 0.0
    do k=1,nR; do j=1,nTheta
       Vol = Mesh%Volume_C(1,j,k); Curl = Mesh%CurlPhi_FII(1,j,k)
       if(.not. all(ieee_is_finite(Mesh%Volume_C(:,j,k))) .or. Vol <= 0.0) RETURN
       if(.not. all(ieee_is_finite(Mesh%CurlPhi_FII(:,j,k)))) RETURN
       if(maxval(abs(Mesh%Volume_C(:,j,k)-Vol)) > RelTol*Vol) RETURN
       MaxCurl = maxval(abs(Mesh%CurlPhi_FII(:,j,k))); Tol = RelTol*MaxCurl
       if(maxval(abs(Mesh%CurlPhi_FII(:,j,k)-Curl)) > Tol) RETURN
       if(.not. all(ieee_is_finite(Mesh%CurlTheta_IFI(:,j:j+1,k)))) RETURN
       if(.not. all(ieee_is_finite(Mesh%CurlR_IIF(:,j,k:k+1)))) RETURN
       if(maxval(abs(Mesh%CurlTheta_IFI(:,j:j+1,k))) > Tol) RETURN
       if(maxval(abs(Mesh%CurlR_IIF(:,j,k:k+1))) > Tol) RETURN
       Q = FluxScale*Curl
       RateMax = max(RateMax, abs(Q)/minval(Mesh%Volume_C(:,j,k)))
    end do; end do
    if(.not. ieee_is_finite(RateMax) .or. RateMax == 0.0) RETURN
    if(Dt >= 1.0) then
       if(RateMax > CflIn/Dt) Dt = CflIn/RateMax
    else
       if(Dt*RateMax > CflIn) Dt = CflIn/RateMax
    end if
    DidAdvance = .true.
    allocate(Export_I(nPhi))
    do k=1,nR; do j=1,nTheta
       Q = FluxScale*Mesh%CurlPhi_FII(1,j,k)
       if(Q == 0.0) CYCLE
       iSign = 1
       if(Q < 0.0) iSign = -1
       do i=1,nPhi
          iUp = modulo(i-iSign-1,nPhi)+1
          iDown = modulo(i+iSign-1,nPhi)+1
          iUp2 = modulo(i-2*iSign-1,nPhi)+1
          iDown2 = modulo(i+2*iSign-1,nPhi)+1
          Mu = min(1.0, (abs(Q)/Mesh%Volume_C(i,j,k))*Dt)
          FScale = max(Distr_C(i,j,k), Distr_C(iUp,j,k), Distr_C(iDown,j,k), &
               Distr_C(iUp2,j,k), Distr_C(iDown2,j,k))
          Export_I(i) = 0.0
          if(FScale == 0.0) CYCLE
          F = Distr_C(i,j,k)/FScale
          FUp = Distr_C(iUp,j,k)/FScale; FDown = Distr_C(iDown,j,k)/FScale
          FUp2 = Distr_C(iUp2,j,k)/FScale; FDown2 = Distr_C(iDown2,j,k)/FScale
          Slope = 0.5*(FDown-FUp)
          Curv = (FDown-F)-(F-FUp)
          CurvUp = (F-FUp)-(FUp-FUp2)
          CurvDown = (FDown2-FDown)-(FDown-F)
          CurvBound = 0.0
          if((Curv > 0.0 .and. CurvUp > 0.0 .and. CurvDown > 0.0) .or. &
               (Curv < 0.0 .and. CurvUp < 0.0 .and. CurvDown < 0.0)) &
               CurvBound = sign(min(abs(Curv),abs(CurvUp),abs(CurvDown)),Curv)
          ! Bound reconstructed values by neighbor means. Near smooth
          ! extrema, undo their averaging bias: a quadratic extremum
          ! can lie up to |second difference|/6 beyond the nearest mean.
          FLo = max(0.0, min(F,FUp,FDown)-max(0.0,CurvBound)/6.0)
          FHi = max(F,FUp,FDown)+max(0.0,-CurvBound)/6.0
          ! Extremes of the conservative parabola on [-1/2,1/2]. Scale
          ! deviations, never the mean. Inconsistent curvature grants
          ! no relaxation. This reduces ringing, but is not strict TVD.
          DevLo = -0.5*abs(Slope)+Curv/12.0
          DevHi = 0.5*abs(Slope)+Curv/12.0
          if(abs(Slope) < 0.5*abs(Curv)) then
             Xi = -Slope/Curv
             Dev = Slope*Xi+0.5*Curv*(Xi**2-1.0/12.0)
             DevLo = min(DevLo,Dev); DevHi = max(DevHi,Dev)
          end if
          Limit = 1.0
          if(DevLo < FLo-F) Limit = min(Limit,(FLo-F)/DevLo)
          if(DevHi > FHi-F) Limit = min(Limit,(FHi-F)/DevHi)
          Export_I(i) = min(Distr_C(i,j,k), FScale*max(0.0,min(F, &
               Mu*(F+Limit*(1.0-Mu)*(0.5*Slope+(1.0-2.0*Mu)*Curv/12.0)))))
       end do
       do i=1,nPhi
          iUp = modulo(i-iSign-1,nPhi)+1
          ! The neighboring cell receives the same volume-integrated
          ! amount the donor loses, including across the periodic seam.
          Delta_C(i,j,k) = Export_I(iUp)*(Mesh%Volume_C(iUp,j,k)/Mesh%Volume_C(i,j,k)) - Export_I(i)
       end do
    end do; end do
  end subroutine try_advance_phi_rings
  !============================================================================
  subroutine check_boundary(Bc_II, nPhi, nTheta)
    real, intent(in) :: Bc_II(:,:)
    integer, intent(in) :: nPhi, nTheta
    !--------------------------------------------------------------------------
    if(any(shape(Bc_II) /= [nPhi,nTheta])) call CON_stop('SP_ModDrift: wrong radial boundary shape')
    if(.not. all(ieee_is_finite(Bc_II))) call CON_stop('SP_ModDrift: nonfinite radial boundary f')
    if(any(Bc_II < 0.0)) call CON_stop('SP_ModDrift: negative radial boundary f')
  end subroutine check_boundary
  !============================================================================
end module SP_ModDrift
