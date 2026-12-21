!  Copyright (C) 2002 Regents of the University of Michigan,
!  portions used with permission
!  For more information, see http://csem.engin.umich.edu/tools/swmf
!===========================TESTS==============================================
! Unit and functional tests of the focused transport equation in M-FLAMPA.
!
! Purpose: each test turns on one term (or a few), runs the numerical
! solver on a simple setup, and checks the accuracy against an analytic
! solution or a time refinement. These benchmarks show that each
! term does the right physics and that the solvers are implemented right.
!
! Framework: one module per term (or group of terms) with its own tests,
! and one program at the end that runs the tests by name:
!   ModTestDperp    perpendicular diffusion across the field lines:
!                   test_UniSphere3d (uniform Dperp, Linear mesh)
!                   test_R2Sphere3d  (Dperp = k*r**2, Exp mesh)
!                   test_Line2Sphere3d (field lines coupled with the
!                   Dperp mesh: Dpara along the lines, Dperp on the mesh)
!   ModTestDrift    gradient-curvature drift on the r-theta-phi mesh:
!                   test_DriftRotation3d (shells rotate in phi, blob
!                   through the periodic seam, three particles)
!                   test_DriftUniform3d  (constant tilted curl(B/B^2):
!                   face integrals and their divergence)
!                   test_DriftRadial3d   (radial drift: steady state and
!                   inflow boundaries)
!                   test_DriftLine3d     (the rotation with f on radial
!                   field lines, coupled with the uniform grid)
!   ModTestAcceleration  acceleration by the compression of a flux tube
!                   (explicit Poisson bracket scheme, one plasma element):
!                   test_FocusedBetatron (transverse compression, betatron)
!                   test_FocusedFermi (parallel compression)
!                   test_FocusedIsoCompression (isotropic compression, control)
!   ModTestTransport  focused transport of a proton pulse along a field
!                   line, term by term (implicit2 of ModPoissonBracket
!                   for streaming and focusing, scatter_distribution of
!                   SP_ModDiffusion for scattering, explicit of
!                   ModPoissonBracket for wind advection and cooling):
!                   test_FocusedStreamingStep (streaming in a uniform
!                   tube, three time steps)
!                   test_FocusedStreamingMu96 (the same, twice the cells
!                   in mu)
!                   test_FocusedFocusingStep (streaming and focusing on
!                   the Parker spiral, two time steps, then focusing off)
!                   test_FocusedFocusingMu96 (streaming and focusing,
!                   twice the cells in mu)
!                   test_FocusedScatterStep (pitch-angle scattering
!                   alone on the Parker spiral, three time steps)
!                   test_FocusedStreamScatter (streaming and scattering
!                   with or without focusing, then scattering off)
!                   test_FocusedCooling (wind advection and cooling)
!                   test_FocusedWind (transport and cooling together)
! Each test is one subroutine that contains its own helper routines (the
! tests of ModTestDrift also share four routines of the module, and those
! of ModTestTransport share most of theirs).
! Usage: ./test_transport.exe [NameTest]; without NameTest all tests of
! ModTestDperp, ModTestDrift and ModTestAcceleration run.
! NameTest is not case sensitive: the name of one test without test_
! (e.g. R2Sphere3d or DriftRotation3d; the drift tests also without 3d,
! e.g. DriftRotation), dperp for all tests of ModTestDperp, drift for
! all tests of ModTestDrift, focused_acce for all tests
! of ModTestAcceleration, or focused_betatron, focused_fermi and
! focused_isocomp for one of them. The tests of ModTestTransport run in
! a fast size (10 to 60 s on 1 processor) or in the full size (minutes
! on 4 processors for the longest tests): focused_stream and
! focused_stream_full for the two streaming tests (focused_stream_step
! and focused_stream_mu96 for one of them, fast), focused_focus and
! focused_focus_full for the two focusing tests (focused_focus_step and
! focused_focus_mu96 for one of them, fast), focused_scatter and
! focused_scatter_full for scattering alone, focused_stream_scatter and
! focused_stream_scatter_full for streaming with scattering, and
! focused_stream_focus_scatter and focused_stream_focus_scatter_full
! for all three. For the last two, an optional second argument sets
! lambda0 in au (0.5 by default, also 1.5 or 5.0), e.g.
!   ./test_transport.exe focused_stream_focus_scatter 1.5
! Use focused_cool or focused_cool_full for the wind alone. Both run for
! 12 h; the fast test uses the shorter field line, with the same spacing.
! To compare transport with and without cooling, use
!   ./test_transport.exe focused_stream_focus_scatter_cool 0.5
! or focused_stream_focus_scatter_cool_full (1 h instead of 6 min).
! As in the no-wind test, run a separate invocation for each lambda0.
! Wind runs need at least three cells along the field line per processor.
! All scattering tests call the M-FLAMPA routine: the cells in p
! and mu are set at compile time. Use nMomentum = 80 and nPitchAngle = 48
! (for scattering alone any even nPitchAngle >= 4 also works):
!   ./Config.pl -g=20000,80,48
! With the default sizes (nMomentum = 100, nPitchAngle = 1) each stops
! and says so. Tests without scattering (including wind alone) work in
! both builds; for the other tests configure back with
!   ./Config.pl -g=20000,100,1
! The program runs on 1 or more MPI processors, e.g.
!   mpirun -np 4 ./test_transport.exe dperp
! and the results do not depend on the number of processors.
! Each test prints its error norms; the Dperp tests also write
! test_<name>*.out files, the drift tests print PASS or FAIL, and the
! acceleration and transport tests do both.
!==============================================================================
module ModTestDperp

  ! Tests of the perpendicular diffusion solver (SP_ModPerpDiffusion in
  ! src/ModDiffusionPerp.f90) against analytic solutions:
  ! - test_UniSphere3d: a point source with a uniform Dperp inside a
  !   sphere spreads as the 3D Gaussian of free space, and the number of
  !   particles is conserved
  ! - test_R2Sphere3d: a point source with Dperp = k*r**2 on the
  !   whole sphere spreads as a series in ln(r) with reflecting walls at
  !   RMin and RMax times the heat kernel of the unit sphere (a Y_lm decays
  !   as exp(-l(l+1)*k*t)), and the number of particles is conserved
  ! - test_Line2Sphere3d: the coupled cycle of a run on radial field
  !   lines: diffusion along the lines (Dpara), then Dperp on the mesh
  !   (line -> mesh -> line), with Dpara and Dperp proportional to r**2;
  !   the solution is that of test_R2Sphere3d with different k in r and
  !   in angle
  ! The tests call the solvers of SP_ModPerpDiffusion; they do not have a
  ! copy of them. test_Line2Sphere3d has its own line solver with
  ! reflecting ends (advance_reflecting_test_line).

  use ModMpi
  use ModNumConst, ONLY: cPi, cRadToDeg, cDegToRad
  use ModUtilities, ONLY: CON_stop, open_file, close_file
  use ModIoUnit, ONLY: UnitTmp_
  use ModPlotFile, ONLY: save_plot_file
  use ModReadParam, ONLY: read_file, read_init, read_line, &
       read_command, n_line_read, lStringLine, read_echo_set
  use SP_ModProc, ONLY: iComm, iProc, nProc, iError
  use SP_ModGrid, ONLY: nP, nLine
  use SP_ModUnit, ONLY: init_unit => init, Io2Si_V, UnitX_
  use SP_ModPerpDiffusion, ONLY: read_param_dperp => read_param, &
       init_dperp => init, solver_fvm_diffuse3d, nRPerp, nThetaPerp, &
       nPhiPerp, RPerp_C, ThetaPerp_C, PhiPerp_C, XyzPerp_CB, Volume_CB, &
       RPerp_F, ThetaPerp_F, PhiPerp_F

  implicit none

  private ! except

  public:: test_UniSphere3d ! point source, uniform Dperp in a sphere
  public:: test_R2Sphere3d  ! point source, Dperp = k*r**2, whole sphere
  public:: test_Line2Sphere3d ! lines + mesh, Dpara and Dperp ~ r**2

  ! Setup of test_UniSphere3d. Units: lengths in Rs (the unit of the
  ! mesh in the #DIFFUSIONPERP command), time in s and Dperp in Rs^2/s.
  ! The solver works in SI units (m, s, m^2/s): the test converts with
  ! Io2Si_V(UnitX_).
  !
  ! Final time and Dperp: the Gaussian has the width
  ! sqrt(4*DperpTest*tFinalTest) = 2 Rs at tFinalTest = 5 s
  real, parameter:: tFinalTest = 5.0, DperpTest = 0.2
  ! Base mesh of the solver: nRTest shells between RMinTest and RMaxTest
  ! (Linear) and nThetaTest x nPhiTest cells on each shell. The source
  ! cell (iR = nR/2+1) is at r = 11.5 Rs, where the cells are about 1 Rs
  ! (half of the width) wide in all 3 directions. The test also uses half
  ! and twice this resolution in all 3 directions, as in the report.
  real, parameter:: RMinTest = 2.0, RMaxTest = 20.0
  integer, parameter:: nRTest = 18, nThetaTest = 36, nPhiTest = 72
  ! Dperp = DperpTest in the cells closer to the source than RadiusDperp
  ! times the width, where the exact f is above exp(-RadiusDperp**2) =
  ! 2.6e-5 of its peak; Dperp = 0 in the other cells. The solver takes its
  ! stable time step from the cells with Dperp > 0 only, so the tiny cells
  ! near the poles and RMin do not slow down the test: with Dperp = const
  ! everywhere the base mesh would need 22129 sub-steps instead of 21.
  real, parameter:: RadiusDperp = 3.25

contains
  !============================================================================
  subroutine test_UniSphere3d

    ! Point source test of the 3D finite volume Dperp solver
    ! solver_fvm_diffuse3d on its own r-theta-phi mesh (from init).
    !
    ! Setup: f = 1 in the middle cell (iR, iTheta, iPhi) =
    ! (nR/2+1, nTheta/2+1, nPhi/2+1) and f = 0 in all other cells, the
    ! same at all momenta. Dperp is constant around the source (see
    ! RadiusDperp). One call of the solver advances f from t = 0 to
    ! tFinalTest with its own stable sub-steps.
    !
    ! Analytic solution: far from the walls and the poles, f spreads as
    ! a point source in free space,
    !   f(x,t) = M/(4*pi*Dperp*t)**1.5 * exp(-|x - x0|**2/(4*Dperp*t)),
    ! where x0 is the center of the source cell and M = its volume (the
    ! number of particles, since f = 1 there). The free-space solution
    ! holds: Dperp > 0 only within RadiusDperp widths of x0, and the walls
    ! and the poles are farther away. Representing the source cell as a
    ! point is a part of the discretization error, which is of 2nd order.
    ! The errors include the error of the explicit sub-steps, which partly
    ! cancels the spatial error (smaller sub-steps give larger errors).
    !
    ! Outputs (on processor 0): a banner, then one block: the setup
    ! (Dperp, t, the width, nProc and the source cell), a table with one
    ! row per mesh (9 x 18 x 36, 18 x 36 x 72, 36 x 72 x 144): the wall
    ! time of the solver, the relative change of the number of particles
    ! sum(f*V) from t = 0 to tFinalTest, min f and two checks of the
    ! solver output, both 0 up to round-off: the same f at all momenta
    ! (max |f - f(p=1)|) and its df/dt times t = the change of f (max
    ! |DfDt*t - Df|, Df = f - f(t=0)); then the table of the relative
    ! max, L1 and L2 errors and the order of convergence from coarse to fine.
    ! Files (f, exact f and error):
    !   test_UniSphere3d.out     phi-theta map on the source shell,
    !   test_UniSphere3d_r.out   radial cut through the source,
    !                                 both on the base mesh
    !   test_UniSphere3d_coarse*.out the same for the coarse mesh
    !   test_UniSphere3d_x2*.out     the same for the refined mesh
    ! Any number of MPI processors: the solver updates the shells of each
    ! processor; the sums are made per shell and the plots are collected
    ! on processor 0, so the results are the same for any nProc.

    integer, parameter:: nMesh = 3
    integer, parameter:: nCellCoarse_D(3) = [nRTest, nThetaTest, nPhiTest]/2
    character(len=7), parameter:: NameSuffix_I(nMesh) = &
         [character(len=7):: '_coarse', '', '_x2']
    ! Relative max, L1 and L2 errors on each mesh
    real:: Error_VI(3,nMesh)
    integer:: iMesh
    ! Title of the banner
    character(len=*), parameter:: NameTitle = 'test_UniSphere3d: '// &
         'point source, Dperp = const, uniform spherical mesh'
    character(len=*), parameter:: NameSub = 'test_UniSphere3d'
    !--------------------------------------------------------------------------
    ! Banner (as in SP_stand_alone), the setup (the same for all meshes)
    ! and the header of the table of checks (run_UniSphere3d writes one
    ! row per mesh)
    if(iProc == 0)then
       write(*,'(/,4x,a,/,4x,a)') NameTitle, repeat('-', len(NameTitle))
       write(*,'(a,f6.3,a,f6.2,a,f6.3,a,i0)') ' Dperp =', DperpTest, &
            ' Rs^2/s, t =', tFinalTest, ' s, width sqrt(4*Dperp*t) =', &
            sqrt(4*DperpTest*tFinalTest), ' Rs, nProc = ', nProc
       write(*,'(a)') ' source cell (nR/2+1, nTheta/2+1, nPhi/2+1): f = 1'
       write(*,'(a)') '   nR nTheta  nPhi wall[s] dsum(fV)/sum      min f'// &
            ' max|f-f(p=1)| max|DfDt*t-Df|'
    end if

    ! Unit conversion: Io2Si_V(UnitX_) = Rs [m]
    call init_unit
    ! No field lines in this test (init_dperp allocates DPerp_CB with nLine)
    nLine = 0

    do iMesh = 1, nMesh
       call run_UniSphere3d(2**(iMesh-1)*nCellCoarse_D, &
            trim(NameSuffix_I(iMesh)), Error_VI(:,iMesh))
    end do

    if(iProc /= 0) RETURN
    write(*,'(a)') NameSub//': relative errors at t = tFinalTest'
    write(*,'(a)') '   nR nTheta  nPhi   max error    L1 error    L2 error'
    do iMesh = 1, nMesh
       write(*,'(i5,i7,i6,3es12.4)') 2**(iMesh-1)*nCellCoarse_D, &
            Error_VI(:,iMesh)
    end do
    write(*,'(a,3f12.2)') ' p: coarse to fine', &
         log(Error_VI(:,1)/Error_VI(:,nMesh))/log(real(2**(nMesh-1)))

  contains
    !==========================================================================
    subroutine run_UniSphere3d(nCell_D, NameSuffix, Error_V)

      ! One mesh: set the mesh, f and Dperp, call the solver to tFinalTest,
      ! compare with the exact solution, print the results and save the
      ! plot files using the suffix for this mesh.

      integer, intent(in):: nCell_D(3)
      character(len=*), intent(in):: NameSuffix
      real,    intent(out):: Error_V(3) ! relative max, L1 and L2 errors

      ! Shells of this processor: the same split as in init_dperp
      integer:: iRStart, iREnd, nRChunk, nRExtra
      ! Indexes of the source cell
      integer:: iR0, iTheta0, iPhi0
      ! Dperp [m^2/s], 4*Dperp*t [m^2], center of the source cell [m], and
      ! the number of particles in it (f = 1 times its volume [m^3])
      real:: DperpSi, Width2, Xyz0_D(3), Mass0
      ! f on the shells of this processor at all momenta (with the ghost
      ! momenta 0 and nP+1), df/dt from the solver (averaged over its
      ! sub-steps), and Dperp on all shells (input of the solver)
      real, allocatable:: Distr_4D(:,:,:,:), DfDt_4D(:,:,:,:), &
           Dperp_4D(:,:,:,:)
      ! Sums over the cells of each shell, zero for the shells of the other
      ! processors (so the sums do not depend on nProc): sum(f*V) at t = 0
      ! and t = tFinalTest, sum(|f - fExact|*V), sum(fExact*V),
      ! sum((f - fExact)**2*V) and sum(fExact**2*V)
      integer, parameter:: nSum = 6
      real, allocatable:: Sum_VI(:,:)
      real:: Sum_V(nSum)
      ! Max |f - fExact|, max fExact, max |f - f(p=1)| over the momenta,
      ! max |DfDt*t - (f - f(t=0))| (DfDt*t is the change of f), and min f
      ! over all cells and momenta
      real:: Max_I(4), DistrMin
      ! Plot data: f, fExact and f - fExact on the source shell and along
      ! the radial line through the source
      real, allocatable:: Plot_VII(:,:,:), Plot_VI(:,:)
      ! Exact, numerical and initial f and volume of a cell, Rs [m],
      ! wall time [s]
      real:: Exact, Distr, Distr0, Volume, Rs, CpuTime
      integer:: i, j, k
      character(len=40):: NameFile
      ! Only the commented-out mesh line used NameSub (unused parameter)
      ! character(len=*), parameter:: NameSub = 'run_UniSphere3d'
      !------------------------------------------------------------------------
      call set_mesh_dperp(nCell_D(1), nCell_D(2), nCell_D(3))

      ! Shells of this processor: the first mod(nRPerp,nProc) processors
      ! have one more (as iRPerpStart_I and iRPerpEnd_I in init_dperp)
      nRChunk = nRPerp/nProc
      nRExtra = mod(nRPerp, nProc)
      iRStart = iProc*nRChunk + min(iProc, nRExtra) + 1
      iREnd   = iRStart + nRChunk - 1
      if(iProc < nRExtra) iREnd = iREnd + 1

      ! The source cell (middle of the mesh) and the exact solution
      iR0 = nRPerp/2 + 1; iTheta0 = nThetaPerp/2 + 1; iPhi0 = nPhiPerp/2 + 1
      Xyz0_D = XyzPerp_CB(:,iPhi0,iTheta0,iR0)
      Mass0  = Volume_CB(iPhi0,iTheta0,iR0)
      Rs      = Io2Si_V(UnitX_)
      DperpSi = DperpTest*Rs**2
      Width2  = 4*DperpSi*tFinalTest

      ! Dperp on all shells (the same at all momenta)
      allocate(Dperp_4D(nP,nPhiPerp,nThetaPerp,nRPerp))
      do i = 1, nRPerp; do j = 1, nThetaPerp; do k = 1, nPhiPerp
         if(sum((XyzPerp_CB(:,k,j,i) - Xyz0_D)**2) &
              <= RadiusDperp**2*Width2)then
            Dperp_4D(:,k,j,i) = DperpSi
         else
            Dperp_4D(:,k,j,i) = 0.0
         end if
      end do; end do; end do

      ! Initial f on the shells of this processor (all momenta)
      allocate(Distr_4D(0:nP+1,nPhiPerp,nThetaPerp,iRStart:iREnd), &
           DfDt_4D(0:nP+1,nPhiPerp,nThetaPerp,iRStart:iREnd))
      Distr_4D = 0.0
      if(iR0 >= iRStart .and. iR0 <= iREnd) &
           Distr_4D(:,iPhi0,iTheta0,iR0) = 1.0

      ! Number of particles at t = 0
      allocate(Sum_VI(nSum,nRPerp))
      Sum_VI = 0.0
      do i = iRStart, iREnd
         Sum_VI(1,i) = sum(Distr_4D(1,:,:,i)*Volume_CB(:,:,i))
      end do

      ! Advance f to tFinalTest with the solver (time accurate mode)
      call MPI_barrier(iComm, iError)
      CpuTime = MPI_wtime()
      call solver_fvm_diffuse3d(Dperp_4D, iRStart, iREnd, .false., &
           tFinalTest, Distr_4D, DfDt_4D)
      CpuTime = MPI_wtime() - CpuTime

      ! Compare with the exact solution on the shells of this processor.
      ! All momenta have the same f; check it and use p = 1. Check that
      ! the df/dt returned by the solver (averaged over its sub-steps)
      ! times tFinalTest is the change of f.
      Max_I = 0.0
      DistrMin = huge(1.0)
      do i = iRStart, iREnd; do j = 1, nThetaPerp; do k = 1, nPhiPerp
         Exact  = exact_distr(XyzPerp_CB(:,k,j,i), Xyz0_D, Mass0, Width2)
         Distr  = Distr_4D(1,k,j,i)
         Volume = Volume_CB(k,j,i)
         Distr0 = 0.0
         if(i == iR0 .and. j == iTheta0 .and. k == iPhi0) Distr0 = 1.0
         Sum_VI(2:nSum,i) = Sum_VI(2:nSum,i) + Volume*[Distr, &
              abs(Distr - Exact), Exact, (Distr - Exact)**2, Exact**2]
         Max_I(1) = max(Max_I(1), abs(Distr - Exact))
         Max_I(2) = max(Max_I(2), Exact)
         Max_I(3) = max(Max_I(3), maxval(abs(Distr_4D(1:nP,k,j,i) - Distr)))
         Max_I(4) = max(Max_I(4), maxval(abs(DfDt_4D(1:nP,k,j,i)*tFinalTest &
              - (Distr_4D(1:nP,k,j,i) - Distr0))))
         DistrMin = min(DistrMin, minval(Distr_4D(1:nP,k,j,i)))
      end do; end do; end do
      ! Collect the sums of all shells and add them up in the same order on
      ! every processor; collect the extrema
      call MPI_allreduce(MPI_IN_PLACE, Sum_VI, nSum*nRPerp, MPI_REAL, &
           MPI_SUM, iComm, iError)
      Sum_V = 0.0
      do i = 1, nRPerp
         Sum_V = Sum_V + Sum_VI(:,i)
      end do
      call MPI_allreduce(MPI_IN_PLACE, Max_I, 4, MPI_REAL, MPI_MAX, &
           iComm, iError)
      call MPI_allreduce(MPI_IN_PLACE, DistrMin, 1, MPI_REAL, MPI_MIN, &
           iComm, iError)
      ! Relative errors: max |f - fExact|/max fExact, the L1 error over the
      ! L1 norm of fExact and the same for L2 (sums weighted by the volume)
      Error_V(1) = Max_I(1)/Max_I(2)
      Error_V(2) = Sum_V(3)/Sum_V(4)
      Error_V(3) = sqrt(Sum_V(5)/Sum_V(6))

      if(iProc == 0)then
         ! One row of the table of checks (header in test_UniSphere3d):
         ! the mesh, the wall time of the solver, the relative change of
         ! sum(f*V), min f, max |f - f(p=1)| and max |DfDt*t - Df|
         write(*,'(i5,i7,i6,f8.3,es13.3,es11.3,es14.3,es15.3)') nRPerp, &
              nThetaPerp, nPhiPerp, CpuTime, (Sum_V(2) - Sum_V(1))/Sum_V(1), &
              DistrMin, Max_I(3:4)
         ! The lines below are commented out: the row above has their
         ! values, or they are redundant.
         ! The mesh is in the row, nProc in the setup (test_UniSphere3d)
         ! write(*,'(/,a,i0,a,i0,a,i0,a,i0)') NameSub// &
         !      ': mesh nR x nTheta x nPhi = ', nRPerp, ' x ', nThetaPerp, &
         !      ' x ', nPhiPerp, ', nProc = ', nProc
         ! The setup gives the source cell; its center is in the .out files
         ! (rShell of the map, Theta and Phi of the _r cut)
         ! write(*,'(a,f7.3,a,2f8.3,a)') ' source cell at r =', &
         !      RPerp_C(iR0)/Rs, ' Rs, (theta, phi) =', &
         !      ThetaPerp_C(iTheta0)*cRadToDeg, PhiPerp_C(iPhi0)*cRadToDeg, &
         !      ' deg'
         ! The same on all meshes: in the setup (test_UniSphere3d)
         ! write(*,'(a,f6.3,a,f6.2,a,f6.3,a)') ' Dperp =', DperpTest, &
         !      ' Rs^2/s, t =', tFinalTest, ' s, width sqrt(4*Dperp*t) =', &
         !      sqrt(Width2)/Rs, ' Rs'
         ! In the row (wall[s])
         ! write(*,'(a,f9.3,a)') ' wall time of the solver   =', CpuTime, ' s'
         ! Absolute sums: the row has their relative change (dsum(fV)/sum)
         ! write(*,'(a,2es22.14)') ' sum(f*V) [Rs^3] at t=0, t =', &
         !      Sum_V(1:2)/Rs**3
         ! In the row (dsum(fV)/sum, min f, max|f-f(p=1)|, max|DfDt*t-Df|)
         ! write(*,'(a,es11.3)') ' relative change of sum(f*V)   =', &
         !      (Sum_V(2) - Sum_V(1))/Sum_V(1)
         ! write(*,'(a,es11.3)') ' min f                         =', DistrMin
         ! write(*,'(a,es11.3)') ' max |f(p) - f(p=1)|, p=1..nP  =', Max_I(3)
         ! write(*,'(a,es11.3)') ' max |DfDt*t - (f - f(t=0))|   =', Max_I(4)
         ! The same as the table of errors (test_UniSphere3d)
         ! write(*,'(a,3es11.3)') ' relative errors: max, L1, L2  =', Error_V
      end if

      ! Plots of f, exact f and error: phi-theta map on the source shell
      ! (from the processor of that shell) and radial cut through the source
      ! (from all processors), collected (summed with zeros) on all
      ! processors and written by processor 0
      allocate(Plot_VII(3,nPhiPerp,nThetaPerp), Plot_VI(3,nRPerp))
      Plot_VII = 0.0; Plot_VI = 0.0
      if(iR0 >= iRStart .and. iR0 <= iREnd)then
         do j = 1, nThetaPerp; do k = 1, nPhiPerp
            Distr = Distr_4D(1,k,j,iR0)
            Exact = exact_distr(XyzPerp_CB(:,k,j,iR0), Xyz0_D, Mass0, Width2)
            Plot_VII(:,k,j) = [Distr, Exact, Distr - Exact]
         end do; end do
      end if
      do i = iRStart, iREnd
         Distr = Distr_4D(1,iPhi0,iTheta0,i)
         Exact = exact_distr(XyzPerp_CB(:,iPhi0,iTheta0,i), &
              Xyz0_D, Mass0, Width2)
         Plot_VI(:,i) = [Distr, Exact, Distr - Exact]
      end do
      call MPI_allreduce(MPI_IN_PLACE, Plot_VII, size(Plot_VII), MPI_REAL, &
           MPI_SUM, iComm, iError)
      call MPI_allreduce(MPI_IN_PLACE, Plot_VI, size(Plot_VI), MPI_REAL, &
           MPI_SUM, iComm, iError)
      if(iProc == 0)then
         NameFile = 'test_UniSphere3d'//NameSuffix
         call save_plot_file(NameFile=trim(NameFile)//'.out', &
              TypeFileIn='ascii', TimeIn=tFinalTest, nStepIn=1, &
              StringHeaderIn='test_UniSphere3d: f, exact f and '// &
              'f - exact f on the source shell, angles in deg', &
              NameVarIn='Phi Theta f fExact Error rShell Dperp', &
              ParamIn_I=[RPerp_C(iR0)/Rs, DperpTest], &
              Coord1In_I=PhiPerp_C*cRadToDeg, &
              Coord2In_I=ThetaPerp_C*cRadToDeg, VarIn_VII=Plot_VII)
         call save_plot_file(NameFile=trim(NameFile)//'_r.out', &
              TypeFileIn='ascii', TimeIn=tFinalTest, nStepIn=1, &
              StringHeaderIn='test_UniSphere3d: f, exact f and '// &
              'f - exact f along r through the source, r in Rs', &
              NameVarIn='r f fExact Error Theta Phi Dperp', &
              ParamIn_I=[ThetaPerp_C(iTheta0)*cRadToDeg, &
              PhiPerp_C(iPhi0)*cRadToDeg, DperpTest], &
              Coord1In_I=RPerp_C/Rs, VarIn_VI=Plot_VI)
      end if

      deallocate(Dperp_4D, Distr_4D, DfDt_4D, Sum_VI, Plot_VII, Plot_VI)

    end subroutine run_UniSphere3d
    !==========================================================================
    real function exact_distr(Xyz_D, Xyz0_D, Mass0, Width2)

      ! Exact f at Xyz_D [m]: the point source of Mass0 particles at
      ! Xyz0_D [m] after time tFinalTest; Width2 = 4*Dperp*tFinalTest [m^2]

      real, intent(in):: Xyz_D(3), Xyz0_D(3), Mass0, Width2
      !------------------------------------------------------------------------
      exact_distr = Mass0/(cPi*Width2)**1.5 &
           *exp(-sum((Xyz_D - Xyz0_D)**2)/Width2)

    end function exact_distr
    !==========================================================================
    subroutine set_mesh_dperp(nR, nTheta, nPhi)

      ! Make the mesh of the solver with its own interfaces: the
      ! #DIFFUSIONPERP command (see PARAM.XML) is written into a file, read
      ! and broadcast by ModReadParam and passed to read_param of
      ! SP_ModPerpDiffusion; then init_dperp makes the mesh, its face areas
      ! and cell volumes. The file is deleted after reading.

      integer, intent(in):: nR, nTheta, nPhi

      character(len=*), parameter:: NameParamFile = 'test_dperp_PARAM.in'
      character(len=*), parameter:: StringTab = char(9)//char(9)//char(9)
      character(len=lStringLine):: NameCommand
      character(len=*), parameter:: NameSub = 'set_mesh_dperp'
      !------------------------------------------------------------------------
      if(iProc == 0)then
         call open_file(File=NameParamFile, NameCaller=NameSub)
         write(UnitTmp_,'(a)')      '#DIFFUSIONPERP'
         write(UnitTmp_,'(a)')      'T'//StringTab//'UseDiffusionPerp'
         write(UnitTmp_,'(a)')      'UseDPerpRatio'//StringTab//'TypeDPerp'
         write(UnitTmp_,'(a)')      '0.01'//StringTab//'DPerpRatio'
         write(UnitTmp_,'(i0,a)')   nR, StringTab//'nRPerp'
         write(UnitTmp_,'(f0.2,a)') RMinTest, StringTab//'RMinPerp'
         write(UnitTmp_,'(f0.2,a)') RMaxTest, StringTab//'RMaxPerp'
         write(UnitTmp_,'(a)')      'Linear'//StringTab//'ScaleRPerp'
         write(UnitTmp_,'(i0,a)')   nTheta, StringTab//'nThetaPerp'
         write(UnitTmp_,'(i0,a)')   nPhi, StringTab//'nPhiPerp'
         ! F: T prints the sub-step and positivity diagnostics of
         ! solver_fvm_diffuse3d at every call; set T to debug
         write(UnitTmp_,'(a)')      'F'//StringTab//'DoTestDPerp'
         call close_file(NameCaller=NameSub)
      end if
      ! Quiet: no 'read and broadcast' line, and no echo of the
      ! parameters (read_file turns the echo on, on processor 0)
      call read_file(NameParamFile, iComm, IsVerbose=.false.)
      call read_echo_set(.false.)
      if(iProc == 0)then
         call open_file(File=NameParamFile, Status='old', NameCaller=NameSub)
         call close_file(Status='delete', NameCaller=NameSub)
      end if
      call read_init(nLineIn=n_line_read())
      do
         if(.not.read_line()) EXIT
         if(.not.read_command(NameCommand)) CYCLE
         call read_param_dperp(NameCommand)
      end do
      call init_dperp
      ! read_param changes an odd nTheta, and nR if it is less than nProc
      if(nRPerp /= nR .or. nThetaPerp /= nTheta .or. nPhiPerp /= nPhi) &
           call CON_stop(NameSub//': mesh changed by read_param, nR < nProc?')

    end subroutine set_mesh_dperp
    !==========================================================================
  end subroutine test_UniSphere3d
  !============================================================================
  subroutine test_R2Sphere3d

    ! Point source test of the 3D finite volume Dperp solver
    ! solver_fvm_diffuse3d with Dperp = k*r**2 on the whole sphere, on its
    ! own r-theta-phi mesh (from init) with the exponential radial spacing
    ! (ScaleRPerp = Exp).
    !
    ! Setup: deposit the same mass M at the same point on all grids.
    ! Split M over neighboring cell centers with trilinear weights in
    ! (ln(r), theta, phi), and divide each share by its cell volume.
    ! This preserves M and the first moments in those coordinates. Use
    ! the same f at all momenta and Dperp = kDperp*r**2 at each center
    ! (SI, r in m). One call advances to tFinal with stable sub-steps.
    !
    ! Analytic solution: with D = k*r**2 and s = ln(r), d/dr = (1/r)d/ds,
    ! the radial part of div(D grad f) is
    !   (1/r**2) d/dr(r**2*D df/dr) = (k/r**3) d/ds(r**3 df/ds)
    !                               = k*(f_ss + 3*f_s)
    ! and the angular part is (D/r**2)*Lap_S f = k*Lap_S f, where Lap_S
    ! is the Laplacian on the unit sphere, so
    !   df/dt = k*(f_ss + 3*f_s) + k*Lap_S f.
    ! The radial and angular operators commute, so the reference is a
    ! product of their point-source Green functions. The radial part uses
    ! the same reflecting walls at RMin and RMax as the mesh. Let
    ! x=ln(r/RMin), L=ln(RMax/RMin), a=3/2, q_n=n*pi/L. The weighted
    ! eigenfunctions are 1 and exp(-a*x)*(cos(q_n*x)+a/q_n*sin(q_n*x)).
    ! Their squared norms with weight exp(3*x) are (exp(3*L)-1)/3 and
    ! L/2*(1+(a/q_n)**2); their decay rates are zero and k*(q_n**2+a**2).
    ! The radial Green function includes 1/RMin**3 from the volume element.
    ! The angular Green function uses (2*l+1)/(4*pi) times P_l(cos(gamma))
    ! and exp(-k*l*(l+1)*t), where gamma is the angle from the source.
    ! It integrates to one on the sphere. The combined reference conserves
    ! the deposited mass M on the finite domain. sum(fExact*V)/M-1 measures
    ! sampling (cell-center quadrature) error, not mass lost at the walls.
    !
    ! Outputs (on processor 0), as in test_UniSphere3d: a banner, then one
    ! block: the setup (k, t, k*t, nProc, the source point, M = sum(f*V)
    ! at t = 0), a table with one row per mesh: the wall time of the
    ! solver, sum(fExact*V)/M - 1, min f and the two checks of the solver
    ! output (max |f - f(p=1)| and max |DfDt*t - Df|, both 0 up to
    ! round-off); then the table of the relative max, L1 and L2 errors
    ! (the same norms) and the mass error (sum(f*V) - M)/M at tFinal, and
    ! the observed order of convergence from coarse to fine.
    ! Files for each mesh (f, exact f and error):
    !   test_R2Sphere3d_<nTheta>x<nPhi>.out       phi-theta map at rSource,
    !   test_R2Sphere3d_<nTheta>x<nPhi>_r.out     cut at (ThetaSource,PhiSource),
    !   test_R2Sphere3d_<nTheta>x<nPhi>_theta.out cut at (rSource,PhiSource).
    ! Interpolate numerical f to these fixed cuts, without changing the
    ! evaluation of the error norms at the cell centers.
    ! Any number of MPI processors, as in test_UniSphere3d.
    !
    ! Sketch: the base mesh in the plane phi = PhiSource, unrolled (r to
    ! the right, Exp cells uniform in ln(r); theta down; j = 6 to 10 not
    ! drawn). . = cell center; * = the source (rSource, ThetaSource,
    ! PhiSource) = (40 Rs, 52 deg, 185 deg); x = centers that share M =
    ! 1 Rs^3 (2 x 2 here, at each of the 2 phi around PhiSource). The
    ! walls at RMin and RMax reflect; phi is periodic.
    !
    !            RMin = 2 Rs                         RMax = 240 Rs
    !  theta          | 1   2   3   4   5   6   7   8   9  | iR
    !   0 deg         +------------------------------------+ pole
    !                 | .   .   .   .   .   .   .   .   .  |
    !                 |                                    |
    !                 | .   .   .   .   .   .   .   .   .  |
    !                 |                                    |
    !                 | .   .   .   .   .   x   x   .   .  |
    !  52 deg         |                     *              | r = 40 Rs
    !                 | .   .   .   .   .   x   x   .   .  |
    !                 |                                    |
    !                 | .   .   .   .   .   .   .   .   .  |
    !                 |                                    |
    !                 :                                    :
    ! 180 deg         +------------------------------------+ pole
    !                   D = kDperp*r**2 at the centers, growing with r
    !                   ----------------------------------->
    !
    ! One call of the solver from t = 0 to tFinal = 5 s on the meshes
    ! 9 x 10 x 18 (drawn), 18 x 20 x 36 and 36 x 40 x 72. Compared at
    ! tFinal: f and the exact f at all centers (max, L1 and L2 errors,
    ! mass error); plots on the shell r = rSource and along r and theta
    ! through *.

    ! Units: lengths in Rs (the unit of the mesh in the #DIFFUSIONPERP
    ! command), angles in deg, time in s and kDperp in 1/s. The solver
    ! works in SI units: Dperp = kDperp*r**2 [m^2/s] with r in m.
    ! Final time and coefficient: k*t = 0.2, with an angular spread
    ! of about 36 deg.
    real, parameter:: tFinal = 5.0, kDperp = 0.04
    ! Meshes: whole sphere, Exp radial spacing from RMin to RMax. The base
    ! mesh nR x nTheta x nPhi is refined twice by 2 in all 3 directions:
    ! 9 x 10 x 18, 18 x 20 x 36 and 36 x 40 x 72, as in the report.
    real, parameter:: RMin = 2.0, RMax = 240.0
    integer, parameter:: nLevel = 3, nCellBase_D(3) = [9, 10, 18]
    ! Interior source point and fixed total mass in Rs^3 (f is dimensionless).
    real, parameter:: rSource = 40.0, ThetaSource = 52.0, PhiSource = 185.0
    real, parameter:: MassSource = 1.0

    ! Relative max, L1, L2 and mass errors on each mesh
    real:: Error_VI(4,nLevel)
    integer:: iLevel
    ! Title of the banner
    character(len=*), parameter:: NameTitle = 'test_R2Sphere3d: '// &
         'point source, Dperp = k*r**2'
    character(len=*), parameter:: NameSub = 'test_R2Sphere3d'
    !--------------------------------------------------------------------------
    ! Banner, the setup (the same for all meshes) and the header of the
    ! table of checks (run_R2Sphere3d writes one row per mesh)
    if(iProc == 0)then
       write(*,'(/,4x,a,/,4x,a)') NameTitle, repeat('-', len(NameTitle))
       write(*,'(a,f7.4,a,f6.2,a,f6.3,a,i0)') ' Dperp = k*r**2 with k =', &
            kDperp, ' 1/s, t =', tFinal, ' s, k*t =', kDperp*tFinal, &
            ', nProc = ', nProc
       write(*,'(4(a,f0.1),a)') ' fixed source: r = ', rSource, &
            ' Rs, theta = ', ThetaSource, ', phi = ', PhiSource, &
            ' deg, M = ', MassSource, ' Rs^3 (weighted deposition)'
       write(*,'(a)') '   nR nTheta  nPhi wall[s] sum(fExV)/M-1      min f'// &
            ' max|f-f(p=1)| max|DfDt*t-Df|'
    end if

    ! Unit conversion: Io2Si_V(UnitX_) = Rs [m]
    call init_unit
    ! No field lines in this test (init_dperp allocates DPerp_CB with nLine)
    nLine = 0

    do iLevel = 1, nLevel
       call run_R2Sphere3d(2**(iLevel-1)*nCellBase_D, Error_VI(:,iLevel))
    end do

    if(iProc /= 0) RETURN
    write(*,'(a)') NameSub//': relative errors at t = tFinal'
    write(*,'(a)') '   nR nTheta  nPhi   max error    L1 error    L2 error'// &
         '  mass error'
    do iLevel = 1, nLevel
       write(*,'(i5,i7,i6,4es12.4)') 2**(iLevel-1)*nCellBase_D, &
            Error_VI(:,iLevel)
    end do
    write(*,'(a,3f12.2)') ' p: coarse to fine', &
         log(Error_VI(1:3,1)/Error_VI(1:3,nLevel))/log(real(2**(nLevel-1)))

  contains
    !==========================================================================
    subroutine run_R2Sphere3d(nCell_D, Error_V)

      ! One mesh of the test with nCell_D = (nR, nTheta, nPhi) cells. Set
      ! the mesh, f and Dperp, call the solver to tFinal, compare with the
      ! exact solution, print the results and save the plot files

      integer, intent(in):: nCell_D(3)
      ! Relative max, L1 and L2 errors and (sum(f*V) - M)/M at tFinal
      real,    intent(out):: Error_V(4)

      ! Shells of this processor: the same split as in init_dperp
      integer:: iRStart, iREnd, nRChunk, nRExtra
      ! Fixed source r [m], theta and phi [rad], and total mass [m^3].
      real:: r0, Theta0, Phi0, Mass0
      ! Lower center and two interpolation weights for each coordinate
      integer:: iRLo, iThetaLo, iPhiLo, iS, jS, kS
      real:: WeightR_I(2), WeightTheta_I(2), WeightPhi_I(2)
      ! f on the shells of this processor at all momenta (with the ghost
      ! momenta 0 and nP+1), df/dt from the solver (averaged over its
      ! sub-steps), and Dperp on all shells (input of the solver)
      real, allocatable:: Distr_4D(:,:,:,:), DfDt_4D(:,:,:,:), &
           Dperp_4D(:,:,:,:), Distr0_III(:,:,:)
      ! Sums over the cells of each shell, zero for the shells of the other
      ! processors (so the sums do not depend on nProc): sum(f*V) at t = 0
      ! and t = tFinal, sum(|f - fExact|*V), sum(fExact*V),
      ! sum((f - fExact)**2*V) and sum(fExact**2*V)
      integer, parameter:: nSum = 6
      real, allocatable:: Sum_VI(:,:)
      real:: Sum_V(nSum)
      ! Max |f - fExact|, max fExact, max |f - f(p=1)| over the momenta,
      ! max |DfDt*t - (f - f(t=0))| (DfDt*t is the change of f), and min f
      ! over all cells and momenta
      real:: Max_I(4), DistrMin
      ! Plot data: f, fExact and f - fExact at the fixed source radius,
      ! along r and along theta through the prescribed source
      real, allocatable:: Plot_VII(:,:,:), PlotR_VI(:,:), PlotTheta_VI(:,:)
      ! Exact, numerical and initial f and volume of a cell, Rs [m],
      ! wall time [s]
      real:: Exact, Distr, Distr0, Volume, Rs, CpuTime
      integer:: i, j, k
      character(len=60):: NameFile
      ! Only the commented-out mesh line used NameSub (unused parameter)
      ! character(len=*), parameter:: NameSub = 'run_R2Sphere3d'
      !------------------------------------------------------------------------
      call set_mesh_dperp_r2(nCell_D(1), nCell_D(2), nCell_D(3))

      ! Shells of this processor: the first mod(nRPerp,nProc) processors
      ! have one more (as iRPerpStart_I and iRPerpEnd_I in init_dperp)
      nRChunk = nRPerp/nProc
      nRExtra = mod(nRPerp, nProc)
      iRStart = iProc*nRChunk + min(iProc, nRExtra) + 1
      iREnd   = iRStart + nRChunk - 1
      if(iProc < nRExtra) iREnd = iREnd + 1

      ! Bracket the fixed physical source between adjacent centers.
      Rs = Io2Si_V(UnitX_)
      r0 = rSource*Rs
      Theta0 = ThetaSource*cDegToRad
      Phi0 = PhiSource*cDegToRad
      Mass0 = MassSource*Rs**3
      call bracket_r2_source(log(RPerp_C/r0), 0.0, iRLo, WeightR_I)
      call bracket_r2_source(ThetaPerp_C, Theta0, iThetaLo, WeightTheta_I)
      call bracket_r2_source(PhiPerp_C, Phi0, iPhiLo, WeightPhi_I)

      ! Dperp = k*r**2 [m^2/s] at the cell centers of all shells (input of
      ! the solver), the same at all momenta
      allocate(Dperp_4D(nP,nPhiPerp,nThetaPerp,nRPerp))
      do i = 1, nRPerp
         Dperp_4D(:,:,:,i) = kDperp*RPerp_C(i)**2
      end do

      ! Initial f on the shells of this processor (all momenta)
      allocate(Distr_4D(0:nP+1,nPhiPerp,nThetaPerp,iRStart:iREnd), &
           DfDt_4D(0:nP+1,nPhiPerp,nThetaPerp,iRStart:iREnd))
      Distr_4D = 0.0
      do iS = 1, 2
         i = iRLo + iS - 1
         if(i < iRStart .or. i > iREnd) CYCLE
         do jS = 1, 2; do kS = 1, 2
            j = iThetaLo + jS - 1
            k = iPhiLo + kS - 1
            Distr_4D(:,k,j,i) = Mass0/Volume_CB(k,j,i) &
                 *WeightR_I(iS)*WeightTheta_I(jS)*WeightPhi_I(kS)
         end do; end do
      end do
      allocate(Distr0_III(nPhiPerp,nThetaPerp,iRStart:iREnd))
      Distr0_III = Distr_4D(1,:,:,:)

      ! Number of particles at t = 0 (= Mass0)
      allocate(Sum_VI(nSum,nRPerp))
      Sum_VI = 0.0
      do i = iRStart, iREnd
         Sum_VI(1,i) = sum(Distr_4D(1,:,:,i)*Volume_CB(:,:,i))
      end do

      ! Advance f to tFinal with the solver (time accurate mode)
      call MPI_barrier(iComm, iError)
      CpuTime = MPI_wtime()
      call solver_fvm_diffuse3d(Dperp_4D, iRStart, iREnd, .false., &
           tFinal, Distr_4D, DfDt_4D)
      CpuTime = MPI_wtime() - CpuTime

      ! Compare with the exact solution on the shells of this processor.
      ! All momenta have the same f; check it and use p = 1. Check that
      ! the df/dt returned by the solver (averaged over its sub-steps)
      ! times tFinal is the change of f.
      Max_I = 0.0
      DistrMin = huge(1.0)
      do i = iRStart, iREnd; do j = 1, nThetaPerp; do k = 1, nPhiPerp
         Exact  = exact_distr_r2(RPerp_C(i), ThetaPerp_C(j), PhiPerp_C(k), &
              r0, Theta0, Phi0, Mass0)
         Distr  = Distr_4D(1,k,j,i)
         Volume = Volume_CB(k,j,i)
         Distr0 = Distr0_III(k,j,i)
         Sum_VI(2:nSum,i) = Sum_VI(2:nSum,i) + Volume*[Distr, &
              abs(Distr - Exact), Exact, (Distr - Exact)**2, Exact**2]
         Max_I(1) = max(Max_I(1), abs(Distr - Exact))
         Max_I(2) = max(Max_I(2), Exact)
         Max_I(3) = max(Max_I(3), maxval(abs(Distr_4D(1:nP,k,j,i) - Distr)))
         Max_I(4) = max(Max_I(4), maxval(abs(DfDt_4D(1:nP,k,j,i)*tFinal &
              - (Distr_4D(1:nP,k,j,i) - Distr0))))
         DistrMin = min(DistrMin, minval(Distr_4D(1:nP,k,j,i)))
      end do; end do; end do
      ! Collect the sums of all shells and add them up in the same order on
      ! every processor; collect the extrema
      call MPI_allreduce(MPI_IN_PLACE, Sum_VI, nSum*nRPerp, MPI_REAL, &
           MPI_SUM, iComm, iError)
      Sum_V = 0.0
      do i = 1, nRPerp
         Sum_V = Sum_V + Sum_VI(:,i)
      end do
      call MPI_allreduce(MPI_IN_PLACE, Max_I, 4, MPI_REAL, MPI_MAX, &
           iComm, iError)
      call MPI_allreduce(MPI_IN_PLACE, DistrMin, 1, MPI_REAL, MPI_MIN, &
           iComm, iError)
      if(abs(Sum_V(1)/Mass0 - 1.0) > 64*epsilon(1.0)) &
           call CON_stop(NameSub//': initial deposition does not sum to M')
      ! Relative errors as in test_UniSphere3d: max |f - fExact|/max
      ! fExact, the L1 error over the L1 norm of fExact and the same for L2
      ! (sums weighted by the volume); relative mass error at tFinal
      Error_V(1) = Max_I(1)/Max_I(2)
      Error_V(2) = Sum_V(3)/Sum_V(4)
      Error_V(3) = sqrt(Sum_V(5)/Sum_V(6))
      Error_V(4) = (Sum_V(2) - Mass0)/Mass0

      if(iProc == 0)then
         ! One row of the table of checks (header in test_R2Sphere3d): the
         ! mesh, the wall time of the solver, sum(fExact*V)/M - 1, min f,
         ! max |f - f(p=1)| and max |DfDt*t - Df|
         write(*,'(i5,i7,i6,f8.3,es14.3,es11.3,es14.3,es15.3)') nRPerp, &
              nThetaPerp, nPhiPerp, CpuTime, Sum_V(4)/Mass0 - 1, DistrMin, &
              Max_I(3:4)


      end if

      ! Collect the numerical cuts in the same physical locations on
      ! all grids. Each rank contributes only its own radial shells.
      allocate(Plot_VII(3,nPhiPerp,nThetaPerp), PlotR_VI(3,nRPerp), &
           PlotTheta_VI(3,nThetaPerp))
      Plot_VII = 0.0; PlotR_VI = 0.0
      do iS = 1, 2
         i = iRLo + iS - 1
         if(i < iRStart .or. i > iREnd) CYCLE
         Plot_VII(1,:,:) = Plot_VII(1,:,:) + WeightR_I(iS)*Distr_4D(1,:,:,i)
      end do
      do i = iRStart, iREnd
         Distr = 0.0
         do jS = 1, 2; do kS = 1, 2
            j = iThetaLo + jS - 1
            k = iPhiLo + kS - 1
            Distr = Distr + WeightTheta_I(jS)*WeightPhi_I(kS)*Distr_4D(1,k,j,i)
         end do; end do
         Exact = exact_distr_r2(RPerp_C(i), Theta0, Phi0, &
              r0, Theta0, Phi0, Mass0)
         PlotR_VI(:,i) = [Distr, Exact, Distr - Exact]
      end do
      call MPI_allreduce(MPI_IN_PLACE, Plot_VII, size(Plot_VII), MPI_REAL, &
           MPI_SUM, iComm, iError)
      call MPI_allreduce(MPI_IN_PLACE, PlotR_VI, size(PlotR_VI), MPI_REAL, &
           MPI_SUM, iComm, iError)
      if(iProc == 0)then
         do j = 1, nThetaPerp
            do k = 1, nPhiPerp
               Exact = exact_distr_r2(r0, ThetaPerp_C(j), PhiPerp_C(k), &
                    r0, Theta0, Phi0, Mass0)
               Plot_VII(2:3,k,j) = [Exact, Plot_VII(1,k,j) - Exact]
            end do
            Distr = dot_product(WeightPhi_I, Plot_VII(1,iPhiLo:iPhiLo+1,j))
            Exact = exact_distr_r2(r0, ThetaPerp_C(j), Phi0, &
                 r0, Theta0, Phi0, Mass0)
            PlotTheta_VI(:,j) = [Distr, Exact, Distr - Exact]
         end do
      end if

      if(iProc == 0)then
         write(NameFile,'(a,i0,a,i0)') 'test_R2Sphere3d_', &
              nThetaPerp, 'x', nPhiPerp
         call save_plot_file(NameFile=trim(NameFile)//'.out', &
              TypeFileIn='ascii', TimeIn=tFinal, nStepIn=1, &
              StringHeaderIn='test_R2Sphere3d: f, exact f and '// &
              'f - exact f on the source shell, angles in deg', &
              NameVarIn='Phi Theta f fExact Error rShell kDperp', &
              ParamIn_I=[r0/Rs, kDperp], &
              Coord1In_I=PhiPerp_C*cRadToDeg, &
              Coord2In_I=ThetaPerp_C*cRadToDeg, VarIn_VII=Plot_VII)
         call save_plot_file(NameFile=trim(NameFile)//'_r.out', &
              TypeFileIn='ascii', TimeIn=tFinal, nStepIn=1, &
              StringHeaderIn='test_R2Sphere3d: f, exact f and '// &
              'f - exact f along r through the source, r in Rs', &
              NameVarIn='r f fExact Error Theta Phi kDperp', &
              ParamIn_I=[Theta0*cRadToDeg, Phi0*cRadToDeg, kDperp], &
              Coord1In_I=RPerp_C/Rs, VarIn_VI=PlotR_VI)
         call save_plot_file(NameFile=trim(NameFile)//'_theta.out', &
              TypeFileIn='ascii', TimeIn=tFinal, nStepIn=1, &
              StringHeaderIn='test_R2Sphere3d: f, exact f and '// &
              'f - exact f along theta through the source, theta in deg', &
              NameVarIn='Theta f fExact Error rShell Phi kDperp', &
              ParamIn_I=[r0/Rs, Phi0*cRadToDeg, kDperp], &
              Coord1In_I=ThetaPerp_C*cRadToDeg, VarIn_VI=PlotTheta_VI)
      end if

      deallocate(Dperp_4D, Distr_4D, DfDt_4D, Distr0_III, Sum_VI, &
           Plot_VII, PlotR_VI, PlotTheta_VI)

    end subroutine run_R2Sphere3d
    !==========================================================================
    subroutine bracket_r2_source(Center_I, Target, iLo, Weight_I)

      ! This test uses an interior source, away from the longitude seam.
      real, intent(in):: Center_I(:), Target
      integer, intent(out):: iLo
      real, intent(out):: Weight_I(2)
      integer:: n
      !------------------------------------------------------------------------
      n = size(Center_I)
      if(n < 2) call CON_stop(NameSub//': need two centers per coordinate')
      if(Target < Center_I(1) .or. Target > Center_I(n)) &
           call CON_stop(NameSub//': source is outside the center grid')
      iLo = min(n-1, count(Center_I <= Target))
      Weight_I(2) = (Target - Center_I(iLo))/(Center_I(iLo+1) - Center_I(iLo))
      Weight_I(1) = 1.0 - Weight_I(2)

    end subroutine bracket_r2_source
    !==========================================================================
    real function exact_distr_r2(r, Theta, Phi, r0, Theta0, Phi0, Mass0)

      ! Exact f at the point (r [m], Theta, Phi [rad]) at t = tFinal for
      ! the point source of Mass0 particles at (r0, Theta0, Phi0):
      ! Mass0*radial_reflecting(r, r0, k*t)*K(gamma), see test_R2Sphere3d

      real, intent(in):: r, Theta, Phi, r0, Theta0, Phi0, Mass0

      ! k*t, cos(gamma), Legendre polynomials P_(l-1), P_l and P_(l+1),
      ! exp(-l(l+1)*k*t), and K(gamma) times 4*pi
      real:: kt, CosGamma, LegendreMinus, Legendre, LegendrePlus, Decay, &
           SumK
      integer:: l
      !------------------------------------------------------------------------
      kt = kDperp*tFinal
      ! Angle gamma between the point and the source point (from r = 0)
      CosGamma = max(-1.0, min(1.0, cos(Theta)*cos(Theta0) &
           + sin(Theta)*sin(Theta0)*cos(Phi - Phi0)))
      ! Sum of (2l+1)*P_l(cos gamma)*exp(-l(l+1)*k*t) over l, with P_0 = 1,
      ! P_1 = x and (l+1)*P_(l+1) = (2l+1)*x*P_l - l*P_(l-1), up to the
      ! first l with exp(-l(l+1)*k*t) < 1e-16
      SumK = 0.0
      LegendreMinus = 0.0
      Legendre = 1.0
      l = 0
      do
         Decay = exp(-l*(l+1)*kt)
         if(Decay < 1e-16) EXIT
         SumK = SumK + (2*l+1)*Legendre*Decay
         LegendrePlus = ((2*l+1)*CosGamma*Legendre - l*LegendreMinus)/(l+1)
         LegendreMinus = Legendre
         Legendre = LegendrePlus
         l = l + 1
      end do
      exact_distr_r2 = Mass0*radial_reflecting(r,r0,kt)*SumK/(4*cPi)

    end function exact_distr_r2

    real function radial_reflecting(r, r0, kt)
      ! k*(d_xx + 3*d_x) on x=ln(r/rmin), Neumann walls. Weight r^3 dx.
      real, intent(in):: r, r0, kt
      real, parameter:: a = 1.5, span = log(RMax/RMin)
      real:: rMinSi, x, x0, q, decay, norm, uu, uu0
      integer:: n
      rMinSi = RMin*Io2Si_V(UnitX_)
      x = log(r/rMinSi); x0 = log(r0/rMinSi)
      radial_reflecting = 3.0/(exp(3.0*span)-1.0)
      do n = 1, 200
         q = n*cPi/span
         decay = exp(-(q*q+a*a)*kt)
         if(decay < 1e-20) exit
         uu = exp(-a*x)*(cos(q*x)+(a/q)*sin(q*x))
         uu0 = exp(-a*x0)*(cos(q*x0)+(a/q)*sin(q*x0))
         norm = 0.5*span*(1.0+(a/q)**2)
         radial_reflecting = radial_reflecting + uu*uu0*decay/norm
      end do
      radial_reflecting = radial_reflecting/rMinSi**3
    end function radial_reflecting
    !==========================================================================
    subroutine set_mesh_dperp_r2(nR, nTheta, nPhi)

      ! Make the mesh of the solver with its own interfaces, as
      ! set_mesh_dperp of test_UniSphere3d, but with the exponential
      ! radial spacing (ScaleRPerp = Exp) from RMin to RMax: the
      ! #DIFFUSIONPERP command (see PARAM.XML) is written into a file, read
      ! and broadcast by ModReadParam and passed to read_param of
      ! SP_ModPerpDiffusion; then init_dperp makes the mesh, its face areas
      ! and cell volumes. The file is deleted after reading.

      integer, intent(in):: nR, nTheta, nPhi

      character(len=*), parameter:: NameParamFile = 'test_dperp_PARAM.in'
      character(len=*), parameter:: StringTab = char(9)//char(9)//char(9)
      character(len=lStringLine):: NameCommand
      character(len=*), parameter:: NameSub = 'set_mesh_dperp_r2'
      !------------------------------------------------------------------------
      if(iProc == 0)then
         call open_file(File=NameParamFile, NameCaller=NameSub)
         write(UnitTmp_,'(a)')      '#DIFFUSIONPERP'
         write(UnitTmp_,'(a)')      'T'//StringTab//'UseDiffusionPerp'
         write(UnitTmp_,'(a)')      'UseDPerpRatio'//StringTab//'TypeDPerp'
         write(UnitTmp_,'(a)')      '0.01'//StringTab//'DPerpRatio'
         write(UnitTmp_,'(i0,a)')   nR, StringTab//'nRPerp'
         write(UnitTmp_,'(f0.2,a)') RMin, StringTab//'RMinPerp'
         write(UnitTmp_,'(f0.2,a)') RMax, StringTab//'RMaxPerp'
         write(UnitTmp_,'(a)')      'Exp'//StringTab//'ScaleRPerp'
         write(UnitTmp_,'(i0,a)')   nTheta, StringTab//'nThetaPerp'
         write(UnitTmp_,'(i0,a)')   nPhi, StringTab//'nPhiPerp'
         ! F: T prints the sub-step and positivity diagnostics of
         ! solver_fvm_diffuse3d at every call; set T to debug
         write(UnitTmp_,'(a)')      'F'//StringTab//'DoTestDPerp'
         call close_file(NameCaller=NameSub)
      end if
      ! Quiet: no 'read and broadcast' line, and no echo of the
      ! parameters (read_file turns the echo on, on processor 0)
      call read_file(NameParamFile, iComm, IsVerbose=.false.)
      call read_echo_set(.false.)
      if(iProc == 0)then
         call open_file(File=NameParamFile, Status='old', NameCaller=NameSub)
         call close_file(Status='delete', NameCaller=NameSub)
      end if
      call read_init(nLineIn=n_line_read())
      do
         if(.not.read_line()) EXIT
         if(.not.read_command(NameCommand)) CYCLE
         call read_param_dperp(NameCommand)
      end do
      call init_dperp
      ! read_param changes an odd nTheta, and nR if it is less than nProc
      if(nRPerp /= nR .or. nThetaPerp /= nTheta .or. nPhiPerp /= nPhi) &
           call CON_stop(NameSub// &
           ': mesh changed by read_param (odd nTheta or nR < nProc?)')

    end subroutine set_mesh_dperp_r2
    !==========================================================================
  end subroutine test_R2Sphere3d
  !============================================================================
  subroutine test_Line2Sphere3d

    ! Test of the coupled solvers of a run: diffusion along the field lines
    ! (Dpara) and the 3D finite volume Dperp solver on the uniform
    ! r-theta-phi mesh, coupled in each time step as in the time-accurate
    ! advance of SP_ModAdvance (src/ModAdvance.f90):
    !   1. on each line of this processor: apply the boundary conditions,
    !      then call advance_reflecting_test_line (implicit Dpara along the
    !      line; a run calls diffuse_distribution here).
    !      The test background is static, so there is no advection step.
    !   2. diffuseperp_distribution: f on the lines is interpolated to the
    !      mesh (intersections of the lines with the shells, triangulation
    !      of each shell), solver_fvm_diffuse3d advances the mesh f with
    !      Dperp, and the change of f is interpolated back and applied on
    !      the line nodes.
    ! The test calls these routines in this order; it has no copy of the
    ! step 2 routines.
    ! It does not call advance itself: advance gets Dpara from
    ! set_diffusion_coef, which computes it from the turbulence (growing as
    ! p**(1/3)*v with the momentum), so the test sets the arrays filled by
    ! set_diffusion_coef on each line before the line solver instead.
    !
    ! Setup (lengths in Rs, angles in deg, time in s, k in 1/s; the
    ! solvers use SI units, D = k*r**2 [m^2/s] with r in m):
    ! - Lines: straight radial lines from RMin = 2 to RMax = 240 through
    !   the cell centers of a lat-lon partition of the sphere, nThetaLine
    !   rows in theta (colatitude, row 1 at the north pole) and nPhiLine
    !   columns in phi, numbered and split between the processors as in a
    !   run (ilineall_to_lon_lat and init of SP_ModGrid), with nNode nodes
    !   per line uniform in ln(r) and B = B0*(RMin/r)**2, so that the
    !   diffusion along a line is the radial part of the 3D diffusion.
    !   Base: 18 x 36 lines (10 deg) with 36 nodes; refined: 36 x 72 lines
    !   (5 deg) with 72 nodes. The background (MhData_VIB) is constant.
    ! - Mesh: as in test_R2Sphere3d, 9 x 10 x 18 cells for the base lines
    !   and 18 x 20 x 36 for the refined lines (Exp in r, 2 to 240 Rs).
    ! - Coefficients, the same at all momenta: Dpara = kDpara*r**2 is
    !   split with DPerpRatio (#DIFFUSIONPERP): the line solver gets
    !   Dpara*(1 - DPerpRatio) (DInnerSi_II times DOuterSi_I = B) and the
    !   mesh gets Dperp = DPerpRatio*Dpara (DPerp_CB on the line nodes), so
    !   the total radial diffusion is Dpara (set_diffusion_coef would give
    !   the mesh DPerpRatio*(1 - DPerpRatio)*Dpara). Three cases:
    !     coupled:    kDpara = kPara = 0.04, DPerpRatio = kPerp/kPara = 0.5
    !                 (Dperp = kPerp*r**2 with kPerp = 0.02),
    !     Dpara only: kDpara = kPara, DPerpRatio = 0 (Dperp = 0),
    !     Dperp only: kDpara = kPerp, DPerpRatio = 1 (line Dpara = 0).
    !   No other terms: the background does not change (no advection, no
    !   adiabatic terms) and nMu = 1 (no focusing, no scattering).
    ! - Boundary conditions: the test-local line solver and the mesh
    !   have zero flux at their radial walls. The momentum BC is float.
    ! - Time: nStep coupled steps of Dt = tFinal/nStep with tFinal = 5 s:
    !   5 steps (Dt = 1 s) with the base lines and 20 steps with the
    !   refined lines (the line solver is first order in time). The line
    !   solver makes one step of Dt per coupled step (no advection, so no
    !   CFL limit); solver_fvm_diffuse3d makes its own stable sub-steps
    !   (printed if DoTestDPerp is T in set_param_line).
    !
    ! Exact solution: in x = ln(r/RMin) the 3D operator is
    !   kR*(f_xx + 3*f_x) + kA*Lap_S f
    ! with kR = kDpara (lines and mesh) and kA = DPerpRatio*kDpara (mesh).
    ! Use the finite-shell radial and spherical angular kernels of
    ! test_R2Sphere3d; the radial kernel satisfies the reflecting walls.
    ! All cases start at TauR = 0.05 and TauA = 0.025, then accumulate
    ! kR*tFinal and kA*tFinal respectively. Source: 40 Rs, 52 deg, 185 deg.
    ! Normalize to 1 near the initial peak. Sample the same initial f at
    ! each momentum and floor the round-off-level tail at DistrFloor.
    ! Changes in the sampled exact sum reflect the node quadrature, not
    ! flux across the walls.
    !
    ! Outputs (on processor 0), as in test_UniSphere3d: a banner, then one
    ! block: the setup (the base lines and mesh, nProc, the source point,
    ! tFinal, TauR and TauA of f(t0), M0 = sum(f*V) at t0, and for each
    ! case the Dpara of the lines and Dperp over r**2 and TauR and TauA at
    ! t0 + tFinal), a table with one row per case and set of lines: nNode,
    ! the number of steps, the wall time of the steps, the number of lines
    ! in use, sum(fExact*V)/M0 - 1, min f and max |f(p) - f(p=1)| over the
    ! momenta; then the table of the relative max, L1 and L2 errors over
    ! all line nodes at t0 + tFinal: max |f - fExact|/max fExact and the
    ! sums of |f - fExact| and (f - fExact)**2 over those of fExact and
    ! fExact**2, weighted by the volume V = r**3*dln(r)*dOmega of each node
    ! (half at the line ends; dOmega of the lat-lon cell of the line), and
    ! the relative change of sum(f*V), with the orders of convergence
    ! (base -> refined). Files for the coupled case (f, exact f and error):
    !   test_Line2Sphere3d_<nThetaLine>x<nPhiLine>.out       phi-theta map
    !                                        at the node nearest to rc,
    !   test_Line2Sphere3d_<nThetaLine>x<nPhiLine>_r.out     along the line
    !                                        nearest to the source,
    !   test_Line2Sphere3d_<nThetaLine>x<nPhiLine>_theta.out along theta at
    !                                        the phi and node of the above.
    ! Any number of MPI processors up to the number of lines: the sums are
    ! made per line, the plots are collected on processor 0, and f does
    ! not depend on nProc.
    !
    ! Memory: as in a run, the line arrays (MhData_VIB, State_VIB,
    ! Distribution_CB, DPerp_CB and the time step of
    ! diffuseperp_distribution) have nVertexMax = 20000 nodes per line,
    ! 52 MB per line. init_stand_alone and the init routines of
    ! SP_ModDistribution and SP_ModPerpDiffusion would fill all of them
    ! (135 GB for 36 x 72 lines), so the test calls these init routines
    ! with nLine = 0 and allocates the line arrays with the same shapes. It
    ! sets the nodes in use only; the memory of the others is not touched.
    !
    ! Sketch: the base lines in a plane phi = const, unrolled (r to the
    ! right, uniform in ln(r); theta down). o = node (nNode = 36 per
    ! line, uniform in ln(r)); dotted: the shells r = RPerp_C(iR) of
    ! the 9 x 10 x 18 mesh; * = a line meets a shell (Step 1 of
    ! diffuseperp_distribution):
    !
    !     RMin = 2 Rs                                           RMax = 240 Rs
    ! theta       iR =   1               2               3    ...     9
    !    5 deg o---o---o-*-o---o---o---o-*-o---o---o---o-*--- ... --o-*-o---o
    !          |         .               .               .            .     |
    !   15 deg o---o---o-*-o---o---o---o-*-o---o---o---o-*--- ... --o-*-o---o
    !          |         .               .               .            .     |
    !   25 deg o---o---o-*-o---o---o---o-*-o---o---o---o-*--- ... --o-*-o---o
    !     :    |         .               .               .            .     |
    !          RMin wall                                            RMax wall
    !
    ! One coupled step of Dt, in the order of advance:
    !
    !   o lines --- 1 ---> o lines --- 2 ---> x mesh --- 2 ---> o lines
    !
    !   1: advance_reflecting_test_line on each line of this processor,
    !      D = (1 - DPerpRatio)*Dpara along the line
    !   2: diffuseperp_distribution on all processors: f to the mesh,
    !      solver_fvm_diffuse3d with Dperp = DPerpRatio*Dpara in r,
    !      theta and phi, and the change of f back to the line nodes
    !
    ! Cases (D/r**2 in 1/s)    1: lines   2: mesh   exact: kR     kA
    !   coupled                  0.02       0.02           0.04   0.02
    !   Dpara only               0.04       0              0.04   0
    !   Dperp only               0          0.02           0.02   0.02

    use SP_ModSize, ONLY: nVertexMax
    use SP_ModGrid, ONLY: nLat, nLon, nLineAll, iLineAll0, nMu, &
         nVertex_B, Used_B, MhData_VIB, State_VIB, LagrID_, X_, Z_, Rho_, &
         Bx_, Bz_, nMhData, nVar, R_, B_, D_, NoShock_, &
         ilineall_to_lon_lat, get_other_state_var
    use SP_ModDistribution, ONLY: init_dist => init, &
         read_param_dist => read_param, Distribution_CB, IsDistNeg, &
         check_dist_neg
    use SP_ModBc, ONLY: read_param_bc => read_param, set_momentum_bc
    use SP_ModDiffusion, ONLY: DInnerSi_II, DOuterSi_I, UseDiffusion
    use SP_ModTurbulence, ONLY: DPerp_CB
    use SP_ModPerpDiffusion, ONLY: diffuseperp_distribution, DPerpRatio

    ! Coefficients [1/s] of the coupled case, start time t0 [s] with
    ! kPara*t0 = 0.05, and the run time [s]
    real, parameter:: kPara = 0.04, kPerp = 0.02, tStart = 0.05/kPara, &
         tFinal = 5.0
    ! Lines from RMin to RMax [Rs]
    real, parameter:: RMin = 2.0, RMax = 240.0
    ! Base lines: nodes per line, rows in theta, columns in phi; the
    ! refined lines have twice as many of each
    integer, parameter:: nNodeBase = 36, nThetaLineBase = 18, &
         nPhiLineBase = 36
    ! Base mesh nR x nTheta x nPhi (as test_R2Sphere3d), refined by 2
    integer, parameter:: nCellBase_D(3) = [9, 10, 18]
    ! Coupled steps for the base and the refined lines
    integer, parameter:: nStep_I(2) = [5, 20]
    ! Source point: r [Rs], theta (colatitude) and phi [deg]
    real, parameter:: rSource = 40.0, ThetaSource = 52.0, PhiSource = 185.0
    ! Cases: names, kDpara and DPerpRatio
    integer, parameter:: nCase = 3
    character(len=10), parameter:: NameCase_I(nCase) = &
         ['coupled   ', 'Dpara only', 'Dperp only']
    real, parameter:: kDpara_I(nCase) = [kPara, kPara, kPerp]
    real, parameter:: DPerpRatio_I(nCase) = [kPerp/kPara, 0.0, 1.0]
    ! Background along the lines at RMin: B [T] and density [m^-3]
    real, parameter:: B0 = 1e-5, Rho0 = 1e10
    ! Floor of the initial f, where the far-tail Legendre sum can be
    ! negative due to round-off.
    real, parameter:: DistrFloor = 1e-100

    ! Number of particles M of the exact solution
    real:: Mass
    ! Lines of the current run: nodes per line, rows and columns, and the
    ! distance of the nodes in ln(r)
    integer:: nNode, nThetaLine, nPhiLine
    real:: dLogNode
    ! The test has allocated the line arrays (pointers of SP_ModGrid)
    logical:: IsLineAllocated
    ! Relative max, L1, L2 errors and the relative change of sum(f*V) for
    ! each case on the base and refined lines
    real:: Error_VII(4,nCase,2)
    integer:: iCase, iLevel
    ! Title of the banner
    character(len=*), parameter:: NameTitle = 'test_Line2Sphere3d: '// &
         'radial lines + mesh'
    character(len=*), parameter:: NameSub = 'test_Line2Sphere3d'
    !--------------------------------------------------------------------------
    ! Banner, the setup (the same for all runs), the cases and the header
    ! of the table of checks (run_Line2Sphere3d writes one row per run)
    if(iProc == 0)then
       write(*,'(/,4x,a,/,4x,a)') NameTitle, repeat('-', len(NameTitle))
       write(*,'(7(a,i0))') ' lines ', nThetaLineBase, ' x ', &
            nPhiLineBase, ' with ', nNodeBase, ' nodes, mesh ', &
            nCellBase_D(1), ' x ', nCellBase_D(2), ' x ', nCellBase_D(3), &
            '; refined 2x in all; nProc = ', nProc
       write(*,'(3(a,f0.1),a,f0.2,a)') ' source point r = ', rSource, &
            ' Rs, theta = ', ThetaSource, ', phi = ', PhiSource, &
            ' deg, tFinal = ', tFinal, ' s'
       write(*,'(a,2f8.4,a)') ' f(t0) = exact f (peak 1) at TauR, TauA =', &
            kPara*tStart, kPerp*tStart, '; M0 = sum(f(t0)*V)'
       ! Each case: the Dpara of the lines and Dperp (as in
       ! run_Line2Sphere3d) over r**2, TauR and TauA at t0 + tFinal
       write(*,'(a)') ' case       line Dpara/r**2, Dperp/r**2 [1/s], '// &
            'TauR, TauA at t0 + tFinal'
       do iCase = 1, nCase
          write(*,'(1x,a,4f8.4)') NameCase_I(iCase), &
               (1 - DPerpRatio_I(iCase))*kDpara_I(iCase), &
               DPerpRatio_I(iCase)*kDpara_I(iCase), &
               kPara*tStart + kDpara_I(iCase)*tFinal, &
               kPerp*tStart + DPerpRatio_I(iCase)*kDpara_I(iCase)*tFinal
       end do
       write(*,'(a)') ' case       nNode nStep wall[s] lines '// &
            'sum(fExV)/M0-1       min f max|f-f(p=1)|'
    end if

    ! Unit conversion: Io2Si_V(UnitX_) = Rs [m]
    call init_unit
    IsLineAllocated = .false.
    ! Normalize the exact f at t0 to 1 near its peak, at
    ! r = rc*exp(-3*TauR) and gamma = 0.
    Mass = 1.0
    Mass = 1.0/exact_line(rSource*exp(-3*kPara*tStart), &
         ThetaSource*cDegToRad, PhiSource*cDegToRad, kPara*tStart, &
         kPerp*tStart)

    do iLevel = 1, 2; do iCase = 1, nCase
       call run_Line2Sphere3d(iLevel, iCase, Error_VII(:,iCase,iLevel))
    end do; end do

    ! Free the line arrays
    deallocate(MhData_VIB, State_VIB, nVertex_B, Used_B, Distribution_CB, &
         DPerp_CB)
    nLine = 0

    if(iProc /= 0) RETURN
    write(*,'(a)') NameSub//': relative errors at t0 + tFinal on the '// &
         'line nodes (L1, L2 weighted by V = r**3*dln(r)*dOmega)'
    write(*,'(a)') ' case        nNode nTheta  nPhi   max error'// &
         '    L1 error    L2 error dsum(fV)/sum'
    do iCase = 1, nCase
       do iLevel = 1, 2
          write(*,'(1x,a,i6,i7,i6,4es12.4)') NameCase_I(iCase), &
               iLevel*nNodeBase, iLevel*nThetaLineBase, &
               iLevel*nPhiLineBase, Error_VII(:,iCase,iLevel)
       end do
       write(*,'(a,3f12.2)') ' order of convergence      ', &
            log(Error_VII(1:3,iCase,1)/Error_VII(1:3,iCase,2))/log(2.0)
    end do

  contains
    !==========================================================================
    subroutine run_Line2Sphere3d(iLevel, iCase, Error_V)

      ! One case (iCase) on one set of lines (iLevel = 1: base, 2:
      ! refined): read the parameters, set the lines and the initial f, make
      ! the coupled steps to tFinal, compare with the exact solution, print
      ! the results and save the plot files (coupled case only)

      integer, intent(in):: iLevel, iCase
      ! Relative max, L1 and L2 errors and the relative change of sum(f*V)
      real,    intent(out):: Error_V(4)

      ! kDpara of the case [1/s], time step [s], radial and angular k*t
      ! accumulated at t0 + tFinal
      real:: kDpara, Dt, TauR, TauA
      integer:: nStep, iStep
      ! Density, B and radius along a line in SI units
      real, allocatable:: nSi_I(:), BSi_I(:), rSi_I(:)
      ! Time step of diffuseperp_distribution at the line nodes
      real, allocatable:: DtLine_CB(:,:,:)
      ! Sums over the nodes of each line, zero for the lines of the other
      ! processors (so the sums do not depend on nProc): sum(f*V) at t0
      ! and t0 + tFinal, sum(|f - fExact|*V), sum(fExact*V),
      ! sum((f - fExact)**2*V) and sum(fExact**2*V)
      integer, parameter:: nSum = 6
      real, allocatable:: Sum_VI(:,:)
      real:: Sum_V(nSum)
      ! Max |f - fExact|, max fExact and max |f(p) - f(p=1)| over the
      ! momenta, min f over all nodes and momenta, and the lines in use
      real:: Max_I(3), DistrMin
      integer:: nLineUsed
      ! Plot data: f, fExact and f - fExact at the node nearest to rc on
      ! all lines, along the line nearest to the source, and along theta
      real, allocatable:: Plot_VII(:,:,:), PlotR_VI(:,:), PlotTheta_VI(:,:)
      ! Row, column and index of the line nearest to the source, and its
      ! node nearest to rc
      integer:: iLat0, iLon0, iLineSource, iX0
      ! Exact and numerical f, volume of a node [Rs^3], angles of a line
      ! [rad], Rs [m], wall time [s]
      real:: Exact, Distr, Volume, Theta, Phi, Rs, CpuTime
      integer:: iLine, iLineAll, iLat, iLon, iX, iP, iEnd, i
      character(len=60):: NameFile
      character(len=*), parameter:: NameSub = 'run_Line2Sphere3d'
      !------------------------------------------------------------------------
      kDpara = kDpara_I(iCase)
      nNode = iLevel*nNodeBase
      nThetaLine = iLevel*nThetaLineBase
      nPhiLine = iLevel*nPhiLineBase
      nStep = nStep_I(iLevel)
      Dt = tFinal/nStep
      Rs = Io2Si_V(UnitX_)

      ! Parameters, momentum grid and mesh; then the lines and f at t0
      call set_param_line(iLevel*nCellBase_D, DPerpRatio_I(iCase))
      call set_lines

      ! Number of particles at t0 (sum over the nodes of each line)
      allocate(Sum_VI(nSum,nLineAll))
      Sum_VI = 0.0
      do iLine = 1, nLine
         iLineAll = iLineAll0 + iLine
         do iX = 1, nNode
            Sum_VI(1,iLineAll) = Sum_VI(1,iLineAll) &
                 + volume_node(iLine, iX)*Distribution_CB(1,1,iX,iLine)
         end do
      end do

      ! Time step of the Dperp update on the nodes in use
      allocate(DtLine_CB(nP,nVertexMax,nLine))
      DtLine_CB(:,1:nNode,:) = Dt
      allocate(nSi_I(nNode), BSi_I(nNode), rSi_I(nNode))

      ! Coupled steps, as advance does each time step
      call MPI_barrier(iComm, iError)
      CpuTime = MPI_wtime()
      do iStep = 1, nStep
         ! 1. Line solver on the lines of this processor
         do iLine = 1, nLine
            if(.not.Used_B(iLine)) CYCLE
            iEnd = nVertex_B(iLine)
            ! Static background along the line, in SI units
            nSi_I = MhData_VIB(Rho_,1:iEnd,iLine)
            BSi_I = State_VIB(B_,1:iEnd,iLine)
            rSi_I = State_VIB(R_,1:iEnd,iLine)*Rs
            ! Prescribed for Dpara = kDpara*r**2 in the arrays of
            ! set_diffusion_coef: DOuter = B, DInner = Dpara*(1 - DPerpRatio)/B
            ! on the line, and Dperp = DPerpRatio*Dpara for the mesh
            DOuterSi_I(1:iEnd) = BSi_I
            do iP = 1, nP
               DInnerSi_II(1:iEnd,iP) = &
                    (1.0 - DPerpRatio)*kDpara*rSi_I**2/BSi_I
               DPerp_CB(iP,1:iEnd,iLine) = DPerpRatio*kDpara*rSi_I**2
            end do
            ! Use the Parker momentum boundaries with zero change in log
            ! density, and reflecting line ends for this closed benchmark.
            ! No advection here: its CFL estimate would divide by zero.
            IsDistNeg = .false.
            call set_momentum_bc(iLine, iEnd, nSi_I, NoShock_, &
                 spread(0.0, 1, iEnd))
            call check_dist_neg(NameSub, 1, iEnd, iLine)
            if(UseDiffusion .and. .not.IsDistNeg)then
               call advance_reflecting_test_line(iLine, iEnd, Dt)
               call check_dist_neg(NameSub//' after diffusion', 1, iEnd, iLine)
            end if
            if(IsDistNeg) write(*,*) NameSub//': f < 0 on line ', &
                 iLineAll0 + iLine
         end do
         ! 2. Dperp on the mesh and back to the line nodes (all processors)
         call diffuseperp_distribution(IsFirstCall=.true., &
              dtIn_CB=DtLine_CB)
      end do
      CpuTime = MPI_wtime() - CpuTime

      ! Compare with the exact solution on the lines of this processor.
      ! All momenta have the same f; check it and use p = 1.
      TauR = kPara*tStart + kDpara*tFinal
      TauA = kPerp*tStart + DPerpRatio*kDpara*tFinal
      Max_I = 0.0
      DistrMin = huge(1.0)
      do iLine = 1, nLine
         if(.not.Used_B(iLine)) CYCLE
         iLineAll = iLineAll0 + iLine
         call line_angles(iLine, iLat, iLon, Theta, Phi)
         do iX = 1, nVertex_B(iLine)
            Exact  = exact_line(State_VIB(R_,iX,iLine), Theta, Phi, TauR, &
                 TauA)
            Distr  = Distribution_CB(1,1,iX,iLine)
            Volume = volume_node(iLine, iX)
            Sum_VI(2:nSum,iLineAll) = Sum_VI(2:nSum,iLineAll) + Volume* &
                 [Distr, abs(Distr - Exact), Exact, (Distr - Exact)**2, &
                 Exact**2]
            Max_I(1) = max(Max_I(1), abs(Distr - Exact))
            Max_I(2) = max(Max_I(2), Exact)
            Max_I(3) = max(Max_I(3), &
                 maxval(abs(Distribution_CB(1:nP,1,iX,iLine) - Distr)))
            DistrMin = min(DistrMin, &
                 minval(Distribution_CB(1:nP,1:nMu,iX,iLine)))
         end do
      end do
      ! Collect the sums of all lines and add them up in the same order on
      ! every processor; collect the extrema and the lines in use
      call MPI_allreduce(MPI_IN_PLACE, Sum_VI, nSum*nLineAll, MPI_REAL, &
           MPI_SUM, iComm, iError)
      Sum_V = 0.0
      do iLineAll = 1, nLineAll
         Sum_V = Sum_V + Sum_VI(:,iLineAll)
      end do
      call MPI_allreduce(MPI_IN_PLACE, Max_I, 3, MPI_REAL, MPI_MAX, &
           iComm, iError)
      call MPI_allreduce(MPI_IN_PLACE, DistrMin, 1, MPI_REAL, MPI_MIN, &
           iComm, iError)
      nLineUsed = count(Used_B(1:nLine))
      call MPI_allreduce(MPI_IN_PLACE, nLineUsed, 1, MPI_INTEGER, MPI_SUM, &
           iComm, iError)
      ! Relative errors as in test_R2Sphere3d (weighted by the volume of
      ! the nodes) and the relative change of sum(f*V)
      Error_V(1) = Max_I(1)/Max_I(2)
      Error_V(2) = Sum_V(3)/Sum_V(4)
      Error_V(3) = sqrt(Sum_V(5)/Sum_V(6))
      Error_V(4) = (Sum_V(2) - Sum_V(1))/Sum_V(1)

      if(iProc == 0)then
         ! One row of the table of checks (header in test_Line2Sphere3d):
         ! the case, nNode, the coupled steps, the wall time of the steps,
         ! the lines in use, sum(fExact*V)/sum(f(t0)*V) - 1, min f and
         ! max |f(p) - f(p=1)|
         write(*,'(1x,a,2i6,f8.3,i6,es15.3,es12.3e3,es14.3e3)') &
              NameCase_I(iCase), nNode, nStep, CpuTime, nLineUsed, &
              Sum_V(4)/Sum_V(1) - 1, DistrMin, Max_I(3)
         ! The lines below are commented out: the row above has their
         ! values, or they are redundant.
         ! The case and nNode are in the row, the base lines (nThetaLine x
         ! nPhiLine, refined 2x) and nProc in the setup (test_Line2Sphere3d)
         ! write(*,'(/,a,i0,a,i0,a,i0,a,i0)') NameSub//' ('// &
         !      trim(NameCase_I(iCase))//'): lines nNode x nTheta x nPhi = ', &
         !      nNode, ' x ', nThetaLine, ' x ', nPhiLine, ', nProc = ', nProc
         ! The same for all cases: the setup gives the base mesh (refined 2x)
         ! write(*,'(a,i0,a,i0,a,i0)') ' mesh nR x nTheta x nPhi = ', &
         !      nRPerp, ' x ', nThetaPerp, ' x ', nPhiPerp
         ! The same for both sets of lines: the setup has them (the table
         ! of the cases, and TauR, TauA at t0 in the f(t0) line)
         ! write(*,'(a,f7.4,a,f7.4,a)') ' line Dpara = ', &
         !      (1 - DPerpRatio)*kDpara, '*r**2, Dperp = ', &
         !      DPerpRatio*kDpara, '*r**2 [m^2/s], r in m'
         ! write(*,'(a,2f8.4,a,2f8.4)') ' TauR, TauA at t0 =', &
         !      kPara*tStart, kPerp*tStart, ', at t0 + tFinal =', TauR, TauA
         ! nStep is in the row and tFinal (Dt = tFinal/nStep) in the setup
         ! write(*,'(a,i0,a,f6.3,a)') ' coupled steps: ', nStep, &
         !      ' of Dt = ', Dt, ' s (one line solver step each)'
         ! In the row (wall[s], and lines: nLineAll = nThetaLine*nPhiLine)
         ! write(*,'(a,f9.3,a)') ' wall time of the steps    =', CpuTime, ' s'
         ! write(*,'(a,i0,a,i0)') ' lines in use              = ', &
         !      nLineUsed, ' of ', nLineAll
         ! Absolute sums: the table of errors has their relative change
         ! write(*,'(a,2es22.14)') ' sum(f*V) [Rs^3] at t0, t0 + tFinal =', &
         !      Sum_V(1:2)
         ! The same as the dsum(fV)/sum column of the table of errors
         ! write(*,'(a,es11.3)') ' relative change of sum(f*V)   =', &
         !      Error_V(4)
         ! In the row (sum(fExV)/M0-1, min f, max|f-f(p=1)|)
         ! write(*,'(a,es11.3)') ' sum(fExact*V)/sum(f(t0)*V) - 1 =', &
         !      Sum_V(4)/Sum_V(1) - 1
         ! write(*,'(a,es12.3e3)') ' min f                         =', &
         !      DistrMin
         ! write(*,'(a,es12.3e3)') ' max |f(p) - f(p=1)|, p=1..nP  =', &
         !      Max_I(3)
         ! The same as the table of errors (test_Line2Sphere3d)
         ! write(*,'(a,3es11.3)') ' relative errors: max, L1, L2  =', &
         !      Error_V(1:3)
      end if

      if(iCase == 1)then
         ! Plots of f, exact f and error: phi-theta map at the node nearest
         ! to rc, along the line nearest to the source (its lat-lon cell
         ! contains the source direction) and along theta at its phi,
         ! collected (summed with zeros) on all processors and written by
         ! processor 0
         iLat0 = int(ThetaSource/180.0*nThetaLine) + 1
         iLon0 = int(PhiSource/360.0*nPhiLine) + 1
         iLineSource = (iLat0 - 1)*nPhiLine + iLon0
         iX0 = nint(log(rSource/RMin)/dLogNode) + 1
         allocate(Plot_VII(3,nPhiLine,nThetaLine), PlotR_VI(3,nNode), &
              PlotTheta_VI(3,nThetaLine))
         Plot_VII = 0.0; PlotR_VI = 0.0
         do iLine = 1, nLine
            iLineAll = iLineAll0 + iLine
            call line_angles(iLine, iLat, iLon, Theta, Phi)
            Distr = Distribution_CB(1,1,iX0,iLine)
            Exact = exact_line(State_VIB(R_,iX0,iLine), Theta, Phi, TauR, &
                 TauA)
            Plot_VII(:,iLon,iLat) = [Distr, Exact, Distr - Exact]
            if(iLineAll /= iLineSource) CYCLE
            do iX = 1, nNode
               Distr = Distribution_CB(1,1,iX,iLine)
               Exact = exact_line(State_VIB(R_,iX,iLine), Theta, Phi, &
                    TauR, TauA)
               PlotR_VI(:,iX) = [Distr, Exact, Distr - Exact]
            end do
         end do
         call MPI_allreduce(MPI_IN_PLACE, Plot_VII, size(Plot_VII), &
              MPI_REAL, MPI_SUM, iComm, iError)
         call MPI_allreduce(MPI_IN_PLACE, PlotR_VI, size(PlotR_VI), &
              MPI_REAL, MPI_SUM, iComm, iError)
         PlotTheta_VI = Plot_VII(:,iLon0,:)
         if(iProc == 0)then
            write(NameFile,'(a,i0,a,i0)') 'test_Line2Sphere3d_', &
                 nThetaLine, 'x', nPhiLine
            call save_plot_file(NameFile=trim(NameFile)//'.out', &
                 TypeFileIn='ascii', TimeIn=tStart+tFinal, nStepIn=nStep, &
                 StringHeaderIn='test_Line2Sphere3d: f, exact f and '// &
                 'f - exact f at the nodes nearest to rc, angles in deg', &
                 NameVarIn='Phi Theta f fExact Error rNode kPara kPerp', &
                 ParamIn_I=[RMin*exp((iX0 - 1)*dLogNode), kPara, kPerp], &
                 Coord1In_I=[((i - 0.5)*360.0/nPhiLine, i = 1, nPhiLine)], &
                 Coord2In_I=[((i - 0.5)*180.0/nThetaLine, i = 1, &
                 nThetaLine)], VarIn_VII=Plot_VII)
            call save_plot_file(NameFile=trim(NameFile)//'_r.out', &
                 TypeFileIn='ascii', TimeIn=tStart+tFinal, nStepIn=nStep, &
                 StringHeaderIn='test_Line2Sphere3d: f, exact f and '// &
                 'f - exact f along the line nearest to the source, r in Rs', &
                 NameVarIn='r f fExact Error Theta Phi kPara kPerp', &
                 ParamIn_I=[(iLat0 - 0.5)*180.0/nThetaLine, &
                 (iLon0 - 0.5)*360.0/nPhiLine, kPara, kPerp], &
                 Coord1In_I=[(RMin*exp((i - 1)*dLogNode), i = 1, nNode)], &
                 VarIn_VI=PlotR_VI)
            call save_plot_file(NameFile=trim(NameFile)//'_theta.out', &
                 TypeFileIn='ascii', TimeIn=tStart+tFinal, nStepIn=nStep, &
                 StringHeaderIn='test_Line2Sphere3d: f, exact f and '// &
                 'f - exact f along theta at the node nearest to rc, '// &
                 'theta in deg', &
                 NameVarIn='Theta f fExact Error rNode Phi kPara kPerp', &
                 ParamIn_I=[RMin*exp((iX0 - 1)*dLogNode), &
                 (iLon0 - 0.5)*360.0/nPhiLine, kPara, kPerp], &
                 Coord1In_I=[((i - 0.5)*180.0/nThetaLine, i = 1, &
                 nThetaLine)], VarIn_VI=PlotTheta_VI)
         end if
         deallocate(Plot_VII, PlotR_VI, PlotTheta_VI)
      end if

      deallocate(Sum_VI, DtLine_CB, nSi_I, BSi_I, rSi_I)

    end subroutine run_Line2Sphere3d

    !==========================================================================
    subroutine advance_reflecting_test_line(iLine, nX, Dt)
      ! Test 3 only: backward Euler for the prescribed static coefficients.
      ! Use the same interior stencil as SP_ModDiffusion. At each wall the
      ! outer face has zero flux and the node has half a control volume.
      ! This helper does not change the production boundary conditions.
      use ModNumConst, ONLY: cTiny
      integer, intent(in):: iLine, nX
      real, intent(in):: Dt
      real:: DsMeshSi_I(nX-1), DsFaceSi_I(2:nX-1)
      real:: Main_I(nX), Lower_I(nX), Upper_I(nX)
      real:: Au_I(nX), Al_I(nX), F_I(nX), Elim_I(2:nX), Pivot
      integer:: iP, iMu, j
      !------------------------------------------------------------------------
      DsMeshSi_I = max(State_VIB(D_,1:nX-1,iLine)*Io2Si_V(UnitX_), cTiny)
      DsFaceSi_I = 0.5*(DsMeshSi_I(1:nX-2)+DsMeshSi_I(2:nX-1))
      do iMu = 1, nMu; do iP = 1, nP
         Main_I = 1.0; Lower_I = 0.0; Upper_I = 0.0
         Au_I(1) = Dt*DOuterSi_I(1)*0.5* &
              (DInnerSi_II(1,iP)+DInnerSi_II(2,iP))/DsMeshSi_I(1)**2
         Main_I(1) = 1.0 + 2*Au_I(1)
         Upper_I(1) = -2*Au_I(1)

         Au_I(2:nX-1) = Dt*DOuterSi_I(2:nX-1)* &
              0.5*(DInnerSi_II(2:nX-1,iP)+DInnerSi_II(3:nX,iP))/ &
              (DsMeshSi_I(2:nX-1)*DsFaceSi_I)
         Al_I(2:nX-1) = Dt*DOuterSi_I(2:nX-1)* &
              0.5*(DInnerSi_II(1:nX-2,iP)+DInnerSi_II(2:nX-1,iP))/ &
              (DsMeshSi_I(1:nX-2)*DsFaceSi_I)
         Main_I(2:nX-1) = Main_I(2:nX-1) + Au_I(2:nX-1) + Al_I(2:nX-1)
         Upper_I(2:nX-1) = -Au_I(2:nX-1)
         Lower_I(2:nX-1) = -Al_I(2:nX-1)

         Al_I(nX) = Dt*DOuterSi_I(nX)*0.5* &
              (DInnerSi_II(nX-1,iP)+DInnerSi_II(nX,iP))/DsMeshSi_I(nX-1)**2
         Main_I(nX) = 1.0 + 2*Al_I(nX)
         Lower_I(nX) = -2*Al_I(nX)

         ! The matrix is strictly diagonally dominant. Solve by elimination.
         F_I = Distribution_CB(iP,iMu,1:nX,iLine)
         Pivot = Main_I(1)
         F_I(1) = F_I(1)/Pivot
         do j = 2, nX
            Elim_I(j) = Upper_I(j-1)/Pivot
            Pivot = Main_I(j) - Lower_I(j)*Elim_I(j)
            if(Pivot <= 0.0) call CON_stop('Nonpositive Test 3 line pivot')
            F_I(j) = (F_I(j) - Lower_I(j)*F_I(j-1))/Pivot
         end do
         do j = nX-1, 1, -1
            F_I(j) = F_I(j) - Elim_I(j+1)*F_I(j+1)
         end do
         Distribution_CB(iP,iMu,1:nX,iLine) = F_I
      end do; end do
    end subroutine advance_reflecting_test_line
    !==========================================================================
    subroutine set_lines

      ! Lines of this processor (nNode nodes, nThetaLine x nPhiLine lines),
      ! the background along them and f at t0 at all momenta. The lines are
      ! split between the processors as in init of SP_ModGrid; the line
      ! arrays get the shapes of a run (see the memory note above).

      integer:: iLine, iX, iLat, iLon
      ! Angles of the line [rad], its direction, r of a node [Rs]
      real:: Theta, Phi, Dir_D(3), r
      character(len=*), parameter:: NameSub = 'set_lines'
      !------------------------------------------------------------------------
      ! Lines of this processor: iLineAll0+1 to iLineAll0+nLine
      nLat = nThetaLine; nLon = nPhiLine; nLineAll = nLat*nLon
      if(nLineAll < nProc) call CON_stop(NameSub//': nProc > nLineAll')
      iLineAll0 = (iProc*nLineAll)/nProc
      nLine = ((iProc + 1)*nLineAll)/nProc - iLineAll0

      ! Line arrays with nVertexMax nodes per line, as in a run
      if(IsLineAllocated) deallocate(MhData_VIB, State_VIB, nVertex_B, &
           Used_B)
      allocate(MhData_VIB(LagrID_:nMhData,nVertexMax,nLine), &
           State_VIB(nMhData+1:nVar,nVertexMax,nLine), nVertex_B(nLine), &
           Used_B(nLine))
      IsLineAllocated = .true.
      if(allocated(Distribution_CB)) deallocate(Distribution_CB)
      allocate(Distribution_CB(0:nP+1,nMu,nVertexMax,nLine))
      if(allocated(DPerp_CB)) deallocate(DPerp_CB)
      allocate(DPerp_CB(nP,nVertexMax,nLine))
      nVertex_B = nNode
      Used_B = .true.

      ! Background: radial lines, nodes uniform in ln(r), B ~ 1/r**2, and
      ! the other MHD data zero as in init_stand_alone
      dLogNode = log(RMax/RMin)/(nNode - 1)
      do iLine = 1, nLine
         call line_angles(iLine, iLat, iLon, Theta, Phi)
         Dir_D = [sin(Theta)*cos(Phi), sin(Theta)*sin(Phi), cos(Theta)]
         do iX = 1, nNode
            r = RMin*exp((iX - 1)*dLogNode)
            MhData_VIB(:,iX,iLine) = 0.0
            MhData_VIB(LagrID_,iX,iLine) = real(iX)
            MhData_VIB(X_:Z_,iX,iLine) = r*Dir_D
            MhData_VIB(Rho_,iX,iLine) = Rho0*(RMin/r)**2
            MhData_VIB(Bx_:Bz_,iX,iLine) = B0*(RMin/r)**2*Dir_D
            State_VIB(:,iX,iLine) = 0.0
         end do
      end do
      ! B, distances, r etc. along the lines (State_VIB), as in a run
      call get_other_state_var

      ! f at t0: the exact f at all momenta, at least DistrFloor (and
      ! Dperp, set each step)
      do iLine = 1, nLine
         call line_angles(iLine, iLat, iLon, Theta, Phi)
         do iX = 1, nNode
            Distribution_CB(:,:,iX,iLine) = max(DistrFloor, exact_line( &
                 State_VIB(R_,iX,iLine), Theta, Phi, kPara*tStart, &
                 kPerp*tStart))
            DPerp_CB(:,iX,iLine) = 0.0
         end do
      end do

    end subroutine set_lines
    !==========================================================================
    subroutine line_angles(iLine, iLat, iLon, Theta, Phi)

      ! Row iLat, column iLon, colatitude Theta and longitude Phi [rad] of
      ! the line iLine of this processor: the center of its lat-lon cell

      integer, intent(in) :: iLine
      integer, intent(out):: iLat, iLon
      real,    intent(out):: Theta, Phi
      !------------------------------------------------------------------------
      call ilineall_to_lon_lat(iLineAll0 + iLine, iLon, iLat)
      Theta = (iLat - 0.5)*cPi/nThetaLine
      Phi   = (iLon - 0.5)*2*cPi/nPhiLine

    end subroutine line_angles
    !==========================================================================
    real function volume_node(iLine, iX)

      ! Volume [Rs^3] of node iX of line iLine of this processor:
      ! r**3*dln(r)*dOmega (half at the line ends), dOmega of the lat-lon
      ! cell of the line

      integer, intent(in):: iLine, iX

      integer:: iLat, iLon
      real:: Theta, Phi, dTheta
      !------------------------------------------------------------------------
      call line_angles(iLine, iLat, iLon, Theta, Phi)
      dTheta = cPi/nThetaLine
      volume_node = State_VIB(R_,iX,iLine)**3*dLogNode*2*cPi/nPhiLine &
           *(cos(Theta - 0.5*dTheta) - cos(Theta + 0.5*dTheta))
      if(iX == 1 .or. iX == nVertex_B(iLine)) volume_node = 0.5*volume_node

    end function volume_node
    !==========================================================================
    real function exact_line(r, Theta, Phi, TauR, TauA)

      ! Exact f at the point (r [Rs], Theta, Phi [rad]) for the radial and
      ! angular k*t accumulated since the point source, TauR and TauA:
      ! Mass/RMin**3*G_N(ln(r/RMin),ln(rSource/RMin); TauR)*K(gamma; TauA),
      ! using the reflecting radial and spherical kernels of test_R2Sphere3d.

      real, intent(in):: r, Theta, Phi, TauR, TauA

      ! Source angles [rad], cos(gamma), Legendre polynomials P_(l-1), P_l
      ! and P_(l+1), exp(-l(l+1)*TauA), and K(gamma) times 4*pi
      real:: Theta0, Phi0, CosGamma, LegendreMinus, Legendre, &
           LegendrePlus, Decay, SumK
      integer:: l
      !------------------------------------------------------------------------
      Theta0 = ThetaSource*cDegToRad
      Phi0   = PhiSource*cDegToRad
      ! Angle gamma between the point and the source point (from r = 0)
      CosGamma = max(-1.0, min(1.0, cos(Theta)*cos(Theta0) &
           + sin(Theta)*sin(Theta0)*cos(Phi - Phi0)))
      ! Sum of (2l+1)*P_l(cos gamma)*exp(-l(l+1)*TauA) over l, with P_0 = 1,
      ! P_1 = x and (l+1)*P_(l+1) = (2l+1)*x*P_l - l*P_(l-1), up to the
      ! first l with exp(-l(l+1)*TauA) < 1e-16
      SumK = 0.0
      LegendreMinus = 0.0
      Legendre = 1.0
      l = 0
      do
         Decay = exp(-l*(l+1)*TauA)
         if(Decay < 1e-16) EXIT
         SumK = SumK + (2*l+1)*Legendre*Decay
         LegendrePlus = ((2*l+1)*CosGamma*Legendre - l*LegendreMinus)/(l+1)
         LegendreMinus = Legendre
         Legendre = LegendrePlus
         l = l + 1
      end do
      exact_line = Mass*radial_reflecting(r,rSource,TauR)*SumK/(4*cPi)

    end function exact_line

    real function radial_reflecting(r, r0, kt)
      ! k*(d_xx + 3*d_x) on x=ln(r/rmin), Neumann walls. Weight r^3 dx.
      real, intent(in):: r, r0, kt
      real, parameter:: a = 1.5, span = log(RMax/RMin)
      real:: rMinRef, x, x0, q, decay, norm, uu, uu0
      integer:: n
      rMinRef = RMin ! all radii in Rs here
      x = log(r/rMinRef); x0 = log(r0/rMinRef)
      radial_reflecting = 3.0/(exp(3.0*span)-1.0)
      do n = 1, 200
         q = n*cPi/span
         decay = exp(-(q*q+a*a)*kt)
         if(decay < 1e-20) exit
         uu = exp(-a*x)*(cos(q*x)+(a/q)*sin(q*x))
         uu0 = exp(-a*x0)*(cos(q*x0)+(a/q)*sin(q*x0))
         norm = 0.5*span*(1.0+(a/q)**2)
         radial_reflecting = radial_reflecting + uu*uu0*decay/norm
      end do
      radial_reflecting = radial_reflecting/rMinRef**3
    end function radial_reflecting
    !==========================================================================
    subroutine set_param_line(nCell_D, DPerpRatioIn)

      ! Read the parameters with the read_param routines of the modules, as
      ! a run does: #DIFFUSIONPERP (the mesh as in test_R2Sphere3d and
      ! DPerpRatioIn), #MOMENTUMBC (float), and #FLUXINITIAL (a negligible
      ! background f). The standard lower/upper-end parameters are read
      ! but not used by the test-local wall solve. The commands are written
      ! into a file, read and broadcast by ModReadParam; the file is
      ! deleted after reading. Then init of SP_ModDistribution (momentum
      ! grid, first call only) and init of SP_ModPerpDiffusion (mesh, face
      ! areas and volumes) are called with nLine = 0 (see the memory note).

      integer, intent(in):: nCell_D(3)
      real,    intent(in):: DPerpRatioIn

      character(len=*), parameter:: NameParamFile = 'test_line_PARAM.in'
      character(len=*), parameter:: StringTab = char(9)//char(9)//char(9)
      character(len=lStringLine):: NameCommand
      character(len=*), parameter:: NameSub = 'set_param_line'
      !------------------------------------------------------------------------
      if(iProc == 0)then
         call open_file(File=NameParamFile, NameCaller=NameSub)
         write(UnitTmp_,'(a)')      '#DIFFUSIONPERP'
         write(UnitTmp_,'(a)')      'T'//StringTab//'UseDiffusionPerp'
         write(UnitTmp_,'(a)')      'UseDPerpRatio'//StringTab//'TypeDPerp'
         write(UnitTmp_,'(es22.15,a)') DPerpRatioIn, StringTab//'DPerpRatio'
         write(UnitTmp_,'(i0,a)')   nCell_D(1), StringTab//'nRPerp'
         write(UnitTmp_,'(f0.2,a)') RMin, StringTab//'RMinPerp'
         write(UnitTmp_,'(f0.2,a)') RMax, StringTab//'RMaxPerp'
         write(UnitTmp_,'(a)')      'Exp'//StringTab//'ScaleRPerp'
         write(UnitTmp_,'(i0,a)')   nCell_D(2), StringTab//'nThetaPerp'
         write(UnitTmp_,'(i0,a)')   nCell_D(3), StringTab//'nPhiPerp'
         ! F: T prints the sub-step and positivity diagnostics of
         ! solver_fvm_diffuse3d and diffuseperp_distribution at every
         ! call; set T to debug
         write(UnitTmp_,'(a)')      'F'//StringTab//'DoTestDPerp'
         write(UnitTmp_,'(/,a)')    '#MOMENTUMBC'
         write(UnitTmp_,'(a)')      'float'//StringTab//'TypeMomentumMinBc'
         write(UnitTmp_,'(a)')      'float'//StringTab//'TypeMomentumMaxBc'
         write(UnitTmp_,'(/,a)')    '#LOWERENDBC'
         write(UnitTmp_,'(a)')      'float'//StringTab//'TypeLowerEndBc'
         write(UnitTmp_,'(/,a)')    '#UPPERENDBC'
         write(UnitTmp_,'(a)')      'float'//StringTab//'TypeUpperEndBc'
         write(UnitTmp_,'(/,a)')    '#FLUXINITIAL'
         write(UnitTmp_,'(a)')      '1e-200'//StringTab//'FluxInitIo'
         call close_file(NameCaller=NameSub)
      end if
      ! Quiet: no 'read and broadcast' line, and no echo of the
      ! parameters (read_file turns the echo on, on processor 0)
      call read_file(NameParamFile, iComm, IsVerbose=.false.)
      call read_echo_set(.false.)
      if(iProc == 0)then
         call open_file(File=NameParamFile, Status='old', NameCaller=NameSub)
         call close_file(Status='delete', NameCaller=NameSub)
      end if
      call read_init(nLineIn=n_line_read())
      do
         if(.not.read_line()) EXIT
         if(.not.read_command(NameCommand)) CYCLE
         select case(NameCommand)
         case('#DIFFUSIONPERP')
            call read_param_dperp(NameCommand)
         case('#MOMENTUMBC', '#LOWERENDBC', '#UPPERENDBC')
            call read_param_bc(NameCommand)
         case('#FLUXINITIAL')
            call read_param_dist(NameCommand)
         case default
            call CON_stop(NameSub//': unknown command '//NameCommand)
         end select
      end do
      ! Momentum grid and mesh, with no lines
      nLine = 0
      call init_dist
      call init_dperp
      ! read_param changes an odd nTheta, and nR if it is less than nProc
      if(nRPerp /= nCell_D(1) .or. nThetaPerp /= nCell_D(2) .or. &
           nPhiPerp /= nCell_D(3)) call CON_stop(NameSub// &
           ': mesh changed by read_param (odd nTheta or nR < nProc?)')

    end subroutine set_param_line
    !==========================================================================
  end subroutine test_Line2Sphere3d
  !============================================================================
end module ModTestDperp
!==============================================================================
module ModTestDrift

  ! Tests of the gradient-curvature drift on the r-theta-phi mesh
  ! (SP_ModDrift in src/ModDrift.f90) against analytic solutions. For an
  ! isotropic f at the momentum p, the drift velocity is
  !   v_d = (p*v/(3*q))*curl(B/|B|**2).
  ! Each test sets B = a/|a|**2 with a simple field a without a null, so
  ! that B/|B|**2 = a and v_d = (p*v/(3*q))*curl(a):
  ! - test_DriftRotation3d: a = (cos(theta) e_r + e_z)/B0, curl(a) =
  !   sin(theta)/(B0*r) e_phi: each shell rotates rigidly about the z
  !   axis, and a blob of f moves in phi through the periodic seam (time
  !   accurate, for three particles), once with the default limited update
  !   and once with the opt-in parabolic update in phi
  ! - test_DriftUniform3d: a = (Dir x xyz/(2*RMin) + Dir)/B0 with a unit
  !   vector Dir tilted from the z axis: curl(a) = Dir/(B0*RMin) is
  !   constant, and the face integrals of build_drift_mesh are compared
  !   with the exact flux of curl(a) through each face
  ! - test_DriftRadial3d: a = (RMin*sin(theta)/r e_phi + e_z)/B0, curl(a)
  !   = 2*RMin*cos(theta)/(B0*r**2) e_r is radial and divergence free: at
  !   the steady state f is constant along each radial line and equals the
  !   f given at the inflow boundary (LowerBc_II or UpperBc_II)
  ! - test_DriftLine3d: the rotation of test_DriftRotation3d with f on
  !   radial field lines: in each step f goes from the lines to the
  !   uniform grid of SP_ModPerpDiffusion (Steps 1 and 3 of its
  !   diffuseperp_distribution), drifts there (iterate_drift), and the
  !   change returns to the line nodes (its Steps 5-7)
  ! The tests call build_drift_mesh and iterate_drift of SP_ModDrift; they
  ! do not have a copy of them. They share two helpers: set_drift_mesh
  ! (B at the edge midpoints, Step 1 of SP_ModDrift) and get_particle (p,
  ! v and p*v/(3*q)); the first and the last test also share the field
  ! b_rotation and the blob exact_rotation. SP_ModDrift has no MPI: every
  ! processor runs the same tests and processor 0 prints the results, so
  ! they do not depend on nProc. test_DriftLine3d splits the lines
  ! between the processors as a run does; its results do not depend on
  ! nProc either.

  use ModConst, ONLY: rSun, cLightSpeed, cElectronCharge, cProtonMass, &
       cElectronMass, cMeV
  use ModNumConst, ONLY: cPi, cTwoPi, cDegToRad
  use ModCoordTransform, ONLY: sph_to_xyz, cross_product
  use SP_ModProc, ONLY: iProc
  use SP_ModDrift, ONLY: DriftMesh, build_drift_mesh, iterate_drift

  implicit none

  private ! except

  public:: test_DriftRotation3d ! rigid rotation in phi, blob through seam
  public:: test_DriftUniform3d  ! constant tilted curl(a), face integrals
  public:: test_DriftRadial3d   ! radial drift, steady state, inflow f
  public:: test_DriftLine3d     ! rotation with f on lines, line <-> grid

  ! Mesh of all tests: RMin <= r <= RMax [Rs] (rSun converts to m), the
  ! whole sphere in theta and one turn in phi. B0 [T] is the scale of B:
  ! |a| >= 1/B0 in all tests, so |B| <= B0.
  real, parameter:: RMin = 2.0, RMax = 4.0, B0 = 1e-5
  ! Blob of f of test_DriftRotation3d and test_DriftLine3d (see
  ! exact_rotation): colatitude and longitude of its center, width [deg]
  real, parameter:: ThetaBlob = 60.0, PhiBlob = 290.0, WidthBlob = 45.0

contains
  !============================================================================
  subroutine test_DriftRotation3d

    ! Runs the rotation test twice: with the default limited (TVD) update
    ! of iterate_drift, then with its opt-in parabolic update in phi
    ! (UseParabolicPhi = .true.); see test_rotation_scheme
    !--------------------------------------------------------------------------
    call test_rotation_scheme(UseParabolicPhi=.false.)
    call test_rotation_scheme(UseParabolicPhi=.true.)

  end subroutine test_DriftRotation3d
  !============================================================================
  subroutine test_rotation_scheme(UseParabolicPhi)

    ! Time-accurate test of iterate_drift: each shell rotates rigidly in
    ! phi, and a smooth blob of f moves through the periodic seam.
    !
    ! Field: a = B/|B|**2 = (cos(theta) e_r + e_z)/B0, so |a| >= 1/B0 and
    ! B0/2 <= |B| <= B0. Since e_z is constant and curl(g(theta) e_r) =
    ! -(dg/dtheta)/r e_phi,
    !   curl(a) = sin(theta)/(B0*r) e_phi,
    ! and v_d = (p*v/(3*q))*curl(a) rotates each shell about the z axis
    ! with the angular velocity
    !   Omega(r) = (p*v/(3*q))/(B0*r**2)
    ! at all colatitudes. v_d is divergence free and has no r and theta
    ! components, so f is shifted in phi:
    !   f(r,theta,phi,t) = f0(theta, phi - Omega(r)*t).
    ! build_drift_mesh gives the exact flux of curl(a) through the phi
    ! faces, dR*(cos(theta_j) - cos(theta_j+1))/B0, and zero through the r
    ! and theta faces (up to round-off). The original reference uses
    ! Omega(r) at the shell center. Dividing the exact face flux by the
    ! shell-cell volume gives a second reference with the shell rate
    !   OmegaShell = (p*v/(3*q))/(B0*(rCenter**2 + dR**2/12)).
    ! This separates the limited transport and time-stepping error from
    ! the effect of using the shell rate instead of the pointwise rate.
    !
    ! Setup: meshes of nR x nTheta x nPhi uniform cells, 2 x 12 x 24
    ! refined twice by 2 in all directions, with the seam at phi = 0. f at
    ! t = 0 is f0 at the cell centers: the smooth positive blob
    !   f0 = exp(-2*(1 - cos(gamma))/w**2)   (about exp(-(gamma/w)**2)),
    ! where gamma is the angle from the center of the blob (ThetaBlob,
    ! PhiBlob), the same in all shells, and w = WidthBlob. Three particles,
    ! with p*v/(3*q) over 3 orders of magnitude: protons of 1 MeV (v << c,
    ! p*v is about 2*Ek), protons of 1 GeV (v = 0.88*c) and electrons of
    ! 10 MeV (v ~ c, p*v is about Ek, and q < 0: the shells rotate the
    ! other way). Each run ends at the time t with |Omega(RMin)|*t = 2*pi:
    ! one turn at RMin and a quarter turn at RMax. The blob is next to the
    ! seam (f there is 20% of the peak), so f moves through the seam in all
    ! shells. iterate_drift limits each step to CFL = Cfl in the inner
    ! cells, and the last step ends at t. In units of t the steps are the
    ! same for all particles, so the errors of the two protons agree up to
    ! round-off: iterate_drift scales v_d with p*v/(3*q), as the exact
    ! solution does.
    !
    ! Expected orders of convergence: the limited (TVD) scheme of Step 6 is
    ! second order where f is smooth and monotone, but it clips the smooth
    ! peak of f over a few cells, where it is first order. So the max
    ! error converges at first order, the L2 error at order 1.5 and the L1
    ! error at second order; the tolerances are below these orders.
    !
    ! With UseParabolicPhi = .true. the test explicitly opts in to the
    ! conservative parabolic update of iterate_drift for smooth, uniform
    ! longitude rings (try_advance_phi_rings in SP_ModDrift: f moves in phi
    ! only, as here). It is positive but not strictly TVD, and it does not
    ! clip the peak: on these meshes the L1 and L2 errors converge at
    ! second order and the max error at about order 1.6, so this run has
    ! higher tolerances. Both runs use the original analytic center values
    ! and norms. These compare the volume-averaged shell rate with the
    ! pointwise rotation rate, so the remaining phase error is not a pure
    ! test of the longitude reconstruction (see the diagnostics).
    !
    ! Outputs (on processor 0): a banner, the setup and, for each particle
    ! (Ek in the name), p*v/(3*q) and t; a table of checks with one row per
    ! particle and mesh: the number of steps, the relative change of
    ! sum(f*V) from t = 0 to t (round-off: no flux through the r and theta
    ! faces) and min f over all steps (>= 0); a table of the relative max,
    ! L1 and L2 errors of f at t (as in test_UniSphere3d, weighted by the
    ! cell volumes) and the order of convergence from coarse to fine; PASS
    ! or FAIL with the original tolerances. The same three norms are
    ! also printed for numerical vs shell-rate and shell-rate vs exact
    ! center-rate references; neither comparison enters PASS or FAIL.
    ! The opt-in run prints its own banner instead of the setup, then the
    ! same tables, tolerances, PASS or FAIL and diagnostics.

    ! True: iterate_drift uses its opt-in parabolic update in phi; false:
    ! its default limited (TVD) update
    logical, intent(in):: UseParabolicPhi

    ! Meshes: nR x nTheta x nPhi uniform cells, refined by 2 in all
    ! directions
    integer, parameter:: nGrid = 3, nCellCoarse_D(3) = [2, 12, 24]
    ! CFL number of the time steps (iterate_drift reduces Dt to it)
    real, parameter:: Cfl = 0.8
    ! Particles: names, kinetic energies [MeV], rest masses [kg] and
    ! charges [C]
    integer, parameter:: nParticle = 3
    character(len=15), parameter:: NameParticle_I(nParticle) = &
         ['proton 1 MeV   ', 'proton 1 GeV   ', 'electron 10 MeV']
    real, parameter:: EnergyMeV_I(nParticle) = [1.0, 1000.0, 10.0]
    real, parameter:: Mass_I(nParticle) = &
         [cProtonMass, cProtonMass, cElectronMass]
    real, parameter:: Charge_I(nParticle) = &
         [cElectronCharge, cElectronCharge, -cElectronCharge]
    ! Tolerances: |relative change of sum(f*V)| and the smallest orders of
    ! convergence (coarse to fine) of the max, L1 and L2 errors, with the
    ! default and with the parabolic update
    real, parameter:: TolSum = 1e-12, OrderMinTvd_V(3) = [0.7, 1.3, 1.2], &
         OrderMinParabolic_V(3) = [1.45, 1.80, 1.80]

    ! Momentum [kg*m/s], speed [m/s], p*v/(3*q) [V] and final time [s] of
    ! each particle
    real:: Momentum_I(nParticle), Speed_I(nParticle), &
         FluxScale_I(nParticle), tFinal_I(nParticle)
    ! For each particle and mesh: relative max, L1 and L2 errors, relative
    ! change of sum(f*V), min f and the number of steps
    real:: Error_VII(3,nParticle,nGrid), SumChange_II(nParticle,nGrid), &
         DistrMin_II(nParticle,nGrid)
    ! Diagnostic norms for angular transport and the shell-rate difference
    real:: AngularError_VII(3,nParticle,nGrid), PhaseError_VII(3,nParticle,nGrid)
    integer:: nStep_II(nParticle,nGrid)
    ! Orders of convergence of the three errors (coarse to fine)
    real:: Order_VI(3,nParticle)
    logical:: IsPass
    integer:: iGrid, iParticle
    ! Title of the banner
    character(len=*), parameter:: NameTitle = 'test_DriftRotation3d: '// &
         'rigid rotation of the shells, blob through the seam'
    character(len=*), parameter:: NameSub = 'test_DriftRotation3d'
    ! Title of the banner and name of the opt-in run
    character(len=*), parameter:: NameTitleParabolic = &
         'test_DriftRotation3d: the same with the opt-in '// &
         'parabolic update in phi'
    character(len=*), parameter:: NameSubParabolic = &
         'test_DriftRotation3d (parabolic phi)'
    ! Smallest orders of convergence and name of this run
    real:: OrderMin_V(3)
    character(len=:), allocatable:: NameRun
    !--------------------------------------------------------------------------
    ! Tolerances and name of this run
    if(UseParabolicPhi)then
       OrderMin_V = OrderMinParabolic_V
       NameRun = NameSubParabolic
    else
       OrderMin_V = OrderMinTvd_V
       NameRun = NameSub
    end if

    ! The particles and the time of one turn at r = RMin
    do iParticle = 1, nParticle
       call get_particle(EnergyMeV_I(iParticle), Mass_I(iParticle), &
            Charge_I(iParticle), Momentum_I(iParticle), Speed_I(iParticle), &
            FluxScale_I(iParticle))
       tFinal_I(iParticle) = &
            cTwoPi*B0*(RMin*rSun)**2/abs(FluxScale_I(iParticle))
    end do

    ! Banner, the setup and the particles; the opt-in run refers to them
    if(iProc == 0 .and. UseParabolicPhi)then
       write(*,'(/,4x,a,/,4x,a)') NameTitleParabolic, &
            repeat('-', len(NameTitleParabolic))
       write(*,'(a)') ' setup and particles as above; iterate_drift has '// &
            'UseParabolicPhi = .true.'
    else if(iProc == 0)then
       write(*,'(/,4x,a,/,4x,a)') NameTitle, repeat('-', len(NameTitle))
       write(*,'(a,es8.1,2(a,f3.1),a)') &
            ' B/|B|**2 = (cos(theta) e_r + e_z)/B0, B0 =', B0, &
            ' T, r = ', RMin, ' to ', RMax, ' Rs'
       write(*,'(a)') ' v_d = Omega*r*sin(theta) e_phi, '// &
            'Omega = (p*v/(3*q))/(B0*r**2)'
       write(*,'(a,f0.1,a)') ' f(t=0) = exp(-2*(1 - cos(gamma))/w**2), '// &
            'w = ', WidthBlob, ' deg, gamma = angle from'
       write(*,'(2(a,f0.1),a)') ' the center of the blob at theta = ', &
            ThetaBlob, ', phi = ', PhiBlob, ' deg'
       write(*,'(a,f4.2)') ' each run to |Omega(RMin)|*t = 2*pi '// &
            '(one turn at RMin), CFL = ', Cfl
       write(*,'(a)') ' particle       p*v/(3*q)[V]        t[s]'
       do iParticle = 1, nParticle
          write(*,'(1x,a,2es12.4)') NameParticle_I(iParticle), &
               FluxScale_I(iParticle), tFinal_I(iParticle)
       end do
    end if

    do iGrid = 1, nGrid
       call run_DriftRotation3d(2**(iGrid-1)*nCellCoarse_D, &
            Error_VII(:,:,iGrid), SumChange_II(:,iGrid), &
            DistrMin_II(:,iGrid), nStep_II(:,iGrid), &
            AngularError_VII(:,:,iGrid), PhaseError_VII(:,:,iGrid))
    end do
    Order_VI = log(Error_VII(:,:,1)/Error_VII(:,:,nGrid)) &
         /log(real(2**(nGrid-1)))
    IsPass = all(abs(SumChange_II) <= TolSum) .and. all(DistrMin_II >= 0.0)
    do iParticle = 1, nParticle
       IsPass = IsPass .and. all(Order_VI(:,iParticle) >= OrderMin_V)
    end do

    if(iProc /= 0) RETURN
    write(*,'(a)') ' particle         nR nTheta  nPhi nStep dsum(fV)/sum'// &
         '      min f'
    do iParticle = 1, nParticle
       do iGrid = 1, nGrid
          write(*,'(1x,a,i4,i7,i6,i6,es13.3,es11.3)') &
               NameParticle_I(iParticle), 2**(iGrid-1)*nCellCoarse_D, &
               nStep_II(iParticle,iGrid), SumChange_II(iParticle,iGrid), &
               DistrMin_II(iParticle,iGrid)
       end do
    end do
    write(*,'(a)') NameRun//': relative errors of f at t'
    write(*,'(a)') ' particle         nR nTheta  nPhi   max error'// &
         '    L1 error    L2 error'
    do iParticle = 1, nParticle
       do iGrid = 1, nGrid
          write(*,'(1x,a,i4,i7,i6,3es12.4)') NameParticle_I(iParticle), &
               2**(iGrid-1)*nCellCoarse_D, Error_VII(:,iParticle,iGrid)
       end do
       write(*,'(a,3f12.2)') ' order coarse to fine'//repeat(' ', 12), &
            Order_VI(:,iParticle)
    end do
    write(*,'(a,es8.1,a)') ' tolerances: |dsum(fV)/sum| <=', TolSum, &
         ', min f >= 0,'
    write(*,'(a,3f5.2)') ' orders of the max, L1 and L2 errors >=', &
         OrderMin_V
    if(IsPass)then
       write(*,'(a)') NameRun//': PASS'
    else
       write(*,'(a)') NameRun//': FAIL'
    end if

    write(*,'(a)') NameRun//': diagnostics (not used for PASS/FAIL)'
    write(*,'(a)') ' angular transport: numerical vs shell-rate reference'
    call write_rotation_errors(AngularError_VII)
    write(*,'(a)') ' shell rate: shell-rate vs exact center-rate reference'
    call write_rotation_errors(PhaseError_VII)

  contains
    !==========================================================================
    subroutine write_rotation_errors(Error_VII)

      ! Same relative norms and grid columns as in the original table.
      real, intent(in):: Error_VII(3,nParticle,nGrid)
      integer:: lParticle, lGrid
      !------------------------------------------------------------------------
      write(*,'(a)') ' particle         nR nTheta  nPhi   max error'// &
           '    L1 error    L2 error'
      do lParticle = 1, nParticle
         do lGrid = 1, nGrid
            write(*,'(1x,a,i4,i7,i6,3es12.4)') NameParticle_I(lParticle), &
                 2**(lGrid-1)*nCellCoarse_D, Error_VII(:,lParticle,lGrid)
         end do
      end do

    end subroutine write_rotation_errors
    !==========================================================================
    subroutine run_DriftRotation3d(nCell_D, Error_VI, SumChange_I, &
         DistrMin_I, nStep_I, AngularError_VI, PhaseError_VI)

      ! One mesh of nCell_D = (nR, nTheta, nPhi) uniform cells: build the
      ! drift mesh, then for each particle set f at t = 0, make the steps
      ! to its final time and compare with the exact f at the cell centers

      integer, intent(in):: nCell_D(3)
      ! For each particle: relative max, L1 and L2 errors, relative change
      ! of sum(f*V), min f over all steps and the number of steps
      real,    intent(out):: Error_VI(3,nParticle), SumChange_I(nParticle), &
           DistrMin_I(nParticle)
      integer, intent(out):: nStep_I(nParticle)
      real, intent(out):: AngularError_VI(3,nParticle), PhaseError_VI(3,nParticle)

      type(DriftMesh):: Mesh
      integer:: nR, nTheta, nPhi, i, j, k, iParticle
      ! Faces (r in m, angles in rad) and cell centers
      real, allocatable:: RFace_I(:), ThetaFace_I(:), PhiFace_I(:), &
           RCell_I(:), ThetaCell_I(:), PhiCell_I(:)
      ! f and its change in one step
      real, allocatable:: Distr_C(:,:,:), Delta_C(:,:,:)
      ! Time, time step and the time left to the final time [s]
      real:: Time, Dt, DtLeft
      ! Angle [rad] of the rotation of a shell at the final time, exact f,
      ! numerical f and volume of a cell
      real:: Angle, Exact, Distr, Volume
      ! Shell width, rotation angle and reference f at the shell rate
      real:: DrShell, AngleShell, ExactShell
      ! sum(f*V) at t = 0; sums of |f - fExact|*V, fExact*V,
      ! (f - fExact)**2*V and fExact**2*V; max |f - fExact| and max fExact
      real:: SumStart, Sum_V(4), Max_I(2)
      ! Same sums and maxima for the two diagnostic comparisons. The
      ! shell-rate error uses the original reference norms as denominators.
      real:: SumAngular_V(4), MaxAngular_I(2), SumPhase_V(2), MaxPhase
      !------------------------------------------------------------------------
      nR = nCell_D(1); nTheta = nCell_D(2); nPhi = nCell_D(3)
      allocate(RFace_I(nR+1), ThetaFace_I(nTheta+1), PhiFace_I(nPhi+1), &
           RCell_I(nR), ThetaCell_I(nTheta), PhiCell_I(nPhi), &
           Distr_C(nPhi,nTheta,nR), Delta_C(nPhi,nTheta,nR))
      ! Uniform faces: r from RMin to RMax, theta from 0 to pi and phi from
      ! 0 to 2*pi (the seam at phi = 0)
      do k = 1, nR+1
         RFace_I(k) = (RMin + (RMax - RMin)*(k - 1)/nR)*rSun
      end do
      do j = 1, nTheta
         ThetaFace_I(j) = cPi*(j - 1)/nTheta
      end do
      ThetaFace_I(nTheta+1) = cPi
      do i = 1, nPhi
         PhiFace_I(i) = cTwoPi*(i - 1)/nPhi
      end do
      PhiFace_I(nPhi+1) = cTwoPi
      RCell_I = 0.5*(RFace_I(1:nR) + RFace_I(2:nR+1))
      ThetaCell_I = 0.5*(ThetaFace_I(1:nTheta) + ThetaFace_I(2:nTheta+1))
      PhiCell_I = 0.5*(PhiFace_I(1:nPhi) + PhiFace_I(2:nPhi+1))

      ! B at the edge midpoints, edge circulations, face integrals and cell
      ! volumes (Steps 1-3 of SP_ModDrift)
      call set_drift_mesh(RFace_I, ThetaFace_I, PhiFace_I, b_rotation, Mesh)

      do iParticle = 1, nParticle
         ! f at t = 0 at the cell centers
         do k = 1, nR; do j = 1, nTheta; do i = 1, nPhi
            Distr_C(i,j,k) = exact_rotation(ThetaCell_I(j), PhiCell_I(i), &
                 0.0)
         end do; end do; end do
         SumStart = sum(Distr_C*Mesh%Volume_C)
         DistrMin_I(iParticle) = minval(Distr_C)

         ! Steps to the final time: iterate_drift reduces Dt to the CFL
         ! limit, the last step ends at the final time
         Time = 0.0
         nStep_I(iParticle) = 0
         do
            DtLeft = tFinal_I(iParticle) - Time
            Dt = DtLeft
            call iterate_drift(Mesh, Momentum_I(iParticle), &
                 Speed_I(iParticle), Charge_I(iParticle), Cfl, Dt, Distr_C, &
                 Delta_C, UseParabolicPhi=UseParabolicPhi)
            Distr_C = Distr_C + Delta_C
            nStep_I(iParticle) = nStep_I(iParticle) + 1
            DistrMin_I(iParticle) = min(DistrMin_I(iParticle), &
                 minval(Distr_C))
            if(Dt >= DtLeft)then
               Time = tFinal_I(iParticle)
               EXIT
            end if
            Time = Time + Dt
            ! iterate_drift stops for f < 0: end the run (the test fails)
            if(DistrMin_I(iParticle) < 0.0) EXIT
         end do

         ! Compare with the exact f at the cell centers: f0 shifted by the
         ! rotation angle Omega(r)*t of the shell
         Sum_V = 0.0
         Max_I = 0.0
         SumAngular_V = 0.0
         MaxAngular_I = 0.0
         SumPhase_V = 0.0
         MaxPhase = 0.0
         do k = 1, nR
            Angle = FluxScale_I(iParticle)*Time/(B0*RCell_I(k)**2)
            DrShell = RFace_I(k+1) - RFace_I(k)
            AngleShell = FluxScale_I(iParticle)*Time &
                 /(B0*(RCell_I(k)**2 + DrShell**2/12))
            do j = 1, nTheta; do i = 1, nPhi
               Exact  = exact_rotation(ThetaCell_I(j), PhiCell_I(i), Angle)
               Distr  = Distr_C(i,j,k)
               Volume = Mesh%Volume_C(i,j,k)
               Sum_V = Sum_V + Volume*[abs(Distr - Exact), Exact, &
                    (Distr - Exact)**2, Exact**2]
               Max_I(1) = max(Max_I(1), abs(Distr - Exact))
               Max_I(2) = max(Max_I(2), Exact)

               ExactShell = exact_rotation(ThetaCell_I(j), PhiCell_I(i), &
                    AngleShell)
               SumAngular_V = SumAngular_V + Volume* &
                    [abs(Distr - ExactShell), ExactShell, &
                     (Distr - ExactShell)**2, ExactShell**2]
               MaxAngular_I(1) = max(MaxAngular_I(1), abs(Distr - ExactShell))
               MaxAngular_I(2) = max(MaxAngular_I(2), ExactShell)
               SumPhase_V = SumPhase_V + Volume* &
                    [abs(ExactShell - Exact), (ExactShell - Exact)**2]
               MaxPhase = max(MaxPhase, abs(ExactShell - Exact))
            end do; end do
         end do
         ! Relative errors as in test_UniSphere3d and the relative change of
         ! the number of particles sum(f*V)
         Error_VI(:,iParticle) = [Max_I(1)/Max_I(2), Sum_V(1)/Sum_V(2), &
              sqrt(Sum_V(3)/Sum_V(4))]
         AngularError_VI(:,iParticle) = [MaxAngular_I(1)/MaxAngular_I(2), &
              SumAngular_V(1)/SumAngular_V(2), &
              sqrt(SumAngular_V(3)/SumAngular_V(4))]
         PhaseError_VI(:,iParticle) = [MaxPhase/Max_I(2), &
              SumPhase_V(1)/Sum_V(2), sqrt(SumPhase_V(2)/Sum_V(4))]
         SumChange_I(iParticle) = &
              (sum(Distr_C*Mesh%Volume_C) - SumStart)/SumStart
      end do

      deallocate(RFace_I, ThetaFace_I, PhiFace_I, RCell_I, ThetaCell_I, &
           PhiCell_I, Distr_C, Delta_C)

    end subroutine run_DriftRotation3d
    !==========================================================================
  end subroutine test_rotation_scheme
  !============================================================================
  function b_rotation(Xyz_D) result(B_D)

    ! B [T] at Xyz_D [m] of test_DriftRotation3d and test_DriftLine3d:
    ! B = a/|a|**2 with a = (cos(theta) e_r + e_z)/B0, where
    ! cos(theta) e_r = z*Xyz_D/r**2

    real, intent(in):: Xyz_D(3)
    real:: B_D(3)

    ! a = B/|B|**2 [1/T]
    real:: BOverB2_D(3)
    !--------------------------------------------------------------------------
    BOverB2_D = (Xyz_D(3)*Xyz_D/sum(Xyz_D**2) + [0.0, 0.0, 1.0])/B0
    B_D = BOverB2_D/sum(BOverB2_D**2)

  end function b_rotation
  !============================================================================
  real function exact_rotation(Theta, Phi, Angle)

    ! Exact f of test_DriftRotation3d and test_DriftLine3d at the
    ! colatitude Theta and longitude Phi [rad] in a shell that has turned
    ! by Angle [rad]: f0(Theta, Phi - Angle), the blob of the module header

    real, intent(in):: Theta, Phi, Angle

    ! cos of the angle between the point and the center of the blob
    real:: CosGamma
    !--------------------------------------------------------------------------
    CosGamma = cos(Theta)*cos(ThetaBlob*cDegToRad) &
         + sin(Theta)*sin(ThetaBlob*cDegToRad) &
         *cos(Phi - Angle - PhiBlob*cDegToRad)
    exact_rotation = exp(-2*(1 - CosGamma)/(WidthBlob*cDegToRad)**2)

  end function exact_rotation
  !============================================================================
  subroutine test_DriftUniform3d

    ! Test of the face integrals of build_drift_mesh (Steps 2-3 of
    ! SP_ModDrift) with a constant curl(B/|B|**2) tilted from the z axis.
    !
    ! Field: a = B/|B|**2 = (Dir x xyz/(2*RMin) + Dir)/B0, where Dir is the
    ! unit vector at TiltDir from the z axis and at the longitude PhiDir.
    ! The two terms are orthogonal, so |a| >= 1/B0 (no null), and
    ! curl(Dir x xyz) = 2*Dir, so curl(a) = Dir/(B0*RMin) is constant. The
    ! exact integral of curl(a) over a face of a cell is curl(a).S, where S
    ! is the area vector of the curved face of the spherical cell (r0, r1,
    ! t0, t1, p0 and p1 are the faces of the cell in r, theta and phi):
    !   phi face p0:   S = (r1**2 - r0**2)/2*(t1 - t0)*e_phi(p0)
    !   theta face t0: S = (r1**2 - r0**2)/2*sin(t0)
    !                      *(cos(t0)*(sin(p1) - sin(p0)),
    !                        cos(t0)*(cos(p0) - cos(p1)), -sin(t0)*(p1 - p0))
    !   r face r0:     S = r0**2*(I2*(sin(p1) - sin(p0)),
    !                        I2*(cos(p0) - cos(p1)),
    !                        (sin(t1)**2 - sin(t0)**2)/2*(p1 - p0)),
    !                  I2 = (t1 - t0)/2 - (sin(2*t1) - sin(2*t0))/4,
    ! and the sum of curl(a).S over the faces of a cell is zero.
    ! build_drift_mesh sums the circulations of a along the 4 edges of each
    ! face, with the chords for the curved edges and a at the middle of the
    ! edges (Stokes), which is second order accurate. Its discrete
    ! divergence (the sum over the faces of a cell, outward) is zero up to
    ! round-off, since each edge is in two faces of the cell with opposite
    ! signs. Volume_C is the exact volume of the spherical cell.
    !
    ! Setup: smooth nonuniform meshes of nR x nTheta x nPhi cells, 4 x 8 x
    ! 16 refined twice by 2 in all directions: the faces are at
    ! r = RMin + (RMax - RMin)*(u + 0.25*u*(1 - u)),
    ! theta = pi*u + 0.15*sin(2*pi*u) and phi = PhiFirst + 2*pi*u +
    ! 0.2*sin(2*pi*u), with u = 0 to 1 in equal steps (the seam at
    ! PhiFirst).
    !
    ! Outputs (on processor 0): a banner, the setup, a table with one row
    ! per mesh: the max error of the integrals over the phi, theta and r
    ! faces, each relative to the max |curl(a).S| of the faces of that
    ! kind, the max over the cells of |sum of the 6 face integrals| over
    ! the sum of their absolute values, and max |Volume_C/V - 1| with the
    ! exact volume V = (r1**3 - r0**3)/3*(cos(t0) - cos(t1))*(p1 - p0)
    ! (its round-off grows on the fine meshes near the poles); the order
    ! of convergence of the three errors (coarse to fine, expected 2); PASS
    ! or FAIL with the tolerances.

    ! Meshes: nR x nTheta x nPhi cells, refined by 2 in all directions
    integer, parameter:: nGrid = 3, nCellCoarse_D(3) = [4, 8, 16]
    ! Direction of curl(a): angle from the z axis and longitude [deg]
    real, parameter:: TiltDir = 35.0, PhiDir = 20.0
    ! Longitude of the first phi face (the seam) [deg]
    real, parameter:: PhiFirst = -21.0
    ! Tolerances: the smallest order of convergence (coarse to fine) of
    ! the face integrals, and the max relative divergence and volume error
    real, parameter:: OrderMin = 1.8, TolDiv = 1e-12, TolVolume = 1e-12

    ! Unit vector of curl(a)
    real:: Dir_D(3)
    ! For each mesh: the relative errors of the phi, theta and r face
    ! integrals, the max relative divergence and the max volume error
    real:: Error_VI(5,nGrid)
    ! Orders of convergence of the three errors (coarse to fine)
    real:: Order_V(3)
    logical:: IsPass
    integer:: iGrid
    ! Title of the banner
    character(len=*), parameter:: NameTitle = 'test_DriftUniform3d: '// &
         'constant curl(B/|B|**2) tilted from z, face integrals'
    character(len=*), parameter:: NameSub = 'test_DriftUniform3d'
    !--------------------------------------------------------------------------
    Dir_D = [sin(TiltDir*cDegToRad)*cos(PhiDir*cDegToRad), &
         sin(TiltDir*cDegToRad)*sin(PhiDir*cDegToRad), cos(TiltDir*cDegToRad)]

    ! Banner and the setup
    if(iProc == 0)then
       write(*,'(/,4x,a,/,4x,a)') NameTitle, repeat('-', len(NameTitle))
       write(*,'(a,es8.1,2(a,f3.1),a)') &
            ' B/|B|**2 = (Dir x xyz/(2*RMin) + Dir)/B0, B0 =', B0, &
            ' T, r = ', RMin, ' to ', RMax, ' Rs'
       write(*,'(2(a,f0.1),a)') ' curl(B/|B|**2) = Dir/(B0*RMin), Dir at ', &
            TiltDir, ' deg from z, phi = ', PhiDir, ' deg'
       write(*,'(a,f0.1,a)') ' nonuniform faces in r, theta and phi, '// &
            'the seam at phi = ', PhiFirst, ' deg'
    end if

    do iGrid = 1, nGrid
       call run_DriftUniform3d(2**(iGrid-1)*nCellCoarse_D, Error_VI(:,iGrid))
    end do
    Order_V = log(Error_VI(1:3,1)/Error_VI(1:3,nGrid)) &
         /log(real(2**(nGrid-1)))
    IsPass = all(Order_V >= OrderMin) .and. all(Error_VI(4,:) <= TolDiv) &
         .and. all(Error_VI(5,:) <= TolVolume)

    if(iProc /= 0) RETURN
    write(*,'(a)') NameSub//': max|integral - curl.S|/max|curl.S| '// &
         'per kind of face'
    write(*,'(a)') '   nR nTheta  nPhi   phi faces theta faces     r faces'// &
         '  div/sum|Q| max|dV/V|'
    do iGrid = 1, nGrid
       write(*,'(i5,i7,i6,3es12.4,2es11.3)') 2**(iGrid-1)*nCellCoarse_D, &
            Error_VI(:,iGrid)
    end do
    write(*,'(a,3f12.2)') ' p: coarse to fine', Order_V
    write(*,'(a,f4.2,2(a,es8.1))') ' tolerances: order >= ', OrderMin, &
         ', div/sum|Q| <=', TolDiv, ', max|dV/V| <=', TolVolume
    if(IsPass)then
       write(*,'(a)') NameSub//': PASS'
    else
       write(*,'(a)') NameSub//': FAIL'
    end if

  contains
    !==========================================================================
    subroutine run_DriftUniform3d(nCell_D, Error_V)

      ! One mesh of nCell_D = (nR, nTheta, nPhi) cells: build the drift
      ! mesh and compare its face integrals and volumes with the exact ones

      integer, intent(in):: nCell_D(3)
      ! Relative errors of the phi, theta and r face integrals, max
      ! relative divergence and max relative volume error
      real, intent(out):: Error_V(5)

      type(DriftMesh):: Mesh
      integer:: nR, nTheta, nPhi, i, j, k, iNext
      ! Faces (r in m, angles in rad)
      real, allocatable:: RFace_I(:), ThetaFace_I(:), PhiFace_I(:)
      ! curl(a) [1/(T*m)], u = 0 to 1 along the faces
      real:: Curl_D(3), u
      ! Faces of a cell: r [m], theta and phi [rad]
      real:: r0, r1, t0, t1, p0, p1
      ! Exact face integral, I2 of the r faces, max errors and max exact
      ! values for the phi, theta and r faces
      real:: Exact, Integral2, MaxError_I(3), MaxExact_I(3)
      ! Outward face integrals of a cell and the exact volume
      real:: Flux_I(6), Volume
      !------------------------------------------------------------------------
      nR = nCell_D(1); nTheta = nCell_D(2); nPhi = nCell_D(3)
      allocate(RFace_I(nR+1), ThetaFace_I(nTheta+1), PhiFace_I(nPhi+1))
      ! Smooth nonuniform faces
      do k = 1, nR+1
         u = real(k - 1)/nR
         RFace_I(k) = (RMin + (RMax - RMin)*(u + 0.25*u*(1 - u)))*rSun
      end do
      do j = 1, nTheta
         u = real(j - 1)/nTheta
         ThetaFace_I(j) = cPi*u + 0.15*sin(cTwoPi*u)
      end do
      ThetaFace_I(nTheta+1) = cPi
      do i = 1, nPhi
         u = real(i - 1)/nPhi
         PhiFace_I(i) = PhiFirst*cDegToRad + cTwoPi*u + 0.2*sin(cTwoPi*u)
      end do
      PhiFace_I(nPhi+1) = PhiFace_I(1) + cTwoPi

      ! B at the edge midpoints, edge circulations, face integrals and cell
      ! volumes (Steps 1-3 of SP_ModDrift)
      call set_drift_mesh(RFace_I, ThetaFace_I, PhiFace_I, b_uniform, Mesh)
      Curl_D = Dir_D/(B0*RMin*rSun)

      ! Phi faces at p0 = PhiFace_I(i)
      MaxError_I = 0.0; MaxExact_I = 0.0
      do k = 1, nR; do j = 1, nTheta; do i = 1, nPhi
         r0 = RFace_I(k); r1 = RFace_I(k+1)
         t0 = ThetaFace_I(j); t1 = ThetaFace_I(j+1)
         p0 = PhiFace_I(i)
         Exact = (r1**2 - r0**2)/2*(t1 - t0) &
              *dot_product(Curl_D, [-sin(p0), cos(p0), 0.0])
         MaxError_I(1) = max(MaxError_I(1), &
              abs(Mesh%CurlPhi_FII(i,j,k) - Exact))
         MaxExact_I(1) = max(MaxExact_I(1), abs(Exact))
      end do; end do; end do
      ! Theta faces at t0 = ThetaFace_I(j), including the poles (S = 0)
      do k = 1, nR; do j = 1, nTheta+1; do i = 1, nPhi
         r0 = RFace_I(k); r1 = RFace_I(k+1)
         t0 = ThetaFace_I(j)
         p0 = PhiFace_I(i); p1 = PhiFace_I(i+1)
         Exact = (r1**2 - r0**2)/2*sin(t0)*dot_product(Curl_D, &
              [cos(t0)*(sin(p1) - sin(p0)), cos(t0)*(cos(p0) - cos(p1)), &
              -sin(t0)*(p1 - p0)])
         MaxError_I(2) = max(MaxError_I(2), &
              abs(Mesh%CurlTheta_IFI(i,j,k) - Exact))
         MaxExact_I(2) = max(MaxExact_I(2), abs(Exact))
      end do; end do; end do
      ! R faces at r0 = RFace_I(k)
      do k = 1, nR+1; do j = 1, nTheta; do i = 1, nPhi
         r0 = RFace_I(k)
         t0 = ThetaFace_I(j); t1 = ThetaFace_I(j+1)
         p0 = PhiFace_I(i); p1 = PhiFace_I(i+1)
         Integral2 = (t1 - t0)/2 - (sin(2*t1) - sin(2*t0))/4
         Exact = r0**2*dot_product(Curl_D, [Integral2*(sin(p1) - sin(p0)), &
              Integral2*(cos(p0) - cos(p1)), &
              (sin(t1)**2 - sin(t0)**2)/2*(p1 - p0)])
         MaxError_I(3) = max(MaxError_I(3), &
              abs(Mesh%CurlR_IIF(i,j,k) - Exact))
         MaxExact_I(3) = max(MaxExact_I(3), abs(Exact))
      end do; end do; end do
      Error_V(1:3) = MaxError_I/MaxExact_I

      ! Discrete divergence and volume of each cell
      Error_V(4:5) = 0.0
      do k = 1, nR; do j = 1, nTheta; do i = 1, nPhi
         iNext = modulo(i, nPhi) + 1
         ! Outward integrals over the 6 faces of the cell
         Flux_I = [Mesh%CurlPhi_FII(iNext,j,k), -Mesh%CurlPhi_FII(i,j,k), &
              Mesh%CurlTheta_IFI(i,j+1,k), -Mesh%CurlTheta_IFI(i,j,k), &
              Mesh%CurlR_IIF(i,j,k+1), -Mesh%CurlR_IIF(i,j,k)]
         Error_V(4) = max(Error_V(4), abs(sum(Flux_I))/sum(abs(Flux_I)))
         Volume = (RFace_I(k+1)**3 - RFace_I(k)**3)/3 &
              *(cos(ThetaFace_I(j)) - cos(ThetaFace_I(j+1))) &
              *(PhiFace_I(i+1) - PhiFace_I(i))
         Error_V(5) = max(Error_V(5), abs(Mesh%Volume_C(i,j,k)/Volume - 1))
      end do; end do; end do

      deallocate(RFace_I, ThetaFace_I, PhiFace_I)

    end subroutine run_DriftUniform3d
    !==========================================================================
    function b_uniform(Xyz_D) result(B_D)

      ! B [T] at Xyz_D [m]: B = a/|a|**2 with
      ! a = (Dir x Xyz_D/(2*RMin) + Dir)/B0

      real, intent(in):: Xyz_D(3)
      real:: B_D(3)

      ! a = B/|B|**2 [1/T]
      real:: BOverB2_D(3)
      !------------------------------------------------------------------------
      BOverB2_D = (cross_product(Dir_D, Xyz_D)/(2*RMin*rSun) + Dir_D)/B0
      B_D = BOverB2_D/sum(BOverB2_D**2)

    end function b_uniform
    !==========================================================================
  end subroutine test_DriftUniform3d
  !============================================================================
  subroutine test_DriftRadial3d

    ! Test of the radial boundary conditions of iterate_drift (LowerBc_II
    ! and UpperBc_II) with a radial drift, run to the steady state.
    !
    ! Field: a = B/|B|**2 = (RMin*sin(theta)/r e_phi + e_z)/B0, so
    ! |a| >= 1/B0 (no null). Since curl(sin(theta)/r e_phi) =
    ! 2*cos(theta)/r**2 e_r,
    !   curl(a) = 2*RMin*cos(theta)/(B0*r**2) e_r,
    ! and v_d = (p*v/(3*q))*curl(a) is radial: outward in the north and
    ! inward in the south for q > 0, the other way for q < 0. v_d is
    ! divergence free (r**2*v_r does not depend on r), so the steady state
    ! of df/dt + v_d.grad(f) = 0 is constant along each radial line and
    ! equals the f at the inflow boundary: the inner one (LowerBc_II) where
    ! v_r > 0 and the outer one (UpperBc_II) where v_r < 0. build_drift_mesh
    ! gives the same flux through all r faces of a radial line and zero
    ! through the theta and phi faces (up to round-off). nTheta is even, so
    ! the equator is a theta face and each cell is in the north or in the
    ! south.
    !
    ! Setup: one mesh of nR x nTheta x nPhi uniform cells (the steady state
    ! is exact on any mesh), f = 0 at t = 0, and the boundary f at the
    ! cell centers (theta, phi) of the boundary cells:
    !   inner (r = RMin): f = 1 + 0.5*sin(theta)*cos(phi),
    !   outer (r = RMax): f = 2 + 0.5*cos(theta)*sin(2*phi).
    ! Two particles: protons and electrons of the same energy, with
    ! opposite v_d. Each run makes steps of the CFL limit until
    ! max |Delta f| <= TolSteady*max f. With the same steps, f2 also starts
    ! from 0, with the ghost f at the outflow faces changed to
    ! DistrGhostOut. iterate_drift uses the ghost f at the inflow faces
    ! only, so f2 = f at all steps. (At the steady state alone, a use of the
    ! outflow ghost f by the limiter would not show.)
    !
    ! Outputs (on processor 0): a banner, the setup and a table with one row
    ! per particle: p*v/(3*q) (its sign gives the direction of v_d), the
    ! inflow boundary in the north, the number of steps to the steady
    ! state, max |f - fInflow|/max fInflow at the steady state (fInflow is
    ! the f at the inflow boundary of the radial line of the cell) and
    ! max |f2 - f|/max fInflow over all steps; PASS or FAIL with the
    ! tolerances.

    ! Mesh nR x nTheta x nPhi (uniform, nTheta even)
    integer, parameter:: nR = 4, nTheta = 8, nPhi = 12
    ! CFL number of the time steps (iterate_drift reduces Dt to it) and a
    ! long time [s] for the input Dt
    real, parameter:: Cfl = 0.8, DtLong = 1e30
    ! Particles: names, rest masses [kg] and charges [C], and the kinetic
    ! energy [MeV]
    integer, parameter:: nParticle = 2
    character(len=8), parameter:: NameParticle_I(nParticle) = &
         ['proton  ', 'electron']
    real, parameter:: Mass_I(nParticle) = [cProtonMass, cElectronMass]
    real, parameter:: Charge_I(nParticle) = &
         [cElectronCharge, -cElectronCharge]
    real, parameter:: EnergyMeV = 10.0
    ! Steady state: max |Delta f| <= TolSteady*max f, at most nStepMax
    ! steps
    real, parameter:: TolSteady = 1e-16
    integer, parameter:: nStepMax = 100000
    ! Ghost f at the outflow faces for f2
    real, parameter:: DistrGhostOut = 50.0
    ! Tolerances of max |f - fInflow|/max fInflow and
    ! max |f2 - f|/max fInflow
    real, parameter:: TolError = 1e-12, TolGhost = 1e-14

    type(DriftMesh):: Mesh
    ! Faces (r in m, angles in rad) and the cell centers in theta and phi
    real:: RFace_I(nR+1), ThetaFace_I(nTheta+1), PhiFace_I(nPhi+1), &
         ThetaCell_I(nTheta), PhiCell_I(nPhi)
    ! f at the inner and outer boundaries, at the inflow boundary of each
    ! radial line, and the boundary f for f2
    real, dimension(nPhi,nTheta):: DistrInner_II, DistrOuter_II, &
         DistrInflow_II, Lower2_II, Upper2_II
    ! Steady f, and f2 (outflow ghost f changed) after the same steps
    real:: Distr_C(nPhi,nTheta,nR), Distr2_C(nPhi,nTheta,nR)
    ! Momentum [kg*m/s] and speed [m/s] of the particle
    real:: Momentum, Speed
    ! For each particle: p*v/(3*q) [V], steps to the steady state,
    ! max |f - fInflow|/max fInflow and max |f2 - f|/max fInflow
    real:: FluxScale_I(nParticle)
    integer:: nStep_I(nParticle)
    real:: Error_I(nParticle), ErrorGhost_I(nParticle)
    ! The inflow boundary in the north
    character(len=5):: NameInflow_I(nParticle)
    logical:: IsPass
    integer:: i, j, k, iParticle
    ! Title of the banner
    character(len=*), parameter:: NameTitle = 'test_DriftRadial3d: '// &
         'radial drift, steady state and inflow boundaries'
    character(len=*), parameter:: NameSub = 'test_DriftRadial3d'
    !--------------------------------------------------------------------------
    ! Uniform faces: r from RMin to RMax, theta from 0 to pi and phi from 0
    ! to 2*pi; the boundary f at the cell centers in theta and phi
    do k = 1, nR+1
       RFace_I(k) = (RMin + (RMax - RMin)*(k - 1)/nR)*rSun
    end do
    do j = 1, nTheta
       ThetaFace_I(j) = cPi*(j - 1)/nTheta
    end do
    ThetaFace_I(nTheta+1) = cPi
    do i = 1, nPhi
       PhiFace_I(i) = cTwoPi*(i - 1)/nPhi
    end do
    PhiFace_I(nPhi+1) = cTwoPi
    ThetaCell_I = 0.5*(ThetaFace_I(1:nTheta) + ThetaFace_I(2:nTheta+1))
    PhiCell_I = 0.5*(PhiFace_I(1:nPhi) + PhiFace_I(2:nPhi+1))
    do j = 1, nTheta; do i = 1, nPhi
       DistrInner_II(i,j) = 1 + 0.5*sin(ThetaCell_I(j))*cos(PhiCell_I(i))
       DistrOuter_II(i,j) = 2 + 0.5*cos(ThetaCell_I(j))*sin(2*PhiCell_I(i))
    end do; end do

    ! Banner and the setup
    if(iProc == 0)then
       write(*,'(/,4x,a,/,4x,a)') NameTitle, repeat('-', len(NameTitle))
       write(*,'(a,es8.1,a)') ' B/|B|**2 = (RMin*sin(theta)/r e_phi '// &
            '+ e_z)/B0, B0 =', B0, ' T'
       write(*,'(2(a,f0.1),a)') ' v_d = (p*v/(3*q))*2*RMin*cos(theta)/'// &
            '(B0*r**2) e_r, r = ', RMin, ' to ', RMax, ' Rs'
       write(*,'(3(a,i0),a,f4.2,a,f0.1,a)') ' mesh ', nR, ' x ', nTheta, &
            ' x ', nPhi, ', CFL = ', Cfl, ', f(t=0) = 0, Ek = ', EnergyMeV, &
            ' MeV'
       write(*,'(a)') ' f at the inner boundary: 1 + 0.5*sin(theta)*cos(phi)'
       write(*,'(a)') ' f at the outer boundary: 2 + 0.5*cos(theta)*sin(2*phi)'
       write(*,'(a,es8.1,a,f0.1)') ' steady: max|Delta f| <=', &
            TolSteady, '*max f; f2: outflow ghost f = ', DistrGhostOut
    end if

    ! B at the edge midpoints, edge circulations, face integrals and cell
    ! volumes (Steps 1-3 of SP_ModDrift)
    call set_drift_mesh(RFace_I, ThetaFace_I, PhiFace_I, b_radial, Mesh)

    do iParticle = 1, nParticle
       call get_particle(EnergyMeV, Mass_I(iParticle), Charge_I(iParticle), &
            Momentum, Speed, FluxScale_I(iParticle))
       ! Inflow boundary of each radial line: v_r has the sign of
       ! q*cos(theta). f2 has DistrGhostOut at the outflow faces.
       do j = 1, nTheta
          if(Charge_I(iParticle)*cos(ThetaCell_I(j)) > 0.0)then
             DistrInflow_II(:,j) = DistrInner_II(:,j)
             Lower2_II(:,j) = DistrInner_II(:,j)
             Upper2_II(:,j) = DistrGhostOut
          else
             DistrInflow_II(:,j) = DistrOuter_II(:,j)
             Lower2_II(:,j) = DistrGhostOut
             Upper2_II(:,j) = DistrOuter_II(:,j)
          end if
       end do
       if(Charge_I(iParticle) > 0.0)then
          NameInflow_I(iParticle) = 'inner'
       else
          NameInflow_I(iParticle) = 'outer'
       end if
       call run_DriftRadial3d(Distr_C, Distr2_C, nStep_I(iParticle), &
            ErrorGhost_I(iParticle))
       ! Compare the steady f with the inflow f of each radial line
       Error_I(iParticle) = 0.0
       do k = 1, nR
          Error_I(iParticle) = max(Error_I(iParticle), &
               maxval(abs(Distr_C(:,:,k) - DistrInflow_II)))
       end do
       Error_I(iParticle) = Error_I(iParticle)/maxval(DistrInflow_II)
       ErrorGhost_I(iParticle) = &
            ErrorGhost_I(iParticle)/maxval(DistrInflow_II)
    end do
    IsPass = all(Error_I <= TolError) .and. all(ErrorGhost_I <= TolGhost)

    if(iProc /= 0) RETURN
    write(*,'(a)') ' particle p*v/(3*q)[V]  inflow(north) nStep '// &
         'max|f-fIn|/max max|f2-f|/max'
    do iParticle = 1, nParticle
       write(*,'(1x,a,es13.4,4x,a,6x,i6,es15.3,es14.3)') &
            NameParticle_I(iParticle), FluxScale_I(iParticle), &
            NameInflow_I(iParticle), nStep_I(iParticle), Error_I(iParticle), &
            ErrorGhost_I(iParticle)
    end do
    write(*,'(2(a,es8.1))') ' tolerances: max|f-fIn|/max <=', TolError, &
         ', max|f2-f|/max <=', TolGhost
    if(IsPass)then
       write(*,'(a)') NameSub//': PASS'
    else
       write(*,'(a)') NameSub//': FAIL'
    end if

  contains
    !==========================================================================
    subroutine run_DriftRadial3d(Distr_C, Distr2_C, nStep, DiffMax)

      ! Steps of the CFL limit from f = f2 = 0 at t = 0: f with the
      ! boundary f DistrInner_II and DistrOuter_II, and f2 with Lower2_II
      ! and Upper2_II (the outflow ghost f changed), until
      ! max |Delta f| <= TolSteady*max f (at most nStepMax steps). DiffMax
      ! is max |f2 - f| over all steps. Uses Momentum, Speed and iParticle.

      real,    intent(out):: Distr_C(nPhi,nTheta,nR), &
           Distr2_C(nPhi,nTheta,nR)
      integer, intent(out):: nStep
      real,    intent(out):: DiffMax

      ! Changes of f and f2 in one step and the time steps [s]
      real:: Delta_C(nPhi,nTheta,nR), Delta2_C(nPhi,nTheta,nR), Dt, Dt2
      integer:: iStep
      !------------------------------------------------------------------------
      Distr_C = 0.0
      Distr2_C = 0.0
      DiffMax = 0.0
      nStep = nStepMax
      do iStep = 1, nStepMax
         Dt = DtLong
         call iterate_drift(Mesh, Momentum, Speed, Charge_I(iParticle), &
              Cfl, Dt, Distr_C, Delta_C, LowerBc_II=DistrInner_II, &
              UpperBc_II=DistrOuter_II)
         Dt2 = DtLong
         call iterate_drift(Mesh, Momentum, Speed, Charge_I(iParticle), &
              Cfl, Dt2, Distr2_C, Delta2_C, LowerBc_II=Lower2_II, &
              UpperBc_II=Upper2_II)
         Distr_C = Distr_C + Delta_C
         Distr2_C = Distr2_C + Delta2_C
         DiffMax = max(DiffMax, maxval(abs(Distr2_C - Distr_C)))
         if(maxval(abs(Delta_C)) <= TolSteady*maxval(Distr_C))then
            nStep = iStep
            EXIT
         end if
      end do

    end subroutine run_DriftRadial3d
    !==========================================================================
    function b_radial(Xyz_D) result(B_D)

      ! B [T] at Xyz_D [m]: B = a/|a|**2 with
      ! a = (RMin*sin(theta)/r e_phi + e_z)/B0,
      ! where sin(theta)/r e_phi = (-y, x, 0)/r**2

      real, intent(in):: Xyz_D(3)
      real:: B_D(3)

      ! a = B/|B|**2 [1/T]
      real:: BOverB2_D(3)
      !------------------------------------------------------------------------
      BOverB2_D = (RMin*rSun*[-Xyz_D(2), Xyz_D(1), 0.0]/sum(Xyz_D**2) &
           + [0.0, 0.0, 1.0])/B0
      B_D = BOverB2_D/sum(BOverB2_D**2)

    end function b_radial
    !==========================================================================
  end subroutine test_DriftRadial3d
  !============================================================================
  subroutine test_DriftLine3d

    ! Test of the drift with f on field lines: the rotation of
    ! test_DriftRotation3d with f on radial lines, coupled in each time step
    ! with the uniform r-theta-phi grid of SP_ModPerpDiffusion, as
    ! diffuseperp_distribution couples Dperp (see test_Line2Sphere3d). The
    ! production driver does not call the drift yet (#DRIFT T stops), so
    ! the test makes each coupled step of Dt itself, from module routines:
    !   1. Steps 1 and 3 of SP_ModPerpDiffusion: interp_distr_intersect
    !      interpolates f on the lines to the points where they cross the
    !      shells r = RPerp_C (linear in r between 2 nodes), and
    !      interp_distr_uniform triangulates these points on each shell and
    !      interpolates f to the cell centers XyzPerp_CB; all processors
    !      get the grid f.
    !   2. iterate_drift advances the grid f over Dt on the drift mesh of
    !      the same grid (see below) in steps limited to the CFL number
    !      Cfl; the last step ends at Dt.
    !   3. Steps 5-7 of SP_ModPerpDiffusion (apply_source_linenode): the
    !      change of the grid f over Dt, divided by Dt, is split into a
    !      gain rate and a relative loss rate, which are interpolated to
    !      the crossing points (bilinear in lon-colat) and to the line nodes
    !      (linear in r) and applied there: f = f*max(0, 1 + Dt*LossRel) +
    !      Dt*Gain.
    ! The two grids are one: build_drift_mesh gets the faces RPerp_F [m],
    ! ThetaPerp_F and PhiPerp_F [rad] of the uniform grid, so the drift
    ! cell (i,j,k) is the cell (iPhiPerp,iThetaPerp,iRPerp) = (i,j,k) of
    ! the uniform grid, in the same storage order (phi, theta, r).
    ! iterate_drift takes the grid f at the cell centers as its cell
    ! averages Distr_C (equal to second order), and its change Delta_C is
    ! the change at the cell centers. The drift mesh is periodic in phi,
    ! has no flux through the poles, and floats at the radial ends (the
    ! rotation has no radial flux).
    !
    ! Setup (lengths in Rs, angles in deg):
    ! - Grid: #DIFFUSIONPERP with nR x nTheta x nPhi cells, Linear in r
    !   from RMin to RMax: 4 x 12 x 24 cells, refined by 2 in all
    !   directions.
    ! - Lines: straight radial lines from RMin to RMax through the centers
    !   of a lat-lon partition of the sphere (nThetaLine rows from the
    !   north pole, nPhiLine columns), split between the processors as in
    !   a run, with nNode nodes uniform in ln(r) and B = B0*(RMin/r)**2:
    !   18 x 36 lines (10 deg) with 13 nodes, refined by 2. The lines only
    !   carry f: their B sets the line volumes of the particle number
    !   (below), and the drift uses b_rotation on the grid.
    ! - f at t = 0 at all nodes and momenta: the blob of
    !   test_DriftRotation3d at the angles of the line, f0(theta, phi).
    ! - Drift: b_rotation at the edge midpoints of the drift mesh
    !   (set_drift_mesh). All momenta drift as a proton of 1 MeV (a
    !   momentum-independent drift, as the coefficients of
    !   test_Line2Sphere3d are), so f is the same at all momenta: the
    !   test advances the grid f of the first momentum and uses its change
    !   at all momenta (a run would call iterate_drift for each momentum).
    ! - Time: nStep coupled steps of Dt to the time t of Omega(RMin)*t =
    !   AngleRun = 90 deg (a quarter turn at RMin, 1/16 turn at RMax): 8
    !   steps on the base grid, refined by 2. Omega(RMin)*Dt = 0.75*dPhi
    !   is below Cfl*dPhi, so iterate_drift makes one step per coupled
    !   step.
    !
    ! Exact solution (as in test_DriftRotation3d): f(r, theta, phi, t) =
    ! f0(theta, phi - Omega(r)*t) with Omega(r) = (p*v/(3*q))/(B0*r**2).
    !
    ! Weights: the line volume that MFLAMPA uses, ds/B at a node (ds =
    ! half the distances to the 2 neighbors, the full distance at the line
    ! ends: Mass_C/n in ModAdvance, VolumeX_I in ModAdvancePoisson), times
    ! the magnetic flux B0*RMin**2*dOmega of the line (dOmega of its
    ! lat-lon cell); this is V = r**2*ds*dOmega. The number of particles
    ! is N = sum(f*V). The rotation keeps N in any range of r, but the
    ! exchange is not conservative: N on the lines changes.
    !
    ! Norms: relative max, L1 and L2 errors as in test_DriftRotation3d,
    ! and the relative change of N, over the nodes of the band
    ! RBandMin < r <= RBandMax: from the first to the next-to-last shell
    ! center of the base grid, the same band for both grids. There, Step
    ! 7 interpolates the rates of two shells, neither of them the last.
    ! The boundary layers are reported (max error), not used in the norms:
    ! - r <= RPerp_C(1): these nodes take the rates of shell 1, so they
    !   turn with the rate of shell 1 (first order in the grid size);
    ! - RPerp_C(nR-1) < r <= RPerp_C(nR), the last layer: Step 1 samples
    !   the last shell partly from the first node above RPerp_C(nR),
    !   which Step 7 does not change; the last shell mixes turned and
    !   unturned f, and these nodes get wrong rates (no convergence);
    ! - r > RPerp_C(nR): not changed by Step 7 (max |f - f0| must be 0).
    !
    ! Diagnostics (the zero drift is also a check):
    ! - zero drift: the same coupled steps with p = v = 0 (iterate_drift
    !   returns zero change), i.e. the exchange alone. Since the nodes get
    !   the change of the grid f, not the grid f, f must not change at all.
    ! - grid only: the drift alone on the same grid from f0 at the cell
    !   centers with the same steps, compared with the exact f at the cell
    !   centers (weights Volume_C, all cells): the transport error without
    !   the exchange.
    !
    ! Outputs (on processor 0): a banner and the setup; a table of checks
    ! with one row per level: the lines in use, nNode, the grid, nStep, the
    ! number of iterate_drift steps, min f over the nodes and momenta, min
    ! grid f over the steps and max |f(p) - f(p=1)|; the errors on the
    ! nodes of the band and the relative change of N in the band and over
    ! all nodes, with the orders of convergence (base to refined) of the
    ! errors; the max errors of the boundary layers; the two diagnostics
    ! (zero drift: max |f - f0|/max f0 and the relative change of N; grid
    ! only: the errors with their orders, the relative change of
    ! sum(f*Volume_C) and min f); the tolerances and PASS or FAIL.
    ! Any number of MPI processors up to the number of lines: the sums are
    ! made per line, and f does not depend on nProc.
    !
    ! Memory: as in test_Line2Sphere3d, the test calls the init routines
    ! with nLine = 0 and allocates the line arrays (nVertexMax nodes per
    ! line) itself; it sets the nodes in use only.

    use ModMpi
    use ModUtilities, ONLY: CON_stop, open_file, close_file
    use ModIoUnit, ONLY: UnitTmp_
    use ModReadParam, ONLY: read_file, read_init, read_line, &
         read_command, n_line_read, lStringLine, read_echo_set
    use SP_ModProc, ONLY: iComm, nProc, iError
    use SP_ModSize, ONLY: nVertexMax
    use SP_ModGrid, ONLY: nP, nMu, nLine, nLat, nLon, nLineAll, iLineAll0, &
         nVertex_B, Used_B, MhData_VIB, State_VIB, LagrID_, X_, Z_, Bx_, &
         Bz_, nMhData, nVar, R_, B_, D_, ilineall_to_lon_lat, &
         get_other_state_var
    use SP_ModDistribution, ONLY: init_dist => init, Distribution_CB
    use SP_ModTurbulence, ONLY: DPerp_CB
    use SP_ModUnit, ONLY: init_unit => init, Io2Si_V, UnitX_
    use SP_ModPerpDiffusion, ONLY: read_param_dperp => read_param, &
         init_dperp => init, interp_distr_intersect, interp_distr_uniform, &
         apply_source_linenode, nRPerp, nThetaPerp, nPhiPerp, RPerp_C, &
         ThetaPerp_C, PhiPerp_C, RPerp_F, ThetaPerp_F, PhiPerp_F

    ! Levels: base and refined by 2 in all directions (grid, lines, nodes
    ! in ln(r) and coupled steps)
    integer, parameter:: nLevel = 2
    ! Base grid nR x nTheta x nPhi, Linear in r from RMin to RMax
    integer, parameter:: nCellBase_D(3) = [4, 12, 24]
    ! Base lines: rows in theta, columns in phi, nodes per line
    integer, parameter:: nThetaLineBase = 18, nPhiLineBase = 36, &
         nNodeBase = 13
    ! Coupled steps on the base grid
    integer, parameter:: nStepBase = 8
    ! Rotation angle at RMin at the final time [deg] and the CFL number
    ! of iterate_drift
    real, parameter:: AngleRun = 90.0, Cfl = 0.8
    ! The particle of all momenta: kinetic energy [MeV]
    real, parameter:: EnergyMeV = 1.0
    ! Band of the norms [Rs]: from the first to the next-to-last shell
    ! center of the base grid
    real, parameter:: RBandMin = RMin + 0.5*(RMax - RMin)/nCellBase_D(1), &
         RBandMax = RMax - 1.5*(RMax - RMin)/nCellBase_D(1)
    ! Tolerances: the smallest orders of convergence (base to refined) of
    ! the max, L1 and L2 errors in the band, and the largest |relative
    ! change of N| in the band on the refined lines
    real, parameter:: OrderMin_V(3) = [0.7, 1.3, 1.2], TolSum = 1e-2

    ! Momentum [kg*m/s], speed [m/s] and p*v/(3*q) [V] of the particle, the
    ! final time [s] and the coupled time step [s]
    real:: Momentum, Speed, FluxScale, tFinal, Dt
    ! Lines and grid of the current level: nodes per line, rows and
    ! columns of lines, distance of the nodes in ln(r), coupled steps
    integer:: nNode, nThetaLine, nPhiLine, nStep
    real:: dLogNode
    ! Drift mesh of the current grid and the number of drift steps
    type(DriftMesh):: Mesh
    integer:: nDriftStep
    ! The test has allocated the line arrays (pointers of SP_ModGrid)
    logical:: IsLineAllocated
    ! For each level, on the line nodes: the relative max, L1, L2 errors in
    ! the band; the relative change of N in the band and on all nodes, min
    ! f, max |f(p) - f(p=1)|, min grid f over the steps; the max errors of
    ! the boundary layers over max f0 (r <= RPerp_C(1), the last layer,
    ! and max |f - f0| for r > RPerp_C(nR)); the lines in use and the drift
    ! steps. Zero drift: max |f - f0|/max f0 and the relative change of N.
    ! Grid only: the relative max, L1, L2 errors, the relative change of
    ! sum(f*Volume_C) and min f over the steps.
    real:: Error_VI(3,nLevel), Check_VI(5,nLevel), Layer_VI(3,nLevel), &
         Zero_VI(2,nLevel), Grid_VI(5,nLevel)
    integer:: nLineUsed_I(nLevel), nDriftStep_I(nLevel)
    ! Orders of convergence (base to refined): line nodes and grid only
    real:: Order_V(3), OrderGrid_V(3)
    logical:: IsPass
    integer:: iLevel
    ! Title of the banner
    character(len=*), parameter:: NameTitle = 'test_DriftLine3d: '// &
         'the rotation with f on radial field lines'
    character(len=*), parameter:: NameSub = 'test_DriftLine3d'
    !--------------------------------------------------------------------------
    ! Unit conversion: Io2Si_V(UnitX_) = Rs [m]
    call init_unit
    IsLineAllocated = .false.
    ! The particle of all momenta and the time of AngleRun at RMin
    call get_particle(EnergyMeV, cProtonMass, cElectronCharge, Momentum, &
         Speed, FluxScale)
    tFinal = AngleRun*cDegToRad*B0*(RMin*Io2Si_V(UnitX_))**2/abs(FluxScale)

    ! Banner and the setup
    if(iProc == 0)then
       write(*,'(/,4x,a,/,4x,a)') NameTitle, repeat('-', len(NameTitle))
       write(*,'(a)') ' B/|B|**2 and f(t=0) of test_DriftRotation3d, '// &
            'f on radial lines'
       write(*,'(2(a,f3.1),3(a,i0),a)') ' grid Linear in r from ', RMin, &
            ' to ', RMax, ' Rs, ', nCellBase_D(1), ' x ', nCellBase_D(2), &
            ' x ', nCellBase_D(3), ' cells, refined 2x in all'
       write(*,'(3(a,i0),a)') ' lines ', nThetaLineBase, ' x ', &
            nPhiLineBase, ' with ', nNodeBase, &
            ' nodes uniform in ln(r), B = B0*(RMin/r)**2, refined 2x'
       write(*,'(a,es11.4,a,es11.4,a)') &
            ' all momenta: proton 1 MeV, p*v/(3*q) =', FluxScale, &
            ' V, t =', tFinal, ' s'
       write(*,'(a,f0.1,a,i0,a,f4.2)') ' Omega(RMin)*t = ', AngleRun, &
            ' deg in ', nStepBase, ' coupled steps (base), CFL = ', Cfl
       write(*,'(a)') ' each step: f lines -> grid (Steps 1, 3), drift, '// &
            'change -> nodes (Steps 5-7)'
       write(*,'(2(a,f4.2),a)') ' N = sum(f*V), V = (ds/B)*B0*RMin**2'// &
            '*dOmega; band ', RBandMin, ' < r <= ', RBandMax, ' Rs'
    end if

    do iLevel = 1, nLevel
       call run_DriftLine3d(iLevel, IsZeroDrift=.false.)
       call run_DriftLine3d(iLevel, IsZeroDrift=.true.)
    end do

    ! Free the line arrays
    deallocate(MhData_VIB, State_VIB, nVertex_B, Used_B, Distribution_CB, &
         DPerp_CB)
    nLine = 0

    Order_V = log(Error_VI(:,1)/Error_VI(:,nLevel))/log(real(2**(nLevel-1)))
    OrderGrid_V = log(Grid_VI(1:3,1)/Grid_VI(1:3,nLevel)) &
         /log(real(2**(nLevel-1)))
    ! The last three checks are exact: max |change| <= 0 means no change
    IsPass = all(Order_V >= OrderMin_V) &
         .and. abs(Check_VI(1,nLevel)) <= TolSum &
         .and. all(Check_VI(3,:) >= 0.0) .and. all(Check_VI(5,:) >= 0.0) &
         .and. maxval(abs(Check_VI(4,:))) <= 0.0 &
         .and. maxval(abs(Layer_VI(3,:))) <= 0.0 &
         .and. maxval(abs(Zero_VI)) <= 0.0
    do iLevel = 1, nLevel
       IsPass = IsPass .and. nLineUsed_I(iLevel) == &
            4**(iLevel-1)*nThetaLineBase*nPhiLineBase
    end do

    if(iProc /= 0) RETURN
    write(*,'(a)') ' lines nNode  nR nTheta nPhi nStep drift'// &
         '      min f min f grid max|f-f(p=1)|'
    do iLevel = 1, nLevel
       write(*,'(i6,i6,i4,i7,i5,2i6,2es11.3,es14.3)') &
            nLineUsed_I(iLevel), 2**(iLevel-1)*(nNodeBase-1)+1, &
            2**(iLevel-1)*nCellBase_D, 2**(iLevel-1)*nStepBase, &
            nDriftStep_I(iLevel), Check_VI(3,iLevel), Check_VI(5,iLevel), &
            Check_VI(4,iLevel)
    end do
    write(*,'(a)') NameSub//': relative errors of f at t in the band, '// &
         'relative change of N'
    write(*,'(a)') ' lines        nNode   max error    L1 error'// &
         '    L2 error  dN/N band   dN/N all'
    do iLevel = 1, nLevel
       write(*,'(i4,a,i4,i7,3es12.4,2es11.3)') &
            2**(iLevel-1)*nThetaLineBase, ' x', 2**(iLevel-1)*nPhiLineBase, &
            2**(iLevel-1)*(nNodeBase-1)+1, Error_VI(:,iLevel), &
            Check_VI(1:2,iLevel)
    end do
    write(*,'(a,3f12.2)') ' order base to refined', Order_V
    write(*,'(a)') NameSub//': boundary layers, max|f - fExact|/max f0 '// &
         '(not in the norms)'
    write(*,'(a)') ' lines        nNode r<=RPerp_C(1) last layer'// &
         ' r>RPerp_C(nR): max|f-f0|'
    do iLevel = 1, nLevel
       write(*,'(i4,a,i4,i7,es13.3,es11.3,es11.3)') &
            2**(iLevel-1)*nThetaLineBase, ' x', 2**(iLevel-1)*nPhiLineBase, &
            2**(iLevel-1)*(nNodeBase-1)+1, Layer_VI(:,iLevel)
    end do
    write(*,'(a)') NameSub//': zero drift (p = 0: the exchange alone)'
    write(*,'(a)') ' lines        nNode max|f-f0|/max dsum(fV)/sum'
    do iLevel = 1, nLevel
       write(*,'(i4,a,i4,i7,es15.3,es13.3)') 2**(iLevel-1)*nThetaLineBase, &
            ' x', 2**(iLevel-1)*nPhiLineBase, 2**(iLevel-1)*(nNodeBase-1)+1, &
            Zero_VI(:,iLevel)
    end do
    write(*,'(a)') NameSub//': grid only (the drift alone from f0 at '// &
         'the cell centers)'
    write(*,'(a)') '  nR nTheta  nPhi   max error    L1 error    L2 error'// &
         ' dsum(fV)/sum      min f'
    do iLevel = 1, nLevel
       write(*,'(i4,i7,i6,3es12.4,es13.3,es11.3)') &
            2**(iLevel-1)*nCellBase_D, Grid_VI(:,iLevel)
    end do
    write(*,'(a,3f12.2)') ' order base to refined', OrderGrid_V
    write(*,'(a,3f5.2)') ' tolerances: orders of the max, L1 and L2 '// &
         'errors >=', OrderMin_V
    write(*,'(a,es8.1,a)') ' |dN/N band| <=', TolSum, ' (refined), '// &
         'min f >= 0, f(p) = f(p=1),'
    write(*,'(a)') ' f unchanged for r > RPerp_C(nR) and for zero drift'
    if(IsPass)then
       write(*,'(a)') NameSub//': PASS'
    else
       write(*,'(a)') NameSub//': FAIL'
    end if

  contains
    !==========================================================================
    subroutine run_DriftLine3d(iLevel, IsZeroDrift)

      ! One run on the grid and lines of level iLevel (1: base, 2:
      ! refined): read the grid, set the lines and f at t = 0, make the
      ! coupled steps to tFinal and compare f on the line nodes with the
      ! exact f. IsZeroDrift: the drift has p = v = 0 (no change), so the
      ! exchange runs alone; otherwise the drift alone on the grid (grid
      ! only) follows.

      integer, intent(in):: iLevel
      logical, intent(in):: IsZeroDrift

      ! Grid f (all momenta), its value before the drift, and df/dt over Dt
      real, allocatable:: Distr_4D(:,:,:,:), DistrOld_4D(:,:,:,:), &
           Source_4D(:,:,:,:)
      ! Grid f of the first momentum and its change over Dt
      real, allocatable:: Distr_C(:,:,:), Change_C(:,:,:)
      ! Time step of apply_source_linenode at the line nodes
      real, allocatable:: DtLine_CB(:,:,:)
      ! Sums over the nodes of each line, zero for the lines of the other
      ! processors (so they do not depend on nProc): N at t = 0 and at t
      ! over all nodes and over the band, and over the band
      ! sum(|f - fExact|*V), sum(fExact*V), sum((f - fExact)**2*V) and
      ! sum(fExact**2*V)
      integer, parameter:: nSum = 8
      real, allocatable:: Sum_VI(:,:)
      real:: Sum_V(nSum)
      ! In the band: max |f - fExact| and max fExact; over all nodes and
      ! momenta: max |f(p) - f(p=1)|, max |f - f0| and max f0; the max
      ! |f - fExact| for r <= RPerp_C(1) and in the last layer, and max
      ! |f - f0| for r > RPerp_C(nR)
      real:: Max_I(8)
      ! min f over all nodes and momenta, min grid f over the steps
      real:: DistrMin, DistrMinGrid
      ! Momentum and speed of the drift
      real:: MomentumRun, SpeedRun
      ! Grid only: sum(f*Volume_C) at t = 0, sums and maxima as above
      real:: SumStart, SumGrid_V(4), MaxGrid_I(2)
      ! Exact and numerical f, f0, line volume, angles of a line [rad], r
      ! of a node [Rs] and [m], rotation angle [rad]
      real:: Exact, Distr, Distr0, Volume, Theta, Phi, r, rSi, Angle
      integer:: iStep, iP, iLine, iLineAll, iLat, iLon, iX, i, j, k
      !------------------------------------------------------------------------
      nNode = 2**(iLevel-1)*(nNodeBase-1) + 1
      nThetaLine = 2**(iLevel-1)*nThetaLineBase
      nPhiLine = 2**(iLevel-1)*nPhiLineBase
      nStep = 2**(iLevel-1)*nStepBase
      Dt = tFinal/nStep
      if(IsZeroDrift)then
         MomentumRun = 0.0; SpeedRun = 0.0
      else
         MomentumRun = Momentum; SpeedRun = Speed
      end if

      ! Grid, lines and f at t = 0; the drift mesh of the grid with the
      ! B of test_DriftRotation3d at the edge midpoints
      call set_param_drift_line(2**(iLevel-1)*nCellBase_D)
      call set_lines_drift
      call set_drift_mesh(RPerp_F, ThetaPerp_F, PhiPerp_F, b_rotation, Mesh)

      allocate(Distr_4D(0:nP+1,nPhiPerp,nThetaPerp,nRPerp), &
           DistrOld_4D(nP,nPhiPerp,nThetaPerp,nRPerp), &
           Source_4D(0:nP+1,nPhiPerp,nThetaPerp,nRPerp), &
           Distr_C(nPhiPerp,nThetaPerp,nRPerp), &
           Change_C(nPhiPerp,nThetaPerp,nRPerp))
      ! Time step of the line update on the nodes in use
      allocate(DtLine_CB(nP,nVertexMax,nLine))
      DtLine_CB(:,1:nNode,:) = Dt

      ! Coupled steps
      nDriftStep = 0
      DistrMinGrid = huge(1.0)
      do iStep = 1, nStep
         ! 1. Steps 1 and 3: f on the lines to the grid (all processors)
         call interp_distr_intersect
         call interp_distr_uniform(Distr_4D)
         DistrOld_4D = Distr_4D(1:nP,:,:,:)
         ! 2. The grid f of the first momentum drifts over Dt; f and the
         ! drift do not depend on p, so its change is used at all momenta
         Distr_C = Distr_4D(1,:,:,:)
         call advance_drift(Distr_C, MomentumRun, SpeedRun)
         DistrMinGrid = min(DistrMinGrid, minval(Distr_C))
         Change_C = Distr_C - Distr_4D(1,:,:,:)
         Source_4D = 0.0
         do iP = 1, nP
            Source_4D(iP,:,:,:) = Change_C/Dt
         end do
         ! 3. Steps 5-7: the change of the grid f to the line nodes
         call apply_source_linenode(Source_4D, DistrOld_4D, DtLine_CB)
      end do

      ! Compare with the exact f on the lines of this processor. All
      ! momenta have the same f: check it and use the first momentum. f at
      ! t = 0 is f0 = exact_rotation(Theta, Phi, 0.0) at all nodes.
      allocate(Sum_VI(nSum,nLineAll))
      Sum_VI = 0.0
      Max_I = 0.0
      DistrMin = huge(1.0)
      do iLine = 1, nLine
         if(.not.Used_B(iLine)) CYCLE
         iLineAll = iLineAll0 + iLine
         call line_angles(iLine, iLat, iLon, Theta, Phi)
         Distr0 = exact_rotation(Theta, Phi, 0.0)
         do iX = 1, nVertex_B(iLine)
            r = State_VIB(R_,iX,iLine)
            rSi = r*Io2Si_V(UnitX_)
            Angle = FluxScale*tFinal/(B0*rSi**2)
            if(IsZeroDrift) Angle = 0.0
            Exact  = exact_rotation(Theta, Phi, Angle)
            Distr  = Distribution_CB(1,1,iX,iLine)
            Volume = volume_node(iLine, iX)
            ! N at t = 0 and t over all nodes
            Sum_VI(1:2,iLineAll) = Sum_VI(1:2,iLineAll) + Volume* &
                 [Distr0, Distr]
            if(r > RBandMin .and. r <= RBandMax)then
               ! The band: N at t = 0 and t, and the sums of the errors
               Sum_VI(3:nSum,iLineAll) = Sum_VI(3:nSum,iLineAll) + Volume* &
                    [Distr0, Distr, abs(Distr - Exact), Exact, &
                    (Distr - Exact)**2, Exact**2]
               Max_I(1) = max(Max_I(1), abs(Distr - Exact))
               Max_I(2) = max(Max_I(2), Exact)
            else if(rSi <= RPerp_C(1))then
               ! Below the first shell center: the rates of shell 1
               Max_I(6) = max(Max_I(6), abs(Distr - Exact))
            else if(rSi > RPerp_C(nRPerp))then
               ! Above the last shell center: not changed by Step 7
               Max_I(8) = max(Max_I(8), abs(Distr - Distr0))
            else if(rSi > RPerp_C(nRPerp-1))then
               ! The last layer, between the last two shell centers
               Max_I(7) = max(Max_I(7), abs(Distr - Exact))
            end if
            Max_I(3) = max(Max_I(3), &
                 maxval(abs(Distribution_CB(1:nP,1,iX,iLine) - Distr)))
            Max_I(4) = max(Max_I(4), &
                 maxval(abs(Distribution_CB(1:nP,1:nMu,iX,iLine) - Distr0)))
            Max_I(5) = max(Max_I(5), Distr0)
            DistrMin = min(DistrMin, &
                 minval(Distribution_CB(1:nP,1:nMu,iX,iLine)))
         end do
      end do
      ! Collect the sums of all lines and add them up in the same order on
      ! every processor; collect the extrema
      call MPI_allreduce(MPI_IN_PLACE, Sum_VI, nSum*nLineAll, MPI_REAL, &
           MPI_SUM, iComm, iError)
      Sum_V = 0.0
      do iLineAll = 1, nLineAll
         Sum_V = Sum_V + Sum_VI(:,iLineAll)
      end do
      call MPI_allreduce(MPI_IN_PLACE, Max_I, 8, MPI_REAL, MPI_MAX, &
           iComm, iError)
      call MPI_allreduce(MPI_IN_PLACE, DistrMin, 1, MPI_REAL, MPI_MIN, &
           iComm, iError)

      if(IsZeroDrift)then
         ! The exchange alone: f must not change
         Zero_VI(:,iLevel) = [Max_I(4)/Max_I(5), &
              (Sum_V(2) - Sum_V(1))/Sum_V(1)]
      else
         Error_VI(:,iLevel) = [Max_I(1)/Max_I(2), Sum_V(5)/Sum_V(6), &
              sqrt(Sum_V(7)/Sum_V(8))]
         Check_VI(:,iLevel) = [(Sum_V(4) - Sum_V(3))/Sum_V(3), &
              (Sum_V(2) - Sum_V(1))/Sum_V(1), DistrMin, Max_I(3), &
              DistrMinGrid]
         Layer_VI(:,iLevel) = Max_I(6:8)/Max_I(5)
         ! The lines in use (check_dist_neg drops a line with f < 0)
         nLineUsed_I(iLevel) = count(Used_B(1:nLine))
         call MPI_allreduce(MPI_IN_PLACE, nLineUsed_I(iLevel), 1, &
              MPI_INTEGER, MPI_SUM, iComm, iError)
         nDriftStep_I(iLevel) = nDriftStep

         ! Grid only: the drift alone from f0 at the cell centers, the same
         ! steps, compared with the exact f at the cell centers
         do k = 1, nRPerp; do j = 1, nThetaPerp; do i = 1, nPhiPerp
            Distr_C(i,j,k) = exact_rotation(ThetaPerp_C(j), PhiPerp_C(i), 0.0)
         end do; end do; end do
         SumStart = sum(Distr_C*Mesh%Volume_C)
         Grid_VI(5,iLevel) = minval(Distr_C)
         do iStep = 1, nStep
            call advance_drift(Distr_C, Momentum, Speed)
            Grid_VI(5,iLevel) = min(Grid_VI(5,iLevel), minval(Distr_C))
         end do
         SumGrid_V = 0.0
         MaxGrid_I = 0.0
         do k = 1, nRPerp
            Angle = FluxScale*tFinal/(B0*RPerp_C(k)**2)
            do j = 1, nThetaPerp; do i = 1, nPhiPerp
               Exact = exact_rotation(ThetaPerp_C(j), PhiPerp_C(i), Angle)
               Distr = Distr_C(i,j,k)
               Volume = Mesh%Volume_C(i,j,k)
               SumGrid_V = SumGrid_V + Volume*[abs(Distr - Exact), Exact, &
                    (Distr - Exact)**2, Exact**2]
               MaxGrid_I(1) = max(MaxGrid_I(1), abs(Distr - Exact))
               MaxGrid_I(2) = max(MaxGrid_I(2), Exact)
            end do; end do
         end do
         Grid_VI(1:4,iLevel) = [MaxGrid_I(1)/MaxGrid_I(2), &
              SumGrid_V(1)/SumGrid_V(2), sqrt(SumGrid_V(3)/SumGrid_V(4)), &
              (sum(Distr_C*Mesh%Volume_C) - SumStart)/SumStart]
      end if

      deallocate(Distr_4D, DistrOld_4D, Source_4D, Distr_C, Change_C, &
           DtLine_CB, Sum_VI)

    end subroutine run_DriftLine3d
    !==========================================================================
    subroutine advance_drift(Distr_C, MomentumIn, SpeedIn)

      ! Advance the grid f of one momentum over the coupled step Dt with
      ! iterate_drift (a proton of momentum MomentumIn and speed SpeedIn):
      ! its steps are limited to the CFL number Cfl, and the last one ends
      ! at Dt, as in test_DriftRotation3d

      real, intent(inout):: Distr_C(:,:,:)
      real, intent(in):: MomentumIn, SpeedIn

      ! Change of f in one drift step, the time [s] since the start of the
      ! coupled step, the time left and the drift time step [s]
      real:: Delta_C(nPhiPerp,nThetaPerp,nRPerp), Time, DtLeft, DtDrift
      !------------------------------------------------------------------------
      Time = 0.0
      do
         DtLeft = Dt - Time
         DtDrift = DtLeft
         call iterate_drift(Mesh, MomentumIn, SpeedIn, cElectronCharge, &
              Cfl, DtDrift, Distr_C, Delta_C)
         Distr_C = Distr_C + Delta_C
         nDriftStep = nDriftStep + 1
         if(DtDrift >= DtLeft) EXIT
         Time = Time + DtDrift
      end do

    end subroutine advance_drift
    !==========================================================================
    subroutine set_lines_drift

      ! Lines of this processor (nNode nodes, nThetaLine x nPhiLine lines),
      ! the background along them, f at t = 0 at all momenta and Dperp = 0
      ! (interp_distr_intersect interpolates it too). The lines are split
      ! between the processors as in init of SP_ModGrid; the line arrays
      ! get the shapes of a run (see the memory note above).

      integer:: iLine, iX, iLat, iLon
      ! Angles of the line [rad], its direction, r of a node [Rs]
      real:: Theta, Phi, Dir_D(3), r
      character(len=*), parameter:: NameSub = 'set_lines_drift'
      !------------------------------------------------------------------------
      ! Lines of this processor: iLineAll0+1 to iLineAll0+nLine
      nLat = nThetaLine; nLon = nPhiLine; nLineAll = nLat*nLon
      if(nLineAll < nProc) call CON_stop(NameSub//': nProc > nLineAll')
      iLineAll0 = (iProc*nLineAll)/nProc
      nLine = ((iProc + 1)*nLineAll)/nProc - iLineAll0

      ! Line arrays with nVertexMax nodes per line, as in a run
      if(IsLineAllocated) deallocate(MhData_VIB, State_VIB, nVertex_B, &
           Used_B)
      allocate(MhData_VIB(LagrID_:nMhData,nVertexMax,nLine), &
           State_VIB(nMhData+1:nVar,nVertexMax,nLine), nVertex_B(nLine), &
           Used_B(nLine))
      IsLineAllocated = .true.
      if(allocated(Distribution_CB)) deallocate(Distribution_CB)
      allocate(Distribution_CB(0:nP+1,nMu,nVertexMax,nLine))
      if(allocated(DPerp_CB)) deallocate(DPerp_CB)
      allocate(DPerp_CB(nP,nVertexMax,nLine))
      nVertex_B = nNode
      Used_B = .true.

      ! Background: radial lines, nodes uniform in ln(r), B ~ 1/r**2, and
      ! the other MHD data zero as in init_stand_alone
      dLogNode = log(RMax/RMin)/(nNode - 1)
      do iLine = 1, nLine
         call line_angles(iLine, iLat, iLon, Theta, Phi)
         Dir_D = [sin(Theta)*cos(Phi), sin(Theta)*sin(Phi), cos(Theta)]
         do iX = 1, nNode
            r = RMin*exp((iX - 1)*dLogNode)
            MhData_VIB(:,iX,iLine) = 0.0
            MhData_VIB(LagrID_,iX,iLine) = real(iX)
            MhData_VIB(X_:Z_,iX,iLine) = r*Dir_D
            MhData_VIB(Bx_:Bz_,iX,iLine) = B0*(RMin/r)**2*Dir_D
            State_VIB(:,iX,iLine) = 0.0
         end do
      end do
      ! B, distances, r etc. along the lines (State_VIB), as in a run
      call get_other_state_var

      ! f at t = 0 (the blob at the angles of the line) and Dperp = 0
      do iLine = 1, nLine
         call line_angles(iLine, iLat, iLon, Theta, Phi)
         Distribution_CB(:,:,1:nNode,iLine) = exact_rotation(Theta, Phi, 0.0)
         DPerp_CB(:,1:nNode,iLine) = 0.0
      end do

    end subroutine set_lines_drift
    !==========================================================================
    subroutine line_angles(iLine, iLat, iLon, Theta, Phi)

      ! Row iLat, column iLon, colatitude Theta and longitude Phi [rad] of
      ! the line iLine of this processor: the center of its lat-lon cell

      integer, intent(in) :: iLine
      integer, intent(out):: iLat, iLon
      real,    intent(out):: Theta, Phi
      !------------------------------------------------------------------------
      call ilineall_to_lon_lat(iLineAll0 + iLine, iLon, iLat)
      Theta = (iLat - 0.5)*cPi/nThetaLine
      Phi   = (iLon - 0.5)*cTwoPi/nPhiLine

    end subroutine line_angles
    !==========================================================================
    real function volume_node(iLine, iX)

      ! Line volume [Rs**3] of node iX of line iLine of this processor: ds/B
      ! as MFLAMPA uses it (ds = half the distances to the 2 neighbors, the
      ! full distance at the line ends), times the magnetic flux
      ! B0*RMin**2*dOmega of the line, dOmega of its lat-lon cell

      integer, intent(in):: iLine, iX

      integer:: iLat, iLon, iEnd
      real:: Theta, Phi, dTheta, Ds
      !------------------------------------------------------------------------
      iEnd = nVertex_B(iLine)
      if(iX == 1)then
         Ds = State_VIB(D_,1,iLine)
      else if(iX == iEnd)then
         Ds = State_VIB(D_,iEnd-1,iLine)
      else
         Ds = 0.5*(State_VIB(D_,iX-1,iLine) + State_VIB(D_,iX,iLine))
      end if
      call line_angles(iLine, iLat, iLon, Theta, Phi)
      dTheta = cPi/nThetaLine
      volume_node = Ds/State_VIB(B_,iX,iLine)*B0*RMin**2*cTwoPi/nPhiLine &
           *(cos(Theta - 0.5*dTheta) - cos(Theta + 0.5*dTheta))

    end function volume_node
    !==========================================================================
    subroutine set_param_drift_line(nCell_D)

      ! Read #DIFFUSIONPERP with read_param of SP_ModPerpDiffusion, as a
      ! run does: the uniform grid of nCell_D = (nR, nTheta, nPhi) cells,
      ! Linear in r from RMin to RMax (DPerpRatio = 0, Dperp is not used
      ! here). The command is written into a file, read and broadcast by
      ! ModReadParam; the file is deleted after reading. Then init of
      ! SP_ModDistribution (momentum grid, first call only) and init of
      ! SP_ModPerpDiffusion (grid, face areas and volumes) with nLine = 0.

      integer, intent(in):: nCell_D(3)

      character(len=*), parameter:: NameParamFile = &
           'test_driftline_PARAM.in'
      character(len=*), parameter:: StringTab = char(9)//char(9)//char(9)
      character(len=lStringLine):: NameCommand
      character(len=*), parameter:: NameSub = 'set_param_drift_line'
      !------------------------------------------------------------------------
      if(iProc == 0)then
         call open_file(File=NameParamFile, NameCaller=NameSub)
         write(UnitTmp_,'(a)')      '#DIFFUSIONPERP'
         write(UnitTmp_,'(a)')      'T'//StringTab//'UseDiffusionPerp'
         write(UnitTmp_,'(a)')      'UseDPerpRatio'//StringTab//'TypeDPerp'
         write(UnitTmp_,'(es22.15,a)') 0.0, StringTab//'DPerpRatio'
         write(UnitTmp_,'(i0,a)')   nCell_D(1), StringTab//'nRPerp'
         write(UnitTmp_,'(f0.2,a)') RMin, StringTab//'RMinPerp'
         write(UnitTmp_,'(f0.2,a)') RMax, StringTab//'RMaxPerp'
         write(UnitTmp_,'(a)')      'Linear'//StringTab//'ScaleRPerp'
         write(UnitTmp_,'(i0,a)')   nCell_D(2), StringTab//'nThetaPerp'
         write(UnitTmp_,'(i0,a)')   nCell_D(3), StringTab//'nPhiPerp'
         write(UnitTmp_,'(a)')      'F'//StringTab//'DoTestDPerp'
         call close_file(NameCaller=NameSub)
      end if
      ! Quiet: no 'read and broadcast' line, and no echo of the
      ! parameters (read_file turns the echo on, on processor 0)
      call read_file(NameParamFile, iComm, IsVerbose=.false.)
      call read_echo_set(.false.)
      if(iProc == 0)then
         call open_file(File=NameParamFile, Status='old', NameCaller=NameSub)
         call close_file(Status='delete', NameCaller=NameSub)
      end if
      call read_init(nLineIn=n_line_read())
      do
         if(.not.read_line()) EXIT
         if(.not.read_command(NameCommand)) CYCLE
         select case(NameCommand)
         case('#DIFFUSIONPERP')
            call read_param_dperp(NameCommand)
         case default
            call CON_stop(NameSub//': unknown command '//NameCommand)
         end select
      end do
      ! Momentum grid and the uniform grid, with no lines
      nLine = 0
      call init_dist
      call init_dperp
      ! read_param changes an odd nTheta, and nR if it is less than nProc
      if(nRPerp /= nCell_D(1) .or. nThetaPerp /= nCell_D(2) .or. &
           nPhiPerp /= nCell_D(3)) call CON_stop(NameSub// &
           ': grid changed by read_param (odd nTheta or nR < nProc?)')

    end subroutine set_param_drift_line
    !==========================================================================
  end subroutine test_DriftLine3d
  !============================================================================
  subroutine set_drift_mesh(RFace_I, ThetaFace_I, PhiFace_I, b_field, Mesh)

    ! Step 1 of SP_ModDrift for an analytic field: the Cartesian B of
    ! b_field at the midpoints of all edges (see the header of SP_ModDrift),
    ! then build_drift_mesh (Steps 2-3). RFace_I is in m, the angles in rad.

    real, intent(in):: RFace_I(:), ThetaFace_I(:), PhiFace_I(:)
    interface
       function b_field(Xyz_D) result(B_D)
         ! B [T] at the point Xyz_D [m]
         real, intent(in):: Xyz_D(3)
         real:: B_D(3)
       end function b_field
    end interface
    type(DriftMesh), intent(out):: Mesh

    integer:: nR, nTheta, nPhi, i, j, k
    ! B at the midpoints of the r, theta and phi edges
    real, allocatable:: BxyzR_DIII(:,:,:,:), BxyzTheta_DIII(:,:,:,:), &
         BxyzPhi_DIII(:,:,:,:)
    ! Midpoint of an edge
    real:: Xyz_D(3)
    !--------------------------------------------------------------------------
    nR = size(RFace_I) - 1
    nTheta = size(ThetaFace_I) - 1
    nPhi = size(PhiFace_I) - 1
    allocate(BxyzR_DIII(3,nPhi,nTheta+1,nR), &
         BxyzTheta_DIII(3,nPhi,nTheta,nR+1), &
         BxyzPhi_DIII(3,nPhi,nTheta+1,nR+1))
    ! The r edges at ThetaFace_I(j) and PhiFace_I(i)
    do k = 1, nR; do j = 1, nTheta+1; do i = 1, nPhi
       call sph_to_xyz(0.5*(RFace_I(k) + RFace_I(k+1)), ThetaFace_I(j), &
            PhiFace_I(i), Xyz_D)
       BxyzR_DIII(:,i,j,k) = b_field(Xyz_D)
    end do; end do; end do
    do k = 1, nR+1
       ! The theta edges at RFace_I(k) and PhiFace_I(i)
       do j = 1, nTheta; do i = 1, nPhi
          call sph_to_xyz(RFace_I(k), &
               0.5*(ThetaFace_I(j) + ThetaFace_I(j+1)), PhiFace_I(i), Xyz_D)
          BxyzTheta_DIII(:,i,j,k) = b_field(Xyz_D)
       end do; end do
       ! The phi edges at RFace_I(k) and ThetaFace_I(j)
       do j = 1, nTheta+1; do i = 1, nPhi
          call sph_to_xyz(RFace_I(k), ThetaFace_I(j), &
               0.5*(PhiFace_I(i) + PhiFace_I(i+1)), Xyz_D)
          BxyzPhi_DIII(:,i,j,k) = b_field(Xyz_D)
       end do; end do
    end do
    call build_drift_mesh(RFace_I, ThetaFace_I, PhiFace_I, BxyzR_DIII, &
         BxyzTheta_DIII, BxyzPhi_DIII, Mesh)
    deallocate(BxyzR_DIII, BxyzTheta_DIII, BxyzPhi_DIII)

  end subroutine set_drift_mesh
  !============================================================================
  subroutine get_particle(EnergyMeV, Mass, Charge, Momentum, Speed, &
       FluxScale)

    ! Momentum [kg*m/s], speed [m/s] and p*v/(3*q) [V = T*m**2/s] of a
    ! particle with the kinetic energy Ek = EnergyMeV [MeV], the rest mass
    ! Mass [kg] and the charge Charge [C]:
    ! p*c = sqrt(Ek*(Ek + 2*m*c**2)) and v = p*c**2/(Ek + m*c**2)

    real, intent(in):: EnergyMeV, Mass, Charge
    real, intent(out):: Momentum, Speed, FluxScale

    ! Kinetic and rest energies [J]
    real:: Energy, RestEnergy
    !--------------------------------------------------------------------------
    Energy = EnergyMeV*cMeV
    RestEnergy = Mass*cLightSpeed**2
    Momentum = sqrt(Energy*(Energy + 2*RestEnergy))/cLightSpeed
    Speed = Momentum*cLightSpeed**2/(Energy + RestEnergy)
    FluxScale = Momentum*Speed/(3*Charge)

  end subroutine get_particle
  !============================================================================
end module ModTestDrift
!==============================================================================
module ModTestAcceleration

  ! Tests of the acceleration by the compression of a magnetic flux tube:
  ! explicit of ModPoissonBracket on one plasma element, with no streaming,
  ! focusing or scattering. The length a_par and the radius a_perp of the
  ! tube (relative to t = 0) follow a = 1 + hCompress*t, so B ~ a_perp**-2
  ! and rho ~ 1/(a_par*a_perp**2), and the particles keep p_par*a_par and
  ! p_perp*a_perp:
  ! - test_FocusedBetatron: transverse compression, a_perp = a, a_par = 1, the
  !   betatron term (1 - mu**2)/2*DlnB/Dt: p_perp ~ 1/a, p_par is fixed
  ! - test_FocusedFermi: parallel compression, a_par = a, a_perp = 1, the term
  !   mu**2*Dln(rho/B)/Dt: p_par ~ 1/a, p_perp is fixed
  ! - test_FocusedIsoCompression: isotropic compression (the control), a_par =
  !   a_perp = a, both terms: p ~ 1/a, mu is fixed
  ! f is constant along the characteristics, f(p,mu,t) = f0(p0,mu0) with
  ! p0 = p*sqrt(a_par**2*mu**2 + a_perp**2*(1 - mu**2)), mu0 = a_par*p*mu/p0,
  ! and for E = p**2/2 and <mu0**2> = 1/3 the mean energy is
  ! <E>/<E0> = (a_par**-2 + 2*a_perp**-2)/3 (11/6, 17/12, 9/4 at a = 2/3).
  ! The setup is that of the compression tests of the focused transport
  ! report (Section 3): p in units of p_*, f0 = S(p)*(1 + 0.6*mu),
  ! S = exp(1 - 1/(1 - z**2)), z = ln(p)/0.7.
  !
  ! Scheme in (q = p**3/3, mu), with the volume V ~ a_par*a_perp**2 of the
  ! element (V = ds/B): dHamiltonian01_FX and dHamiltonian02_FY are minus
  ! the time derivatives of H_tp = 3*mu**2*q*V and H_tmu = mu*(1 - mu**2)*V
  ! integrated over the faces, and Hamiltonian12_N is H_pmu =
  ! (3/2)*q*mu*(1 - mu**2)*V*DlnB/Dt = -Betatron*q*mu*(1 - mu**2)*dV/dt,
  ! Betatron = 1.5 (transverse), 1 (isotropic) or 0 (parallel). dV/dt is the
  ! divided difference of V over the step, so the increments are exact time
  ! integrals over the step. One call of explicit per step, with the default
  ! limiter of ModPoissonBracket (beta) and with the Koren limiter
  ! (UseKoren = .true., as in the report). All processors run the same
  ! tests; processor 0 prints the results and writes the files.

  use ModPoissonBracket, ONLY: explicit, UseKoren
  use ModPlotFile, ONLY: save_plot_file
  use ModUtilities, ONLY: CON_stop
  use SP_ModProc, ONLY: iProc

  implicit none

  private ! except

  public:: test_FocusedBetatron       ! transverse compression (betatron)
  public:: test_FocusedFermi          ! parallel compression
  public:: test_FocusedIsoCompression ! isotropic compression (control)

  ! a = 1 + hCompress*t from t = 0 to tFinal: a = 2/3 at tFinal
  real, parameter:: hCompress = -1.0/3, tFinal = 1.0
  ! Base grid: nPBase logarithmic cells in p from PMin to PMax, nMuBase
  ! uniform cells in mu, nStepBase steps; the coarse grid has half of each
  integer, parameter:: nPBase = 96, nMuBase = 48, nStepBase = 800
  real, parameter:: PMin = 0.1, PMax = 4.0
  ! Rows of the time history (every nStep/nHist steps)
  integer, parameter:: nHist = 80
  ! Limiters (UseKoren = .false. and .true.) and the suffix of their files
  character(len=7), parameter:: NameLimiter_I(2) = ['beta   ', 'Koren  ']
  character(len=6), parameter:: NameSuffix_I(2) = ['      ', '_Koren']
  ! PASS: max |N/N0 - 1| <= TolNumber and min f >= 0 in all runs, and on
  ! the base grid |relative error of <E>/<E0>| <= TolEnergy_I and the
  ! relative L1 error of f <= TolL1_I (beta, Koren)
  real, parameter:: TolNumber = 1e-12, TolEnergy_I(2) = [5e-3, 1e-3], &
       TolL1_I(2) = [2e-2, 1e-2]
  ! 4-point Gauss-Legendre rule on [-1,1] (cell averages of the exact f)
  real, parameter:: xGauss_I(4) = [-sqrt(3.0/7 + 2.0/7*sqrt(1.2)), &
       -sqrt(3.0/7 - 2.0/7*sqrt(1.2)), sqrt(3.0/7 - 2.0/7*sqrt(1.2)), &
       sqrt(3.0/7 + 2.0/7*sqrt(1.2))]
  real, parameter:: wGauss_I(4) = &
       [18 - sqrt(30.0), 18 + sqrt(30.0), 18 + sqrt(30.0), 18 - sqrt(30.0)]/36

contains
  !============================================================================
  subroutine test_FocusedBetatron
    !--------------------------------------------------------------------------
    call test_compression('test_FocusedBetatron', &
         'transverse compression (betatron)', .false., .true.)

  end subroutine test_FocusedBetatron
  !============================================================================
  subroutine test_FocusedFermi
    !--------------------------------------------------------------------------
    call test_compression('test_FocusedFermi', &
         'parallel compression (Fermi)', .true., .false.)

  end subroutine test_FocusedFermi
  !============================================================================
  subroutine test_FocusedIsoCompression
    !--------------------------------------------------------------------------
    call test_compression('test_FocusedIsoCompression', &
         'isotropic compression (control)', .true., .true.)

  end subroutine test_FocusedIsoCompression
  !============================================================================
  subroutine test_compression(NameTest, NameCompress, IsParallel, &
       IsTransverse)

    ! One compression with each limiter on the coarse and the base grid:
    ! prints a banner, the setup, two tables (one row per run) and PASS or
    ! FAIL. Files of the base grid (suffix _Koren for the Koren limiter):
    !   <NameTest>.out       p, mu, f, exact f and f - exact f at tFinal
    !   <NameTest>_hist.out  t, a, N/N0 - 1, <E>/<E0> (f, exact f and
    !                        analytic) and A1 = 3*<mu> (f and exact f)

    character(len=*), intent(in):: NameTest, NameCompress
    ! True if the length (along B) or the radius of the tube contracts
    logical, intent(in):: IsParallel, IsTransverse

    ! For each grid and limiter: max |N/N0 - 1|, min f, <E>/<E0> of f and
    ! of the exact f, A1 of f and of the exact f, relative L1 error of f
    real:: Result_VII(7,2,2), aPar, aPerp
    integer:: iGrid, iLimiter
    logical:: IsPass
    character(len=len(NameTest)+len(NameCompress)+2):: NameTitle
    !--------------------------------------------------------------------------
    aPar  = merge(1 + hCompress*tFinal, 1.0, IsParallel)
    aPerp = merge(1 + hCompress*tFinal, 1.0, IsTransverse)
    NameTitle = NameTest//': '//NameCompress
    if(iProc == 0)then
       write(*,'(/,4x,a,/,4x,a)') NameTitle, repeat('-', len(NameTitle))
       write(*,'(a,f8.5,a)') ' a = 1 + h*t, h =', hCompress, &
            ', t = 0 to 1; no streaming, focusing or scattering'
       write(*,'(2(a,f7.4),a,i0)') ' at t = 1: a_par =', aPar, &
            ', a_perp =', aPerp, ', V/V0 = a**', &
            merge(1, 0, IsParallel) + merge(2, 0, IsTransverse)
       write(*,'(a)') ' f0 = S(p)*(1 + 0.6*mu), S = exp(1 - 1/(1 - z**2)),'// &
            ' z = ln(p)/0.7'
       write(*,'(2(a,f4.1),a)') ' log cells in p =', PMin, ' to', PMax, &
            ', uniform in mu, dt = 1/nStep: one call of'
       write(*,'(a)') ' explicit per step, with the default (beta) and'// &
            ' with the Koren limiter'
    end if
    do iLimiter = 1, 2
       UseKoren = iLimiter == 2
       do iGrid = 1, 2
          call run_compression(nPBase*iGrid/2, nMuBase*iGrid/2, &
               nStepBase*iGrid/2, IsParallel, IsTransverse, iGrid == 2, &
               NameTest//trim(NameSuffix_I(iLimiter)), &
               Result_VII(:,iGrid,iLimiter))
       end do
    end do
    UseKoren = .false.
    IsPass = all(Result_VII(1,:,:) <= TolNumber) .and. &
         all(Result_VII(2,:,:) >= 0.0) .and. &
         all(Result_VII(7,2,:) <= TolL1_I) .and. &
         all(abs(Result_VII(3,2,:)/Result_VII(4,2,:) - 1) <= TolEnergy_I)
    if(iProc /= 0) RETURN
    write(*,'(a)') ' limiter nP nMu nStep max|dN/N0|     min f'// &
         '  <E>/<E0>     exact  rel.error'
    do iLimiter = 1, 2; do iGrid = 1, 2
       write(*,'(1x,a7,i3,i4,i6,es11.2,es10.2,2f10.6,es11.2)') &
            NameLimiter_I(iLimiter), nPBase*iGrid/2, nMuBase*iGrid/2, &
            nStepBase*iGrid/2, Result_VII(1:4,iGrid,iLimiter), &
            Result_VII(3,iGrid,iLimiter)/Result_VII(4,iGrid,iLimiter) - 1
    end do; end do
    write(*,'(a)') ' limiter nP nMu        A1  A1 exact   L1 error'// &
         '  order(L1)'
    do iLimiter = 1, 2
       write(*,'(1x,a7,i3,i4,2f10.6,es11.3)') NameLimiter_I(iLimiter), &
            nPBase/2, nMuBase/2, Result_VII(5:7,1,iLimiter)
       write(*,'(1x,a7,i3,i4,2f10.6,es11.3,f11.2)') NameLimiter_I(iLimiter), &
            nPBase, nMuBase, Result_VII(5:7,2,iLimiter), &
            log(Result_VII(7,1,iLimiter)/Result_VII(7,2,iLimiter))/log(2.0)
    end do
    write(*,'(a)') ' exact f: f0 on the characteristics averaged'// &
         ' over each cell; analytic'
    write(*,'(a,f9.6)') ' <E>/<E0> = (a_par**-2 + 2*a_perp**-2)/3 =', &
         (aPar**(-2) + 2*aPerp**(-2))/3
    write(*,'(a,2es8.1,a)') ' tolerances, base grid, beta and'// &
         ' Koren: |rel.error| <=', TolEnergy_I, ','
    write(*,'(a,2es8.1,a,es8.1,a)') ' L1 <=', TolL1_I, &
         '; all runs: max|dN/N0| <=', TolNumber, ', min f >= 0'
    if(IsPass)then
       write(*,'(a)') NameTest//': PASS'
    else
       write(*,'(a)') NameTest//': FAIL'
    end if

  end subroutine test_compression
  !============================================================================
  subroutine run_compression(nP, nMu, nStep, IsParallel, IsTransverse, &
       DoSave, NameFile, Result_V)

    ! One compression on the grid nP x nMu with nStep steps; Result_V as in
    ! test_compression. The exact f is f0 on the characteristics averaged
    ! over each cell (set_exact); its moments are the same sums as those of
    ! f. If DoSave, processor 0 writes NameFile.out and NameFile_hist.out.

    integer, intent(in):: nP, nMu, nStep
    logical, intent(in):: IsParallel, IsTransverse, DoSave
    character(len=*), intent(in):: NameFile
    real, intent(out):: Result_V(7)

    ! Faces in p, q = p**3/3 and mu with one ghost face at either end, the
    ! widths in q and mu, the cell centers in p and mu, and the q-cell
    ! averages of E = p**2/2
    real:: PFace_I(-1:nP+1), Q_I(-1:nP+1), DeltaQ_I(0:nP+1), &
         Mu_I(-1:nMu+1), DeltaMu, P_I(nP), MuCell_I(nMu), Energy_I(nP)
    ! f with 2 layers of ghost cells (f = 0 in the ghost cells in q), its
    ! change in one step, the exact f and the plot data at tFinal
    real:: Distr_G(-1:nP+2,-1:nMu+2), Source_C(nP,nMu), Exact_C(nP,nMu), &
         Plot_VII(3,nP,nMu)
    ! Arguments of explicit (see the module header)
    real:: Volume_G(0:nP+1,0:nMu+1), DVolumeDt_G(0:nP+1,0:nMu+1), &
         dHamiltonian01_FX(-1:nP+1,0:nMu+1), &
         dHamiltonian02_FY(0:nP+1,-1:nMu+1), &
         Hamiltonian12_N(-1:nP+1,-1:nMu+1)
    ! Time step, a at the start and the end of the step, V/V0 = a**nDim at
    ! the start, dV/dt and the coefficient of Hamiltonian12_N
    real:: Dt, DtIn, a0, a1, Volume0, DVolumeDt, Betatron
    ! N, <E> and A1 of f at t = 0 and t, of the exact f at t, and the time
    ! history (the variables of NameFile_hist.out)
    real:: Moment0_I(3), Moment_I(3), MomentExact_I(3), Hist_VI(7,0:nHist)
    integer:: nDim, i, j, k, iStep
    character(len=*), parameter:: NameSub = 'run_compression'
    !--------------------------------------------------------------------------
    do i = -1, nP + 1
       PFace_I(i) = PMin*(PMax/PMin)**(real(i)/nP)
    end do
    Q_I = PFace_I**3/3
    DeltaQ_I = Q_I(0:nP+1) - Q_I(-1:nP)
    P_I = sqrt(PFace_I(0:nP-1)*PFace_I(1:nP))
    Energy_I = 0.3*(PFace_I(1:nP)**5 - PFace_I(0:nP-1)**5) &
         /(PFace_I(1:nP)**3 - PFace_I(0:nP-1)**3)
    DeltaMu = 2.0/nMu
    do j = -1, nMu + 1
       Mu_I(j) = -1 + j*DeltaMu
    end do
    Mu_I(0) = -1.0; Mu_I(nMu) = 1.0
    MuCell_I = 0.5*(Mu_I(0:nMu-1) + Mu_I(1:nMu))
    nDim = merge(1, 0, IsParallel) + merge(2, 0, IsTransverse)
    Betatron = merge(3.0/nDim, 0.0, IsTransverse)
    Dt = tFinal/nStep

    ! f at t = 0: the exact cell averages
    Distr_G = 0.0
    call set_exact(1.0)
    Distr_G(1:nP,1:nMu) = Exact_C
    Moment0_I = moments(Exact_C, 1.0)
    Hist_VI(:,0) = [1.0, 0.0, 1.0, 1.0, 1.0, Moment0_I(3), Moment0_I(3)]
    Result_V(1:2) = [0.0, minval(Exact_C)]
    do iStep = 1, nStep
       a0 = 1 + hCompress*(iStep - 1)*Dt
       a1 = 1 + hCompress*iStep*Dt
       Volume0 = a0**nDim
       ! dV/dt = (a1**nDim - a0**nDim)/Dt
       DVolumeDt = hCompress*sum([(a0**(nDim-1-k)*a1**k, k = 0, nDim-1)])
       ! Mirror images beyond mu = -1 and 1 (no flux through mu = -1 and 1)
       Distr_G(:,0) = Distr_G(:,1); Distr_G(:,-1) = Distr_G(:,2)
       Distr_G(:,nMu+1) = Distr_G(:,nMu); Distr_G(:,nMu+2) = Distr_G(:,nMu-1)
       do j = 0, nMu + 1
          Volume_G(:,j) = Volume0*DeltaQ_I*DeltaMu
          DVolumeDt_G(:,j) = DVolumeDt*DeltaQ_I*DeltaMu
          dHamiltonian01_FX(:,j) = -DVolumeDt*Q_I*(Mu_I(j)**3 - Mu_I(j-1)**3)
       end do
       do j = -1, nMu + 1
          dHamiltonian02_FY(:,j) = -DVolumeDt*DeltaQ_I*Mu_I(j)*(1 - Mu_I(j)**2)
          Hamiltonian12_N(:,j) = &
               -Betatron*DVolumeDt*Q_I*Mu_I(j)*(1 - Mu_I(j)**2)
       end do
       DtIn = Dt
       call explicit(nP, nMu, Distr_G, Volume_G, Source_C, &
            Hamiltonian12_N=Hamiltonian12_N, &
            dHamiltonian01_FX=dHamiltonian01_FX, &
            dHamiltonian02_FY=dHamiltonian02_FY, &
            DVolumeDt_G=DVolumeDt_G, DtIn=DtIn)
       if(DtIn < Dt) call CON_stop(NameSub//': explicit reduced Dt (CFL)')
       Distr_G(1:nP,1:nMu) = Distr_G(1:nP,1:nMu) + Source_C
       Moment_I = moments(Distr_G(1:nP,1:nMu), a1**nDim)
       Result_V(1) = max(Result_V(1), abs(Moment_I(1)/Moment0_I(1) - 1))
       Result_V(2) = min(Result_V(2), minval(Distr_G(1:nP,1:nMu)))
       if(mod(iStep*nHist, nStep) /= 0) CYCLE
       ! A row of the time history; at the last step Exact_C is at tFinal
       call set_exact(a1)
       MomentExact_I = moments(Exact_C, a1**nDim)
       Hist_VI(:,iStep*nHist/nStep) = [a1, Moment_I(1)/Moment0_I(1) - 1, &
            Moment_I(2)/Moment0_I(2), MomentExact_I(2)/Moment0_I(2), &
            (merge(a1, 1.0, IsParallel)**(-2) &
            + 2*merge(a1, 1.0, IsTransverse)**(-2))/3, &
            Moment_I(3), MomentExact_I(3)]
    end do
    Result_V(3:7) = [Hist_VI(3:4,nHist), Hist_VI(6:7,nHist), &
         sum(matmul(DeltaQ_I(1:nP), abs(Distr_G(1:nP,1:nMu) - Exact_C))) &
         /sum(matmul(DeltaQ_I(1:nP), Exact_C))]

    if(.not.DoSave .or. iProc /= 0) RETURN
    Plot_VII(1,:,:) = Distr_G(1:nP,1:nMu)
    Plot_VII(2,:,:) = Exact_C
    Plot_VII(3,:,:) = Distr_G(1:nP,1:nMu) - Exact_C
    call save_plot_file(NameFile=NameFile//'.out', TypeFileIn='ascii', &
         TimeIn=tFinal, nStepIn=nStep, StringHeaderIn=NameFile// &
         ': f, exact f and f - exact f at t = 1, p in p_*', &
         NameVarIn='p mu f fExact Error aPar aPerp', ParamIn_I= &
         [merge(a1, 1.0, IsParallel), merge(a1, 1.0, IsTransverse)], &
         Coord1In_I=P_I, Coord2In_I=MuCell_I, VarIn_VII=Plot_VII)
    call save_plot_file(NameFile=NameFile//'_hist.out', TypeFileIn='ascii', &
         TimeIn=tFinal, nStepIn=nStep, StringHeaderIn=NameFile// &
         ': a, N/N0-1, <E>/<E0> (f, exact f, analytic), A1 (f, exact f)', &
         NameVarIn='t a dN E Eexact Eanalytic A1 A1exact', &
         Coord1In_I=[(k*tFinal/nHist, k = 0, nHist)], VarIn_VI=Hist_VI)

  contains
    !==========================================================================
    function moments(Distr_C, Volume) result(Moment_I)

      ! N = sum(f*DeltaQ*DeltaMu*Volume), <E> and A1 = 3*<mu> (mu at the
      ! cell centers) of Distr_C

      real, intent(in):: Distr_C(:,:), Volume
      real:: Moment_I(3)

      real:: Sum_I(nMu)
      !------------------------------------------------------------------------
      Sum_I = matmul(DeltaQ_I(1:nP), Distr_C)
      Moment_I = [sum(Sum_I)*DeltaMu*Volume, &
           sum(matmul(DeltaQ_I(1:nP)*Energy_I, Distr_C))/sum(Sum_I), &
           3*sum(Sum_I*MuCell_I)/sum(Sum_I)]

    end function moments
    !==========================================================================
    subroutine set_exact(a)

      ! Exact_C: the exact f at the time of a, averaged over each cell with
      ! the 4-point Gauss-Legendre rule in q and in mu

      real, intent(in):: a

      real:: aPar, aPerp, p, Mu, p0, z2
      integer:: i, j, k, l
      !------------------------------------------------------------------------
      aPar  = merge(a, 1.0, IsParallel)
      aPerp = merge(a, 1.0, IsTransverse)
      Exact_C = 0.0
      do j = 1, nMu; do i = 1, nP; do l = 1, 4; do k = 1, 4
         p  = (1.5*(Q_I(i-1) + Q_I(i) + DeltaQ_I(i)*xGauss_I(k)))**(1.0/3)
         Mu = 0.5*(Mu_I(j-1) + Mu_I(j) + DeltaMu*xGauss_I(l))
         p0 = p*sqrt((aPar*Mu)**2 + aPerp**2*(1 - Mu**2))
         ! f0(p0,mu0) = S(p0)*(1 + 0.6*mu0), z = ln(p0)/0.7; S < 1e-43 is 0
         z2 = (log(p0)/0.7)**2
         if(z2 < 0.99) Exact_C(i,j) = Exact_C(i,j) + 0.25*wGauss_I(k) &
              *wGauss_I(l)*exp(1 - 1/(1 - z2))*(1 + 0.6*aPar*p*Mu/p0)
      end do; end do; end do; end do

    end subroutine set_exact
    !==========================================================================
  end subroutine run_compression
  !============================================================================
end module ModTestAcceleration
!==============================================================================
module ModTestTransport

  ! Tests of the focused transport of energetic particles along a magnetic
  ! field line for a proton pulse, with exact or refined solutions:
  ! implicit2 of ModPoissonBracket for streaming and focusing, and
  ! scatter_distribution of SP_ModDiffusion (unchanged) for pitch-angle
  ! scattering. For advection and cooling use explicit of ModPoissonBracket.
  ! The series covers the focused transport equation term by term:
  ! 1. streaming in a uniform tube: test_FocusedStreamingStep, three time
  !    steps (convergence in Dt), and test_FocusedStreamingMu96, twice the
  !    cells in mu (convergence in mu);
  ! 2. streaming and focusing on the Parker spiral:
  !    test_FocusedFocusingStep, two time steps, then the first of them
  !    with focusing switched off (the effect of focusing), and
  !    test_FocusedFocusingMu96, twice the cells in mu;
  ! 3. pitch-angle scattering alone on the Parker spiral (release, then
  !    scatter): test_FocusedScatterStep, three time steps (convergence
  !    in Dt), with the cells in p and mu of M-FLAMPA (set at compile
  !    time, see the usage at the top of the file);
  ! 4. streaming and scattering without focusing: test_FocusedStreamScatter,
  !    three time steps, then scattering off at the coarsest step;
  ! 5. streaming, focusing and scattering: the same test on the Parker
  !    spiral, with the scattering strength set by lambda0.
  ! 6. wind advection and adiabatic cooling: test_FocusedCooling;
  ! 7. Test 5 plus the wind of Test 6: test_FocusedWind. Compare the
  !    histories of number, mean energy and global A1, and final pitch
  !    distributions with the same release but different wind terms.
  ! Each test runs in a fast default size or, with IsFullIn = .true., in
  ! the full size. The tests share the size, the grids, the initial f, the
  ! runs (run_test, run_pulse), the sums, diagnostics and norms and the
  ! output files; the scattering test shares the size, the grids and the
  ! initial f, and has its own runs, sums and output (run_scatter and the
  ! routines after it). Each term has its own subroutines: for streaming,
  ! set_streaming (the Hamiltonian function at the nodes),
  ! advance_streaming (the implicit step) and set_exact_streaming (the
  ! exact solution). Focusing needs no step of its own: on a field line
  ! with varying B, the Hamiltonian function of streaming, divided by B,
  ! also gives the focusing. The switch UseFocusing selects the field
  ! line: .false. for the uniform tube (B = 1), .true. for the Parker
  ! spiral. It sets 1/B at the nodes of the Hamiltonian function, the cell
  ! volumes and the cell averages of f0 (set_grid_mu_s, set_parker_spiral;
  ! in the uniform tube these factors are exactly 1, so the streaming
  ! tests do not change), and the exact solution (set_exact_focusing).
  ! Scattering takes the routine and the coefficient of M-FLAMPA
  ! (set_scatter_line) and an exact solution from the eigenmodes in mu
  ! (set_scatter_modes). Cooling uses the same spiral grid and pulse,
  ! but its own coupled step in (p,mu,s) and plasma-element reference
  ! (test_FocusedCooling). Test 7 applies the wind update before each
  ! streaming, focusing and scattering step of Test 5.
  !
  ! Physics. The focused transport equation for the gyrotropic distribution
  ! f(s,p,mu,t) of particles with momentum p, speed v and pitch-angle
  ! cosine mu at the distance s along the field line reads
  !
  !   df/dt + mu*v*df/ds + (1 - mu**2)*v/(2*L)*df/dmu + (plasma terms)
  !         = d/dmu(D_mumu*df/dmu),
  !
  ! with the focusing length L, 1/L = -dlnB/ds. The plasma terms are the
  ! advection with the solar wind and the adiabatic changes of p and mu
  ! (cooling, betatron and Fermi terms, see ModTestAcceleration). The tests
  ! 1-5 have no plasma terms (the plasma is at rest, u = 0). The tests of
  ! streaming and focusing have no scattering (D_mumu = 0): each particle
  ! keeps p and v and moves along a characteristic,
  !
  !   ds/dt = mu*v,   dmu/dt = (1 - mu**2)*v/(2*L),
  !
  ! on which f is constant. Nothing enters through the ends of the line:
  ! f0 = 0 below its inner end SMin, and the particles that reach an end
  ! leave. The test of scattering has scattering alone (see below).
  ! - Streaming: B is constant along the line (a uniform tube, L = oo), mu
  !   is constant, and
  !
  !     f(s,p,mu,t) = f0(s - mu*v*t, p, mu)             (free streaming).
  !
  !   This isolates the streaming flux and its discretization: the protons
  !   that move toward the Sun leave through the inner end (10.8% of all
  !   protons within 0.125 h, 31.3% within 1 h), and the pulse spreads as
  !   protons of different mu and v separate.
  ! - Focusing: on the Parker spiral B falls outward (L > 0), so mu grows
  !   along every characteristic, and (1 - mu**2)/B, the magnetic moment at
  !   a fixed p, is constant on each. The protons that move outward form a
  !   beam along the field (<mu> = 0.82 at 0.125 h; at 1 h 99.8% have
  !   mu > 0.979, within the last of 48 or even of 96 cells in mu); those
  !   that move toward the Sun are reflected where B has grown by
  !   1/(1 - mu**2), so only those within 10 degrees of the field
  !   (mu < -0.984 at s0) leave through the inner end (0.30% of all
  !   protons, nearly all of them within 0.125 h). The cells in mu limit
  !   the accuracy: the beam in the last cell streams at (1 - dmu/2)*v
  !   (see set_streaming). With twice the cells in mu, L1 falls by almost
  !   half in the fast size, where the beam spans a few cells; in the full
  !   size L1_s falls by a factor of 4 (to 9.4e-3), but L1 grows by half
  !   (to 0.138): the beam reaches mu = 0.979, the face between the last
  !   two of 96 cells, late (where B has fallen by 24, for mu0 = 0), and
  !   at 1 h 5.4% of the protons are still below it, 0.2% in the exact f.
  ! - Scattering: the release on the Parker spiral, then neither streaming
  !   nor focusing, only
  !
  !     df/dt = d/dmu(D_mumu*df/dmu),
  !
  !   with no flux at mu = -1 and 1 (D_mumu = 0 there). Nothing moves in s
  !   or in p, so each cell in (s, p) relaxes on its own: the average of f
  !   over mu stays, and the anisotropy decays, more slowly at larger p
  !   (with this D_mumu) and r (lambda_par ~ r). The test advances f with
  !   the routine of M-FLAMPA, scatter_distribution of SP_ModDiffusion,
  !   and its coefficient from set_diffusion_coef with the fixed mean free
  !   path of #USEFIXEDMFPUPSTREAM (that of the upstream of a shock, here
  !   on the whole line, see set_scatter_line):
  !
  !     D_mumu = v/(lambda_mumu*p/p_inj)*(1 - mu**2)*|mu|**(2/3),
  !     lambda_mumu = (14/27)*lambda_par,
  !     lambda_par = 0.5 au*(r/1 au)*(p*c/1 GeV)**(1/3),
  !
  !   with v and p at the center of the cell in p, r at the center of the
  !   cell in s, and p_inj the momentum of EnergyInjIo, half a cell below
  !   the lowest face in p: the routine divides v/lambda_mumu by
  !   Momentum_G = p/p_inj. On the faces in mu where v*|mu| < 10*V_A,
  !   with the Alfven speed V_A, it replaces (1 - mu**2)*|mu|**(2/3) by
  !   its value at |mu| = dmu, (1 - dmu**2)*dmu**(2/3) (0.1200 for 48
  !   cells, dmu = 1/24). With V_A = 6.9 km/s (n = 1e7 m**-3, B = 1 nT;
  !   they enter only here) this is only the face mu = 0, and the faces at
  !   mu = +-dmu have this value anyway. The D_mumu of the report (Figure
  !   6b) differs in two ways: it has no factor p_inj/p (here 0.378, 0.267
  !   and 0.188 at 5, 10 and 20 MeV, and it depends on the grid in p), and
  !   its floor is at |mu| < 0.05 (0.1354). With the factor, A1 falls below
  !   0.01 after 19.5 min, against 4.8 min with the D_mumu of the report
  !   (both exact, all protons); the floor alone delays this by 2.6%. The
  !   test prints A1 for both, the latter with the rate of the report
  !   (v/lambda_mumu averaged over the cell in p, not at its center).
  !   Exact f (set_scatter_modes): with fIso the average of f over mu and
  !   g = f/fIso - 1, dg/dtau = d/dmu(Phi*dg/dmu), with tau = Rate*t, Rate
  !   = v/(lambda_mumu*p/p_inj) of the cell, Phi = (1 - z**2)*z**(2/3) and
  !   z = max(|mu|, dmu): the D_mumu of the routine on every face of its
  !   grid. g = 0.6*mu at t = 0 is odd and Phi is even, so g stays odd. It
  !   is a sum of eigenmodes of the operator, each decaying as
  !   exp(-Rate_k*tau), on a grid 25 times finer in mu (as in the report),
  !   averaged over the cells of M-FLAMPA. Its error falls as the square
  !   of the fine cells; from grids 50 and 100 times finer it is at most
  !   2.3e-6 in L1 and 3.4e-6 in A1 (at 4 to 6 min), about 1/14 of the
  !   tolerances of the test. The same modes on the cells of M-FLAMPA give
  !   the solution of the scheme exact in time (fSemi): f - fSemi is the
  !   error of the time step, and fSemi - fExact that of the cells in mu.
  !
  ! - Streaming and scattering: in the uniform tube,
  !
  !     df/dt + mu*v*df/ds = d/dmu(D_mumu*df/dmu).
  !
  !   Only the mean free path uses the radius of the corresponding point
  !   on the spiral. The volume is ds*dmu*d(p**3/3), and there is no
  !   focusing. Each step streams with implicit2 (time in hours), then
  !   scatters the updated f with scatter_distribution (time in seconds),
  !   not a joint implicit solve. Scattering conserves the number locally,
  !   but it changes which particles reach the open ends. A1 need not
  !   decay to zero: particles with mu < 0 can escape at the inner end.
  !   Compare 4.5 and 2.25 s steps with 1.125 s steps on the same grid,
  !   and switch scattering off at 4.5 s for a free-streaming control.
  !   Fast: 160 cells in s to 0.8175 au, 0.25 h; full: 440 cells, 1 h.
  !   Both use 80 cells in p and 48 in mu. For the two MPI layouts and
  !   their exchange see scatter_step. Files: the profiles in s and mu
  !   include the fine run (Ref), or the exact solution for the off run;
  !   the _hist file gives N/N0 and A1 for the three coupled runs.
  !
  ! - Streaming, focusing and scattering: combine the Parker spiral of
  !   test 2 with the scattering step of test 4. No solar wind terms.
  !   Focusing drives the pulse toward mu = 1, scattering back toward
  !   isotropy. In the report (Figure 6b, no wind), we also try lambda0
  !   = 1.5 and 5.0 au. A longer mean free path weakens scattering:
  !   after 1 h the global A1 = 3*<mu> of the 5 to 20 MeV protons is
  !   0.50, 1.13 and 1.87 for lambda0 = 0.5, 1.5 and 5.0 au, compared
  !   with 2.9 without scattering. Near the Sun both lambda_par and the
  !   focusing length L grow roughly as r. Farther out L grows faster
  !   and A1 slowly decreases. These are not the regression values:
  !   M-FLAMPA uses the extra p_inj/p and different floor above, and
  !   this test splits the two steps instead of solving them together.
  !   Use 0.9, 0.45 and 0.225 s steps; at 4.5 s the scattering-off
  !   control develops negative f. At 0.9 s compare that control with
  !   the characteristics of test 2. The history uses the same ds/B
  !   weight as the profiles. Fast: 80 cells in s, 0.1 h; full: 440
  !   cells, 1 h. Both use 80 cells in p and 48 in mu.
  !
  ! Field line (UseFocusing). In a solar wind of speed u = 400 km/s from
  ! the Sun rotating at Omega (sidereal period 25.38 d), the field line is
  ! the Parker spiral: the angle psi between B and the radius has
  ! tan(psi) = r/rc, rc = u/Omega = 0.933 au, B = B_r*sec(psi), and
  ! B_r*r**2 is constant (here 1). With ds = sec(psi)*dr, the distance
  ! along the line from the center of the Sun is
  !
  !   s = (r*sec(psi) + rc*asinh(r/rc))/2        (1.167 au at r = 1 au),
  !
  ! and
  !
  !   1/B = r**2*cos(psi),   int ds/B = int r**2 dr = d(r**3/3),
  !   1/L = -dlnB/ds = cos(psi)*(1 + cos(psi)**2)/r,
  !
  ! so L = 0.050 au at the release (s0 = 0.1 au), 0.0088 au at the inner
  ! end and 1.0 au at r = 1 au; B falls by a factor of 69 from s0 to
  ! r = 1 au, and it is 32 times larger at the inner end than at s0. The
  ! uniform tube has B = 1.
  !
  ! Sizes (set_size). Lengths in au, times in h, p in units of p10, the
  ! momentum of a 10 MeV proton. Both sizes have the same release, cells
  ! in p and in s (0.005 au), time steps and Courant numbers:
  ! - full: 440 cells in s up to 2.2175 au, t = 0 to 1 h; streaming with
  !   48 cells in mu and 1000, 4000 and 16000 steps (3.6, 0.9 and 0.225 s)
  !   and 96 cells in mu with 16000 steps; focusing with 48 cells in mu
  !   and 4000 and 16000 steps and 96 cells in mu with 16000 steps;
  ! - fast (the default): 80 cells in s up to 0.4175 au, t = 0 to 0.125 h;
  !   streaming with 16 cells in mu and 125, 500 and 2000 steps and 32
  !   cells in mu with 2000 steps (1/132 of the cell updates of the full
  !   size); focusing with 16 cells in mu and 500 and 2000 steps and 32
  !   cells in mu with 2000 steps.
  !   For streaming, the pulse spreads by mu*v*sqrt(Dt*t) from the time
  !   step and by v*dmu*t from the cells in mu; with 1/8 of the time and
  !   cells in mu 3 times wider (about sqrt(8)), the two keep about their
  !   ratio, so L1 behaves as in the full size (smallest at the middle
  !   step), though smaller. For focusing, B falls by a factor of 5 along
  !   the path of a 10 MeV proton within 0.125 h, and by 67 within 1 h (to
  !   r = 0.985 au), so the beam is still wide in the fast size (see
  !   above).
  ! The scattering test runs to 1 h in both sizes, with steps of 4.5 s (as
  ! in the report), 2.25 and 1.125 s, on the 80 cells in p and the cells
  ! in mu of M-FLAMPA (48 as in the report): the full size has the 440
  ! cells in s of the report, the fast size the first 80 of them. Beyond
  ! them f0 is below 1e-54 of its maximum (f = cFloor), so both sizes
  ! give the same results to all printed digits.
  !
  ! For tests 1 and 2 the processors split the cells with S > 0. The sums
  ! of each momentum cell are reduced and added in a fixed order, so the
  ! results do not depend on nProc (for the exact solution of focusing,
  ! see set_exact_focusing). The scattering test splits the cells in s
  ! instead (the routine of M-FLAMPA advances all cells in p of a line):
  ! each processor has one field line with its cells, and the sums of
  ! each cell in s are added in a fixed order. Processor 0 prints a few
  ! lines of diagnostics during each run (show_progress), then the results
  ! (print_tables, check_runs), and writes the files of each run
  ! (save_files); for scattering, see run_scatter. Cooling splits s too,
  ! exchanging overlap and ghost planes for each step. The wind carries
  ! particles into cells with S = 0, so all momentum cells are advanced.

  use ModPoissonBracket, ONLY: implicit2, UseKoren
  use ModPlotFile, ONLY: save_plot_file
  use ModNumConst, ONLY: cPi
  use ModKind, ONLY: Int8_
  use ModMpi
  use SP_ModProc, ONLY: iComm, iProc, nProc, iError

  implicit none

  private ! except

  public:: test_FocusedStreamingStep ! three time steps
  public:: test_FocusedStreamingMu96 ! twice the cells in mu
  public:: test_FocusedFocusingStep  ! focusing: two time steps, on/off
  public:: test_FocusedFocusingMu96  ! focusing: twice the cells in mu
  public:: test_FocusedStreamScatter
  public:: test_FocusedCooling      ! solar wind only
  public:: test_FocusedWind         ! transport with and without cooling
  public:: test_FocusedScatterStep   ! scattering alone: three time steps

  ! Proton rest energy (MeV), speed of light (au/h) and p10 in units of
  ! m*c (the momentum of a 10 MeV proton)
  real, parameter:: cRestMeV = 938.27208816, &
       cLight = 299792.458*3600/149597870.7, &
       p10 = sqrt(10*(10 + 2*cRestMeV))/cRestMeV
  ! Center and width of the pulse (au), half width of S in ln p and the
  ! anisotropy of f0; the floor added to f at t = 0, and the largest
  ! argument of exp(-x) that is evaluated (exp(-x) = 0 beyond it)
  real, parameter:: sRelease = 0.1, Sigma = 0.02, WidthLnP = 0.35, &
       Tilt = 0.6, cFloor = 1e-30, ExpMax = 700.0
  ! Momentum grid: nP logarithmic cells in p from PMin to PMax (units of
  ! p10); the inner end SMin of the line (au)
  integer, parameter:: nP = 80
  real, parameter:: PMin = 0.27, PMax = 1.5, SMin = 0.0175
  ! Nodes of the Gauss-Legendre rules per cell: f0, v and E in ln p, f0 in
  ! s, the exact f in ln p and in mu
  integer, parameter:: nGaussP0 = 48, nGaussS0 = 12, nGaussP = 6, &
       nGaussMu = 8
  ! Parker spiral: rc = u/Omega (au), where the angle between B and the
  ! radius is 45 degrees, for u = 400 km/s (in au/h) and Omega (rad/h)
  ! from the sidereal rotation period of the Sun, 25.38 d
  real, parameter:: RSpiral = 400*3600/149597870.7/(2*cPi/(25.38*24))
  ! Exact f with focusing (set_exact_focusing): the parcels of the release
  ! (at least nParcelFast in the fast size, nParcelFull in the full size)
  ! and the RK4 step in the path length v*t (au)
  integer, parameter:: nParcelFast = 300000, nParcelFull = 2000000
  real, parameter:: DeltaLength = 2e-3
  ! Reference values of L1 and L1_s of the runs of the Step test (three
  ! time steps) and of the Mu96 test. Full size: the same runs with an
  ! implicit step that differs from implicit2 in a positivity limit of the
  ! corrections and in symmetric sweeps to a residual of 1e-12 (the
  ! positivity limit acts only at 3.6 s); these runs agree with its L1 to
  ! 2e-13 and with its L1_s to 1e-11 (relative). Fast size: these runs.
  real, parameter:: &
       RefL1Full_I(4)  = [0.21384, 0.10385, 0.12549, 0.08243], &
       RefL1sFull_I(4) = [7.0034e-3, 4.7649e-3, 4.6468e-3, 1.4465e-3], &
       RefL1Fast_I(4)  = [0.04956, 0.02785, 0.02927, 0.02211], &
       RefL1sFast_I(4) = [1.5839e-2, 4.4120e-3, 2.8052e-3, 2.5115e-3]
  ! Reference values of L1 and L1_s of the two runs of the focusing Step
  ! test and of the focusing Mu96 test. Full size, Step: the same runs
  ! with the implicit step described above, against its own exact f: the
  ! same lattice of parcels, summed at the path length of each of 4 nodes
  ! per cell in ln p and with absolute weights (here 6 nodes, the sums
  ! interpolated between the steps in v*t, and the weights scaled to the
  ! particles of the initial f). With focusing its positivity limit acts
  ! in nearly every step (from 0.016 h on at 0.9 s, from 0.043 h on at
  ! 0.225 s). These runs give L1 = 0.08806 and 0.08990 and L1_s =
  ! 3.9000e-2 and 3.8522e-2, within 0.02% of the references (TolL1 = 2%,
  ! TolL1s = 10%). Full size, Mu96: this run, with no independent value:
  ! the implicit step above ran 96 cells in mu only with 0.9 s (L1 =
  ! 0.14290, L1_s = 1.2266e-2; this test with 0.9 s: 0.14278 and
  ! 1.2262e-2). Fast size: these runs.
  real, parameter:: &
       RefL1FocusFull_I(3)  = [0.08807, 0.08989, 0.13779], &
       RefL1sFocusFull_I(3) = [3.8999e-2, 3.8522e-2, 9.4236e-3], &
       RefL1FocusFast_I(3)  = [0.11037, 0.11353, 0.06110], &
       RefL1sFocusFast_I(3) = [1.5875e-2, 1.6350e-2, 1.2305e-2]
  ! PASS: tolerances of L1 and L1_s relative to the reference values, and
  ! of N/N0 with focusing relative to the exact outflow (see set_size)
  real, parameter:: TolL1 = 0.02, TolL1s = 0.1, TolOutflow = 0.1
  ! Results of a run: N/N0 - 1 (f, exact f), L1, L1_s, L1_mu, A1 (f,
  ! exact f), <E>/<E0> (f, exact f), the width of the 10 MeV pulse (f,
  ! exact f), the part below s0 (f, exact f), min f, max Courant number
  ! and the wall time
  integer, parameter:: nResult = 16

  ! Size (set_size): full or fast, the number of cells in s, the outer end
  ! of the line (au), the end time (h), the tolerance of N/N0 (absolute)
  ! for PASS without focusing, and the end time and the range in s as text
  ! for the printout
  logical:: IsFull = .false.
  integer:: nS = 0
  real:: SMax = 0.0, tFinal = 0.0, TolNumber = 0.0
  character(len=24):: NameTime = '', NameRangeS = ''
  ! Momentum grid (set_momentum_grid): faces in ln p, widths in
  ! q = p**3/3, cell averages (weight p**2*dp) of S, v (au/h) and E (MeV)
  real:: LnPFace_I(0:nP), DeltaQ_I(nP), Spectrum_I(nP), Speed_I(nP), &
       Energy_I(nP)
  ! The 10 MeV cell, the active range (all p in Test 7), and the first
  ! and last momentum cells advanced by this processor
  integer:: iBand = 0, iPMin = 0, iPMax = 0, iFirst = 0, iLast = 0
  ! Field line: .false. for the uniform tube (B = 1, the streaming tests),
  ! .true. for the Parker spiral (focusing)
  logical:: UseFocusing = .false.
  ! Grids in mu and s (set_grid_mu_s): cells in mu and the number of cells
  ! in s with centers below s0; the widths of the cells; the faces in mu
  ! (one ghost face at either end) and the cell centers in mu, the faces
  ! and centers in s, the cell averages of exp(-(s - s0)**2/(2*sigma**2))
  ! (weight ds/B) and the cell volumes dmu*int(ds/B) (one layer of ghost
  ! cells); r and 1/B at the faces in s (one ghost face at either end) and
  ! int(ds/B)/ds of the cells in s (one ghost cell at either end), with
  ! 1/B = 1 and int(ds/B)/ds = 1 in the uniform tube
  integer:: nMu = 0, nBelow = 0
  real:: DeltaMu = 0.0, DeltaS = 0.0
  real, allocatable:: Mu_I(:), MuCell_I(:), SFace_I(:), SCell_I(:), &
       Pulse_I(:), Volume_G(:,:), RFace_I(:), Tube_I(:), RelVolume_I(:)
  ! Exact f with focusing (set_exact_focusing): the cell averages for the
  ! momentum cells of this processor at the times of the diagnostics, and
  ! the cells in mu and in s and the times they are for
  real, allocatable:: ExactFocus_CIII(:,:,:,:)
  integer:: nMuExact = 0, nSExact = 0
  real:: TimeExact_I(4) = -1.0
  ! Sums of each momentum cell (add_sums): V*f at t = 0, and at the time of
  ! the last sums V*f, V*fExact, V*|f - fExact| and V*|fExact|; V*f and
  ! V*fExact summed over mu (SumS) and over s (SumMu); f and exact f of the
  ! 10 MeV pulse in the last cell in mu; min f since t = 0 (0 if larger)
  real:: Sum_VI(5,nP), DistrMin = 0.0
  real, allocatable:: SumS_VII(:,:,:), SumMu_VII(:,:,:), Band_VI(:,:)
  ! Distributions in s and in mu (dN/N0 per cell, get_results)
  real, allocatable:: DistS_VI(:,:), DistMu_VI(:,:)

  ! Scattering (test_FocusedScatterStep). Mean free path lambda0 (au) of
  ! #USEFIXEDMFPUPSTREAM; number density (m**-3) and B (T) of the plasma at
  ! rest, which enter only through the Alfven speed in the floor of D_mumu
  ! (V_A = 6.9 km/s); r (au) of the node of the line before the cells, for
  ! the shock of set_diffusion_coef (see set_scatter_line); the floor of
  ! |mu| in the D_mumu of the report; the largest Rate_k*tau of a mode
  ! that is evaluated (exp(-200) = 1.4e-87); the smallest S*G of a cell
  ! (f0 = S*G*(1 + 0.6*mu) + cFloor) for which the modes are evaluated
  ! (else g = 0: S*G*g is far below cFloor), and of S and of G for which
  ! S*G is evaluated (see add_scatter_sums); A1 at the crossing time
  real, parameter:: Lambda0Scat = 0.5, nPlasmaSi = 1e7, BPlasmaSi = 1e-9, &
       rNodeShock = 0.01, MuFloorReport = 0.05, ExpCutMode = 200.0, &
       AnisoMin = 1e-100, A1Cross = 0.01
  ! The cells of the fine grid in mu (exact f) per cell of M-FLAMPA, the
  ! samples per run (as in the report: every 0.01 h) and the sample of the
  ! files in mu (0.05 h)
  integer, parameter:: nFineMu = 25, nSample = 100, iSampleMu = 5
  ! Reference values of the scattering runs (steps of 4.5, 2.25 and 1.125
  ! s; both sizes): the largest L1 over the samples and the largest
  ! |A1 - A1 exact|. From these runs; an independent implementation of
  ! the coefficient (the constants and formulas of M-FLAMPA), the scheme
  ! (the same backward Euler steps) and the exact f (eigenmodes on all of
  ! -1 < mu < 1) gives the same values within 1e-8 (relative) and A1
  ! within 3e-11 at every sample.
  real, parameter:: RefL1Scat_I(3) = [2.2866e-3, 1.8196e-3, 1.5848e-3], &
       RefDA1Scat_I(3) = [3.6473e-3, 2.8128e-3, 2.3936e-3]
  ! PASS: tolerance of |N/N0 - 1| and of L1_s (round-off: at most 6e-14
  ! in these runs), and of the ratio of the errors of the time step of
  ! two runs relative to 2 (first order: 1.952 and 1.975 here); L1 and
  ! |A1 - A1 exact| use TolL1
  real, parameter:: TolNumberScat = 1e-12, TolRatioScat = 0.05
  ! Results of a scattering run: max |N/N0 - 1|, min f, max L1 and its
  ! time (h), max L1_mu, max L1_s, max L1_t (the error of the time step),
  ! max |A1 - A1 exact| and its time (h), the time (h) when A1 falls below
  ! A1Cross (f, exact f, fSemi, the report), max |A1 semi - A1 exact|, and
  ! the wall time
  integer, parameter:: nResultScat = 15
  ! Series of the samples of a scattering run (rows): N/N0 - 1, A1 (f,
  ! exact f, fSemi, the report), L1, L1_t, L1_mu, L1_s and min f
  integer, parameter:: nSeriesScat = 10
  ! Eigenmodes of the anisotropy g in mu > 0 (set_scatter_modes): the
  ! rates (ascending), the coefficients of g at t = 0, the averages over
  ! the cells of M-FLAMPA with mu > 0 (one column per mode) and the
  ! moments 2*sum(mu*average) (cell centers)
  type ModeType
     real, allocatable:: Rate_I(:), Coef_I(:), Avg_II(:,:), Moment_I(:)
  end type ModeType
  ! The modes of the exact f, of fSemi and of the report
  type(ModeType):: ModeExact, ModeSemi, ModeReport
  ! The cells in s of this processor; whether M-FLAMPA is set up
  ! (set_scatter_line)
  integer:: iSFirst = 0, iSLast = 0
  logical:: IsScatterInit = .false.
  ! Rate of D_mumu of the routine, v/(lambda_mumu*p/p_inj), and of the
  ! report, v/lambda_mumu averaged over the cell in p (1/s), for the
  ! cells in s of this processor and in p
  real, allocatable:: RateScat_II(:,:), RateReport_II(:,:)
  real, parameter:: Lambda0_I(3) = [Lambda0Scat, 1.5, 5.0]
  ! Sums per cell in s (add_scatter_sums), the number per cell in s at
  ! t = 0, the series of the samples and the distribution in mu (dN/N0
  ! per cell, f and exact f) at the sample iSampleMu
  real, allocatable:: SumScat_VI(:,:), SumScatMu_VII(:,:,:), &
       NumberS0_I(:), SeriesScat_VI(:,:), DistMuScat_VI(:,:)

  ! Tests 6 and 7: local (p,mu,s) mesh including the overlap for the
  ! wind step. Only kFirst:kLast belongs to this rank.
  type WindType
     real, allocatable:: F_G(:,:,:), Source_C(:,:,:), Vol_G(:,:,:), &
         H12_N(:,:,:), H13_N(:,:,:)
     integer:: nLocal, iOffset, kFirst, kLast, iLeft, iRight
     real, allocatable:: Flow_F(:,:,:)
  end type WindType
  real, parameter:: Wind = 400*3600/149597870.7  ! au/h
  integer, parameter:: NoWind_ = 1, Advect_ = 2, Isotropic_ = 3, Expand_ = 4

contains
  !============================================================================
  subroutine set_wind(W, Mode)

    use ModUtilities, ONLY: CON_stop

    type(WindType), intent(out):: W
    integer, intent(in):: Mode

    ! One ghost face on either side for the two Hamiltonians. The ratios
    ! p/p10 span all 80 cells: cooling populates bins below the release.

    real:: Q_I(-1:nP+1), Shear_I(-1:nS+1), r, DlnP
    real:: Initial_G(-1:nS+2,-1:nMu+2)
    integer:: i, j, k
    !------------------------------------------------------------------------
    ! At internal boundaries include one extra donor cell in the solve
    ! on either side. Advance and count only W%kFirst:W%kLast (owned cells).
    if(3*nProc > nS) call CON_stop('set_wind: need three s cells per rank')
    W%kFirst = merge(2, 1, iProc > 0)
    W%iOffset = iProc*nS/nProc - (W%kFirst - 1)
    W%kLast = (iProc + 1)*nS/nProc - W%iOffset
    W%nLocal = W%kLast + merge(1, 0, iProc < nProc - 1)
    W%iLeft = merge(iProc - 1, MPI_PROC_NULL, iProc > 0)
    W%iRight = merge(iProc + 1, MPI_PROC_NULL, iProc < nProc - 1)
    allocate(W%F_G(-1:nP+2,-1:nMu+2,-1:W%nLocal+2), W%Source_C(nP,nMu,W%nLocal), &
         W%Vol_G(0:nP+1,0:nMu+1,0:W%nLocal+1), &
         W%H12_N(-1:nP+1,-1:nMu+1,0:W%nLocal+1), &
         W%H13_N(-1:nP+1,0:nMu+1,-1:W%nLocal+1))
    DlnP = log(PMax/PMin)/nP
    do i = -1, nP + 1
       Q_I(i) = exp(3*(LnPFace_I(0) + i*DlnP))/3
    end do
    W%F_G = 0.0
    do i = 1, nP
       call set_initial_f(i, Initial_G)
       W%F_G(i,1:nMu,1:W%nLocal) = &
            transpose(Initial_G(W%iOffset+1:W%iOffset+W%nLocal,1:nMu))
    end do
    do k = -1, W%nLocal + 1
       r = RFace_I(W%iOffset+k)
       Shear_I(k) = 1.5*RSpiral**2*log(1 + (r/RSpiral)**2) - 0.5*r**2
       do j = 0, nMu + 1
          W%H13_N(:,j,k) = -Wind*r**2*Q_I*DeltaMu
       end do
    end do
    do k = 0, W%nLocal + 1
       do j = 0, nMu + 1
          W%Vol_G(:,j,k) = Volume_G(W%iOffset+k,j)*(Q_I(0:nP+1) - Q_I(-1:nP))
       end do
       do j = -1, nMu + 1
          W%H12_N(:,j,k) = -0.5*Wind*(Shear_I(k) - Shear_I(k-1))*Q_I &
               *Mu_I(j)*(1 - Mu_I(j)**2)
       end do
    end do

    if(Mode == Advect_)then
       allocate(W%Flow_F(0:nP+1,0:nMu+1,-1:W%nLocal+1))
       W%Flow_F = W%H13_N(-1:nP,:,:) - W%H13_N(0:nP+1,:,:)
    end if

  end subroutine set_wind
  !============================================================================
  subroutine advance_wind(W, Dt, Mode)

    use ModPoissonBracket, ONLY: explicit
    use ModUtilities, ONLY: CON_stop
    type(WindType), intent(inout):: W
    real, intent(in):: Dt
    integer, intent(in):: Mode
    real:: DtUsed
    integer:: k

    ! The boundary correction of explicit differs from its interior
    ! multidimensional limiter. Recompute the shared flux with an
    ! interior donor on BOTH ranks, not with the physical inflow rule:
    ! exchange that cell plus its two ghost planes. Only a true end of
    ! the line has zero inflow. The p ghosts remain zero; the flux at
    ! mu = +/-1 vanishes because H12 is zero there.

    real:: Recv_III(nP+4,nMu+4,3)
    integer:: nSend
    !------------------------------------------------------------------------
    if(nProc > 1)then
       nSend = size(Recv_III)
       call MPI_sendrecv(W%F_G(:,:,W%kLast-2:W%kLast), nSend, MPI_REAL, &
            W%iRight, 1, Recv_III, nSend, MPI_REAL, W%iLeft, 1, &
            iComm, MPI_STATUS_IGNORE, iError)
       if(iProc > 0) W%F_G(:,:,-1:1) = Recv_III
       call MPI_sendrecv(W%F_G(:,:,W%kFirst:W%kFirst+2), nSend, MPI_REAL, &
            W%iLeft, 2, Recv_III, nSend, MPI_REAL, W%iRight, 2, &
            iComm, MPI_STATUS_IGNORE, iError)
       if(iProc < nProc - 1) W%F_G(:,:,W%nLocal:W%nLocal+2) = Recv_III
    end if
    W%F_G(:,0,:) = W%F_G(:,1,:); W%F_G(:,-1,:) = W%F_G(:,2,:)
    W%F_G(:,nMu+1,:) = W%F_G(:,nMu,:); W%F_G(:,nMu+2,:) = W%F_G(:,nMu-1,:)

    DtUsed = Dt
    select case(Mode)
    case(Advect_)
       ! Diagnostic control: carry particles at fixed (p,mu), conserving
       ! their number, NOT f. Keep the same outward flux u*r**2*Dq*Dmu
       ! as H13. Without the compensating momentum flux the phase flow
       ! has nonzero divergence. explicit returns the advective update
       ! (differences of f) plus conservative limited face corrections;
       ! supply the missing dilution -f*div(u)*Dt in each cell.
       call explicit(nP, nMu, W%nLocal, W%F_G, W%Vol_G, W%Source_C, &
            dHamiltonian03_FZ=W%Flow_F, DtIn=DtUsed)
       do k = W%kFirst, W%kLast
          W%Source_C(:,:,k) = W%Source_C(:,:,k) - Dt*W%F_G(1:nP,1:nMu,k)* &
               (W%Flow_F(1:nP,1:nMu,k) - W%Flow_F(1:nP,1:nMu,k-1)) &
               /W%Vol_G(1:nP,1:nMu,k)
       end do
    case(Isotropic_)
       ! Advection and d ln p/dt = -div(u)/3, without pitch-angle drift.
       call explicit(nP, nMu, W%nLocal, W%F_G, W%Vol_G, W%Source_C, &
            Hamiltonian13_N=W%H13_N, DtIn=DtUsed)
    case(Expand_)
       call explicit(nP, nMu, W%nLocal, W%F_G, W%Vol_G, W%Source_C, &
            Hamiltonian12_N=W%H12_N, Hamiltonian13_N=W%H13_N, DtIn=DtUsed)
    case default
       call CON_stop('advance_wind: unknown wind mode')
    end select
    if(DtUsed < Dt) call CON_stop('advance_wind: explicit reduced Dt')
    associate(Owned => W%F_G(1:nP,1:nMu,W%kFirst:W%kLast))
      Owned = Owned + W%Source_C(:,:,W%kFirst:W%kLast)
    end associate

  end subroutine advance_wind
  !============================================================================
  subroutine test_FocusedWind(IsFullIn)

    ! Test 7: does cooling change the balance of focusing and scattering?
    ! Keep the spiral, the release and lambda0 fixed. Run Test 5 at its
    ! 0.9 s step with no wind, then add in turn conservative advection,
    ! isotropic cooling (H13), and the shear term (H13 + H12). The two
    ! intermediate runs are diagnostics, not alternative solar winds.
    ! Use all particles still on the grid, not a fixed energy channel.
    ! The ends of the line remain open. Anisotropy is 3*<mu> in the
    ! plasma frame. A1(wind) - A1(advect) measures the adiabatic
    ! effect at fixed advection; A1(wind) - A1(no wind) also includes
    ! the change in spatial transport by the wind.

    use SP_ModSize, ONLY: nMomentum, nPitchAngle
    use SP_ModDistribution, ONLY: Distribution_CB
    use ModUtilities, ONLY: CON_stop
    use, intrinsic:: ieee_arithmetic, ONLY: ieee_is_finite

    logical, optional, intent(in):: IsFullIn
    character(len=:), allocatable:: NameTest, NameFile
    character(len=12), parameter:: Label_I(4) = [character(len=12):: &
         'no wind', 'advect', 'isotropic', 'full wind']
    real, allocatable:: Distr_GI(:,:,:), Hamiltonian_NI(:,:,:), Work_C(:,:,:)
    real:: Dt, Time_I(0:nSample), Hist_VII(3,4,0:nSample), MinAll, Start
    real, allocatable:: Angle_VI(:,:)
    integer:: nStep, iMfp, Mode, i
    logical:: UseKorenSave, IsPass
    !--------------------------------------------------------------------------
    NameTest = 'test_FocusedWind'
    call get_path(NameTest, iMfp)
    if(nMomentum /= nP .or. nPitchAngle /= 48) call CON_stop(NameTest// &
         ': configure with ./Config.pl -g=20000,80,48')
    call set_size(IsFullIn)
    if(.not.IsFull) tFinal = 0.1
    nStep = nint(3600*tFinal/0.9)
    Dt = tFinal/nStep
    UseFocusing = .true.
    UseKorenSave = UseKoren; UseKoren = .true.
    call set_momentum_grid
    ! Cooling couples p cells and populates bins outside the release.
    iPMin = 1; iPMax = nP
    iFirst = 1 + iProc*nP/nProc; iLast = (iProc + 1)*nP/nProc
    call set_grid_mu_s(nPitchAngle)
    if(3*nProc > nS) call CON_stop(NameTest//': need three s cells per rank')
    iSFirst = 1 + iProc*nS/nProc; iSLast = (iProc + 1)*nS/nProc
    call set_scatter_line(Lambda0_I(iMfp))
    allocate(Angle_VI(4,nMu))
    allocate(Distr_GI(-1:nS+2,-1:nMu+2,nP), Work_C(nP,nMu,nS), &
         Hamiltonian_NI(-1:nS+1,-1:nMu+1,iFirst:iLast))
    do i = iFirst, iLast
       call set_streaming(i, Hamiltonian_NI(:,:,i))
    end do
    if(iProc == 0)then
       write(*,'(a,f3.1,a)') NameTest//': Parker spiral, lambda0 = ', &
            Lambda0_I(iMfp), ' au; live scattering'
       write(*,'(a,i0,a,f5.3,a)') ' 400 km/s wind when on; ', nStep, &
            ' steps of ', 3600*Dt, ' s'
       write(*,'(a)') ' case              N/N0       E[MeV]          A1'// &
            '       min f     wall[s]'
    end if
    IsPass = .true.
    do Mode = NoWind_, Expand_
       Start = MPI_wtime()
       call run_wind(Mode, Hist_VII(:,Mode,:), MinAll)
       if(iProc /= 0) CYCLE
       write(*,'(1x,a12,3f12.7,es13.4e3,f10.2)') Label_I(Mode), &
            Hist_VII(:,Mode,nSample), MinAll, MPI_wtime() - Start
       IsPass = IsPass .and. MinAll >= 0.0
    end do
    UseKoren = UseKorenSave; UseFocusing = .false.
    deallocate(RateScat_II, RateReport_II)
    if(iProc /= 0) RETURN
    Time_I = [(tFinal*i/nSample, i=0,nSample)]
    NameFile = NameTest
    if(IsFull) NameFile = NameTest//'_full'
    call save_plot_file(NameFile=NameFile//'_hist.out', TypeFileIn='ascii', &
         TimeIn=tFinal, nStepIn=nStep, &
         StringHeaderIn=NameTest//': t [h], N/N0, mean E [MeV], global A1', &
         NameVarIn='t N E A1 Nadv Eadv Aadv Niso Eiso Aiso Nwind Ewind Awind', &
         Coord1In_I=Time_I, VarIn_VI=reshape(Hist_VII,[12,nSample+1]))
    call save_plot_file(NameFile=NameFile//'_mu.out', TypeFileIn='ascii', &
         TimeIn=tFinal, nStepIn=nStep, &
         StringHeaderIn=NameTest//': final dN/(N0*dmu) for each control', &
         NameVarIn='mu G Gadv Giso Gwind', Coord1In_I=MuCell_I, &
         VarIn_VI=Angle_VI)
    call check_wind

  contains
    !==========================================================================
    subroutine run_wind(iMode, History_VI, Minimum)

      ! Split each step as wind, streaming with focusing, scattering.
      ! Wind and scattering own a block of s with all p, streaming a
      ! block of p with the whole line. Two transposes per step as in
      ! Test 5; scattering uses seconds, the other terms use hours.

      integer, intent(in):: iMode
      real, intent(out):: History_VI(3,0:nSample), Minimum
      type(WindType):: W
      real, allocatable:: Sum_VII(:,:,:)
      real:: Mass_I(nP), MinF, Number
      real:: Angle_II(nMu,nS)
      integer:: iStep, iSample, iP, j, k, iS
      !------------------------------------------------------------------------
      call set_wind(W, iMode)
      allocate(Sum_VII(3,nS,0:nSample))
      Sum_VII = 0.0; Distr_GI = 0.0; Distribution_CB = 0.0
      associate(Owned => W%F_G(1:nP,1:nMu,W%kFirst:W%kLast))
        MinF = minval(Owned)
        do iStep = 0, nStep
           if(iStep > 0)then
              if(iMode /= NoWind_)then
                 call advance_wind(W, Dt, iMode)
                 MinF = min(MinF, minval(Owned))
              end if
              Work_C(:,:,iSFirst:iSLast) = Owned
              call to_streaming(Work_C, Distr_GI)
              do iP = iFirst, iLast
                 call set_ghost_cells(Distr_GI(:,:,iP))
                 call advance_streaming(Distr_GI(:,:,iP), &
                      Hamiltonian_NI(:,:,iP), Dt)
                 MinF = min(MinF, minval(Distr_GI(1:nS,1:nMu,iP)))
              end do
              call scatter_local(3600*Dt, Distr_GI)
              Owned = Distribution_CB(1:nP,:,2:iSLast-iSFirst+2,1)
              if(.not.all(ieee_is_finite(Owned))) &
                   call CON_stop(NameTest//': nonfinite distribution')
              MinF = min(MinF, minval(Owned))
           end if
           if(mod(iStep*nSample,nStep) /= 0) CYCLE
           iSample = iStep*nSample/nStep
           ! Accumulate unnormalized moments in each s cell using
           ! dq*dmu*ds/B. Reduce first, then normalize once per sample.
           do k = W%kFirst, W%kLast
              iS = W%iOffset + k
              do j = 1, nMu
                 Mass_I = W%F_G(1:nP,j,k)*W%Vol_G(1:nP,j,k)
                 Number = sum(Mass_I)
                 Sum_VII(:,iS,iSample) = Sum_VII(:,iS,iSample) + &
                      [Number, dot_product(Energy_I,Mass_I), &
                      3*MuCell_I(j)*Number]
              end do
           end do
        end do
      end associate
      call MPI_allreduce(MinF, Minimum, 1, MPI_REAL, MPI_MIN, iComm, iError)
      call MPI_allreduce(MPI_IN_PLACE, Sum_VII, size(Sum_VII), MPI_REAL, &
           MPI_SUM, iComm, iError)
      History_VI = sum(Sum_VII, dim=2)
      if(any(History_VI(1,:) <= 0.0)) call CON_stop(NameTest//': empty pulse')
      ! Independent projection: integrate over p using DeltaQ, then
      ! over the tube using ds/B. Check the history from this profile.
      Angle_II = 0.0
      do k = W%kFirst, W%kLast
         iS = W%iOffset + k
         Angle_II(:,iS) = matmul(DeltaQ_I,W%F_G(1:nP,1:nMu,k))* &
              (RFace_I(iS)**3 - RFace_I(iS-1)**3)/3
      end do
      call MPI_allreduce(MPI_IN_PLACE, Angle_II, size(Angle_II), MPI_REAL, &
           MPI_SUM, iComm, iError)
      Angle_VI(iMode,:) = sum(Angle_II,dim=2)/History_VI(1,0)
      History_VI(2,:) = History_VI(2,:)/History_VI(1,:)
      History_VI(3,:) = History_VI(3,:)/History_VI(1,:)
      History_VI(1,:) = History_VI(1,:)/History_VI(1,0)

    end subroutine run_wind
    !==========================================================================
    subroutine check_wind

      ! Regression at six minutes, common to both grids. Before the
      ! pulse reaches the short outer boundary both sizes agree. Use
      ! the no-wind A1 (Test 5 at 0.9 s), then each incremental change,
      ! not just the larger total. Rows below correspond to lambda0 =
      ! 0.5, 1.5 and 5 au. These are numerical checks, not exact values.
      real, parameter:: Ref_VI(5,3) = reshape([ &
           1.3411167, -0.0022631, -0.0040320, 0.0005738, 11.4597771, &
           1.8153236, -0.0038562, -0.0038940, 0.0009800, 11.4661869, &
           2.0927769, -0.0048661, -0.0036713, 0.0015062, 11.4710000], [5,3])
      ! N/N0 of the four runs at six minutes (columns as above)
      real, parameter:: RefN_II(4,3) = reshape([ &
           0.9985657, 0.9986904, 0.9987259, 0.9987089, &
           0.9976525, 0.9978113, 0.9978450, 0.9978029, &
           0.9974083, 0.9975450, 0.9975659, 0.9975019], [4,3])
      real:: D_I(3), Value_I(5), Fraction_I(4)
      integer:: k
      !------------------------------------------------------------------------
      D_I = Hist_VII(3,2:4,nSample) - Hist_VII(3,1:3,nSample)
      write(*,'(a,3es13.5)') ' Delta A1 (advection, isotropic, shear): ', D_I
      write(*,'(a,2es13.5)') ' cooling vs advect, net wind: ', &
           sum(D_I(2:3)), sum(D_I)
      k = nint(0.1*nSample/tFinal)
      Value_I = [Hist_VII(3,NoWind_,k), &
           Hist_VII(3,2:4,k) - Hist_VII(3,1:3,k), Hist_VII(2,Expand_,k)]
      Fraction_I = DeltaMu*sum(Angle_VI, dim=2)
      write(*,'(a)') ' check: min f, N/N0, E, A1 from the pitch profile,'// &
           ' four controls at 6 min'
      IsPass = IsPass .and. all(ieee_is_finite(Hist_VII)) .and. &
           all(abs(Value_I - Ref_VI(:,iMfp)) < 1e-5) .and. &
           all(abs(Hist_VII(1,:,k) - RefN_II(:,iMfp)) < 1e-6) .and. &
           all(abs(Fraction_I - Hist_VII(1,:,nSample)) < 1e-10) .and. &
           all(abs(3*DeltaMu*matmul(Angle_VI,MuCell_I) - &
           Fraction_I*Hist_VII(3,:,nSample)) < 1e-10) .and. &
           all(abs(Hist_VII(3,:,:)) <= 3) .and. &
           all(Hist_VII(1,:,1:) <= Hist_VII(1,:,:nSample-1) + 1e-11) .and. &
           all(Hist_VII(1,:,nSample) > 0.95) .and. &
           all(Hist_VII(2,3:4,nSample) < Hist_VII(2,Advect_,nSample))
      if(IsPass)then
         write(*,'(a)') NameTest//': PASS'
      else
         write(*,'(a)') NameTest//': FAIL'
      end if

    end subroutine check_wind

  end subroutine test_FocusedWind
  !============================================================================
  subroutine test_FocusedCooling(IsFullIn)

    ! Test 6: the wind alone in a steady Parker spiral. The plasma moves
    ! along the field line in the rotating frame, dr/dt = u, so that
    !   ds/dt = u*sec(psi),   sec(psi) = sqrt(1 + (r/rc)**2).
    ! Stretching of a plasma element changes both p and mu. With C =
    ! cos(psi)**2 and no inertial force (terms of order u/v smaller),
    !   d ln p/dt = -u/r*((1 - mu**2)*(1 + C)/2 + mu**2*(1 - C)),
    !   d mu/dt   =  u/r*mu*(1 - mu**2)*(3*C - 1)/2.
    ! Near the Sun the perpendicular momentum cools most. The wind term
    ! in d mu/dt is NOT magnetic focusing by streaming: there is no mu*v,
    ! v/L or scattering here. Only the explicit stage acts.
    !
    ! In (q = p**3/3, mu, s) the cell volume is Dq*Dmu*D(r**3/3).
    ! H13 = -u*q*r**2*Dmu gives advection and d ln p/dt = -2*u/(3*r).
    ! H12 = -u*q*mu*(1 - mu**2)*D(shear)/2 adds the mu dependence and
    ! changes mu. Here D is a face difference, d(shear)/dr = r*(3*C - 1).
    ! Both brackets enter one conservative update with the Koren limiter.
    ! Momentum cells are coupled, so split s, not p, among processors.
    !
    ! The fast test keeps the release, 45 s step and full 12 h duration,
    ! truncating just the empty outer part of the line: even at 12 h the
    ! center is at r = 0.215 au, well inside s = 0.4175 au. The full test
    ! extends to s = 2.2175 au. Neither needs a particular compiled grid.

    use ModUtilities, ONLY: CON_stop
    use, intrinsic:: ieee_arithmetic, ONLY: ieee_is_finite

    logical, optional, intent(in):: IsFullIn

    character(len=*), parameter:: NameTest = 'test_FocusedCooling'
    integer, parameter:: nStep = 960
    real, parameter:: Dt = 45.0/3600
    type(WindType):: W
    real:: Number0, Energy0, Time, MinF, MinAll, &
         PlotP_VI(6,nP), History_VI(9,0:2), Time_I(0:2)
    integer:: iStep, iFrame
    logical:: UseKorenSave
    character(len=40):: NameFile
    !--------------------------------------------------------------------------
    if(command_argument_count() > 1) &
         call CON_stop(NameTest//': no second argument for wind alone')
    call set_size(IsFullIn)
    tFinal = nStep*Dt
    UseFocusing = .true. ! select spiral geometry only; no implicit step
    call set_momentum_grid
    call set_grid_mu_s(48)
    NameFile = NameTest
    if(IsFull) NameFile = NameTest//'_full'
    call set_wind(W, Expand_)
    if(iProc == 0)then
       write(*,'(a)') NameTest//': solar wind only (400 km/s), '// &
            'advection and adiabatic cooling'
       write(*,'(a,3i5,a,i4,a)') ' nP, nMu, nS =', nP, nMu, nS, &
            '    steps:', nStep, ' x 45 s'
       write(*,'(a)') '  t[h]   r[au]      N/N0       E/E0    exact E/E0'// &
            '     L1_p      L1_s      L1_f'
    end if
    UseKorenSave = UseKoren; UseKoren = .true.
    MinF = minval(W%F_G(1:nP,1:nMu,W%kFirst:W%kLast))
    do iStep = 0, nStep
       if(iStep > 0)then
          call advance_wind(W, Dt, Expand_)
          associate(Owned => W%F_G(1:nP,1:nMu,W%kFirst:W%kLast))
            if(.not.all(ieee_is_finite(Owned))) &
                 call CON_stop(NameTest//': nonfinite f')
            MinF = min(MinF, minval(Owned))
          end associate
       end if
       if(mod(iStep, nStep/2) /= 0) CYCLE
       iFrame = iStep/(nStep/2)
       Time = iStep*Dt
       Time_I(iFrame) = Time
       call measure_cooling
    end do
    UseKoren = UseKorenSave
    call MPI_allreduce(MinF, MinAll, 1, MPI_REAL, MPI_MIN, iComm, iError)
    if(iProc == 0) call check_cooling

  contains
    !==========================================================================
    subroutine measure_cooling

      ! Integrate over mu first. One processor contributes to each s cell,
      ! so the final sums are always taken in the same order. The three L1
      ! errors are relative to the number still on the reference grid.

      real:: Exact_C(nP,nMu), Mass_I(nP), Ref_I(nP), &
           Sum_VI(2*nP+3,nS), P_I(nP), PRef_I(nP), Number, RefNumber, &
           Energy, RatioRef, A1, A1Ref, L1p, L1s, L1f, r
      integer:: j, k, iS, iRow
      !------------------------------------------------------------------------
      Sum_VI = 0.0
      do k = W%kFirst, W%kLast
         iS = W%iOffset + k
         if(iStep == 0)then
            Exact_C = W%F_G(1:nP,1:nMu,k)
         else
            call exact_cooling(iS, Exact_C)
         end if
         do j = 1, nMu
            Mass_I = W%F_G(1:nP,j,k)*W%Vol_G(1:nP,j,k)
            Ref_I = Exact_C(:,j)*W%Vol_G(1:nP,j,k)
            Sum_VI(1:nP,iS) = Sum_VI(1:nP,iS) + Mass_I
            Sum_VI(nP+1:2*nP,iS) = Sum_VI(nP+1:2*nP,iS) + Ref_I
            Sum_VI(2*nP+1:,iS) = Sum_VI(2*nP+1:,iS) + &
                 [sum(abs(Mass_I - Ref_I)), MuCell_I(j)*sum(Mass_I), &
                 MuCell_I(j)*sum(Ref_I)]
         end do
      end do
      call MPI_allreduce(MPI_IN_PLACE, Sum_VI, size(Sum_VI), MPI_REAL, &
           MPI_SUM, iComm, iError)
      if(iProc /= 0) RETURN
      P_I = sum(Sum_VI(1:nP,:), dim=2)
      PRef_I = sum(Sum_VI(nP+1:2*nP,:), dim=2)
      Number = sum(P_I); RefNumber = sum(PRef_I)
      if(min(Number,RefNumber) <= 0.0) call CON_stop(NameTest//': empty pulse')
      Energy = dot_product(P_I,Energy_I)/Number
      if(iStep == 0)then
         Number0 = Number; Energy0 = Energy
      end if
      call exact_energy(RatioRef)
      r = radius(sRelease) + Wind*Time
      A1 = 3*sum(Sum_VI(2*nP+2,:))/Number
      A1Ref = 3*sum(Sum_VI(2*nP+3,:))/RefNumber
      L1p = sum(abs(P_I - PRef_I))/RefNumber
      L1s = sum(abs(sum(Sum_VI(1:nP,:) - Sum_VI(nP+1:2*nP,:), dim=1))) &
           /RefNumber
      L1f = sum(Sum_VI(2*nP+1,:))/RefNumber
      iRow = 2*iFrame + 1
      PlotP_VI(iRow,:) = P_I/Number0
      PlotP_VI(iRow+1,:) = PRef_I/Number0
      History_VI(:,iFrame) = [r, Number/Number0, Energy/Energy0, &
           RatioRef, L1p, L1s, L1f, A1, A1Ref]
      write(*,'(f6.1,f8.4,3f11.7,3f10.6)') Time, History_VI(1:7,iFrame)

    end subroutine measure_cooling
    !==========================================================================
    subroutine exact_cooling(iS, Exact_C)

      ! Independent solution: trace each quadrature point BACK to the
      ! release. A plasma element expands in length by aPar = sec/sec0
      ! and in width by aPerp = (r/r0)/sqrt(aPar). Both aPar*p_parallel
      ! and aPerp*p_perp are constant. Thus p0 = p*Scale, mu0 = aPar*mu/
      ! Scale and f = f0(s(r0),p0,mu0); no Jacobian multiplies f. Average
      ! with the cell measure p**3*dlnp*dmu*ds/B, six nodes per dimension.
      ! No inflow at the Sun. Ignore Gaussian tails below exp(-80) and
      ! spectral tails below 1e-200 before multiplying the two, to avoid
      ! underflow near the smooth cutoff. This applies only to quadrature.

      integer, intent(in):: iS
      real, intent(out):: Exact_C(nP,nMu)

      integer, parameter:: n = 6
      real:: X_I(n), W_I(n), P_II(n,nP), Wp_II(n,nP), DlnP, &
           r, r0, aPar, aPerp2, Scale, Mu, Pulse, Weight, Arg, ShapeP
      integer:: i, j, l, m, k
      !------------------------------------------------------------------------
      Exact_C = 0.0
      if(RFace_I(iS) - Wind*Time <= RFace_I(0)) RETURN
      if(RFace_I(iS-1) - Wind*Time > sRelease + 13*Sigma) RETURN
      call gauss_legendre(n, X_I, W_I)
      DlnP = log(PMax/PMin)/nP
      do i = 1, nP
         P_II(:,i) = exp(LnPFace_I(i-1) + 0.5*DlnP*(1 + X_I))
         Wp_II(:,i) = 0.5*DlnP*W_I*P_II(:,i)**3/DeltaQ_I(i)
      end do
      do k = 1, n
         r = radius(SCell_I(iS) + 0.5*DeltaS*X_I(k))
         r0 = r - Wind*Time
         if(r0 <= RFace_I(0)) CYCLE
         Arg = 0.5*((arc(r0) - sRelease)/Sigma)**2
         if(Arg > 80.0) CYCLE
         Pulse = 0.5*W_I(k)*tube(r)/RelVolume_I(iS)*exp(-Arg)
         aPar = secant(r)/secant(r0)
         aPerp2 = (r/r0)**2/aPar
         do j = 1, nMu
            do m = 1, n
               Mu = MuCell_I(j) + 0.5*DeltaMu*X_I(m)
               Scale = sqrt((aPar*Mu)**2 + aPerp2*(1 - Mu**2))
               Weight = 0.5*W_I(m)*Pulse*(1 + Tilt*aPar*Mu/Scale)
               do i = 1, iPMax
                  if(P_II(n,i)*Scale <= exp(-WidthLnP)) CYCLE
                  if(P_II(1,i)*Scale >= exp(WidthLnP)) EXIT
                  do l = 1, n
                     ShapeP = spectrum(P_II(l,i)*Scale)
                     if(ShapeP < 1e-200) CYCLE
                     Exact_C(i,j) = Exact_C(i,j) + Weight*Wp_II(l,i)*ShapeP
                  end do
               end do
            end do
         end do
      end do

    end subroutine exact_cooling
    !==========================================================================
    subroutine exact_energy(Ratio)

      ! Follow the entire release FORWARD, including particles that cool
      ! below PMin. Compare this unbinned energy ratio to the ratio of the
      ! mean energies on the grid, not to the energy at the spectral peak.
      ! Gauss nodes per cell: 3 in ln p and s, 4 in mu. Common constants
      ! in the two energy integrals cancel.

      real, intent(out):: Ratio

      real:: X_I(3), W_I(3), Xm_I(4), Wm_I(4), P_II(3,nP), Wp_II(3,nP), &
           r0, r, s, Mu, aPar, Scale, WeightS, Weight, Initial, Final, p
      integer:: i, j, k, l, m, h
      !------------------------------------------------------------------------
      Ratio = 1.0
      if(iStep == 0) RETURN
      call gauss_legendre(3, X_I, W_I)
      call gauss_legendre(4, Xm_I, Wm_I)
      do i = iPMin, iPMax
         do l = 1, 3
            p = exp(LnPFace_I(i-1) + 0.5*log(PMax/PMin)/nP*(1 + X_I(l)))
            P_II(l,i) = p
            Wp_II(l,i) = W_I(l)*p**3*spectrum(p)
         end do
      end do
      Initial = 0.0; Final = 0.0
      do k = 1, nS
         if(SFace_I(k-1) > sRelease + 9*Sigma) EXIT
         do h = 1, 3
            s = SCell_I(k) + 0.5*DeltaS*X_I(h)
            r0 = radius(s); r = r0 + Wind*Time
            WeightS = W_I(h)*tube(r0)*exp(-0.5*((s - sRelease)/Sigma)**2)
            aPar = secant(r)/secant(r0)
            do j = 1, nMu
               do m = 1, 4
                  Mu = MuCell_I(j) + 0.5*DeltaMu*Xm_I(m)
                  Scale = sqrt((Mu/aPar)**2 + (1 - Mu**2)*aPar*(r0/r)**2)
                  Weight = WeightS*Wm_I(m)*(1 + Tilt*Mu)
                  do i = iPMin, iPMax
                     do l = 1, 3
                        p = P_II(l,i)
                        Initial = Initial + Weight*Wp_II(l,i)*kinetic(p)
                        Final = Final + Weight*Wp_II(l,i)*kinetic(p*Scale)
                     end do
                  end do
               end do
            end do
         end do
      end do
      Ratio = Final/Initial

    end subroutine exact_energy
    !==========================================================================
    subroutine check_cooling

      ! At 6 and 12 h the largest errors are about 0.49% in p, 4.2% in s,
      ! 6% in f, 0.00031 in mean energy ratio and 0.00025 in A1. The small
      ! loss at the low-p boundary is physical; do not renormalize it away.

      real:: E_I(nP), DlnP
      integer:: i
      logical:: IsPass
      !------------------------------------------------------------------------
      DlnP = log(PMax/PMin)/nP
      do i = 1, nP
         E_I(i) = kinetic(exp(0.5*(LnPFace_I(i-1) + LnPFace_I(i))))
      end do
      call save_plot_file(NameFile=trim(NameFile)//'.out', &
           TypeFileIn='ascii', TimeIn=tFinal, nStepIn=nStep, &
           StringHeaderIn=NameTest//': E in MeV, dN/(N0*dlnp) at 0, 6, 12 h', &
           NameVarIn='E G0 G0Exact G6 G6Exact G12 G12Exact DlnP', &
           ParamIn_I=[DlnP], Coord1In_I=E_I, VarIn_VI=PlotP_VI/DlnP)
      call save_plot_file(NameFile=trim(NameFile)//'_hist.out', &
           TypeFileIn='ascii', TimeIn=tFinal, nStepIn=nStep, &
           StringHeaderIn=NameTest//': t in h, r in au, N/N0, mean E/E0', &
           NameVarIn='t r N E EExact L1p L1s L1f A1 A1Exact', &
           Coord1In_I=Time_I, VarIn_VI=History_VI)
      IsPass = MinAll >= 0.0 .and. all(ieee_is_finite(History_VI)) .and. &
           all(History_VI(2,:) > 1 - 1e-4) .and. &
           all(History_VI(2,1:2) <= History_VI(2,0:1) + 1e-12) .and. &
           all(History_VI(3,1:2) < History_VI(3,0:1)) .and. &
           all(abs(History_VI(3,:) - History_VI(4,:)) < 5e-4) .and. &
           all(History_VI(5,:) < 0.006) .and. all(History_VI(6,:) < 0.05) &
           .and. all(History_VI(7,:) < 0.075) .and. &
           all(abs(History_VI(8,:) - History_VI(9,:)) < 0.001)
      write(*,'(a,2f11.7)') ' final A1 and reference = ', History_VI(8:9,2)
      write(*,'(a,es13.4e3,a,es12.4)') ' min f = ', MinAll, &
           '    final 1 - N/N0 = ', 1 - History_VI(2,2)
      if(IsPass)then
         write(*,'(a)') NameTest//': PASS'
      else
         write(*,'(a)') NameTest//': FAIL'
      end if

    end subroutine check_cooling

  end subroutine test_FocusedCooling
  !============================================================================
  subroutine test_FocusedStreamingStep(IsFullIn)

    ! Steps of 3.6, 0.9 and 0.225 s: 16 cells in mu (fast) or 48
    ! (IsFullIn = .true.)

    logical, optional, intent(in):: IsFullIn
    !--------------------------------------------------------------------------
    call set_size(IsFullIn)
    if(IsFull)then
       call run_test('test_FocusedStreamingStep', &
            'steps of 3.6, 0.9 and 0.225 s', 48, [1000, 4000, 16000], &
            RefL1Full_I(1:3), RefL1sFull_I(1:3))
    else
       call run_test('test_FocusedStreamingStep', &
            'steps of 3.6, 0.9 and 0.225 s, fast size', 16, &
            [125, 500, 2000], RefL1Fast_I(1:3), RefL1sFast_I(1:3))
    end if

  end subroutine test_FocusedStreamingStep
  !============================================================================
  subroutine test_FocusedStreamingMu96(IsFullIn)

    ! Twice the cells in mu of the finest Step run: 32 cells in mu (fast)
    ! or 96 (IsFullIn = .true.)

    logical, optional, intent(in):: IsFullIn
    !--------------------------------------------------------------------------
    call set_size(IsFullIn)
    if(IsFull)then
       call run_test('test_FocusedStreamingMu96', &
            '96 cells in mu', 96, [16000], RefL1Full_I(4:4), &
            RefL1sFull_I(4:4))
    else
       call run_test('test_FocusedStreamingMu96', &
            '32 cells in mu, fast size (96 in the full size)', 32, [2000], &
            RefL1Fast_I(4:4), RefL1sFast_I(4:4))
    end if

  end subroutine test_FocusedStreamingMu96
  !============================================================================
  subroutine test_FocusedFocusingStep(IsFullIn)

    ! Streaming and focusing on the Parker spiral, steps of 0.9 and 0.225 s
    ! with 16 cells in mu (fast) or 48 (IsFullIn = .true.), then the run
    ! with 0.9 s once more with focusing switched off (the uniform tube,
    ! as in the same run of test_FocusedStreamingStep): the effect of
    ! focusing

    logical, optional, intent(in):: IsFullIn
    !--------------------------------------------------------------------------
    call set_size(IsFullIn)
    UseFocusing = .true.
    if(IsFull)then
       call run_test('test_FocusedFocusingStep', &
            'steps of 0.9 and 0.225 s', 48, [4000, 16000], &
            RefL1FocusFull_I(1:2), RefL1sFocusFull_I(1:2), &
            [RefL1Full_I(2), RefL1sFull_I(2)])
    else
       call run_test('test_FocusedFocusingStep', &
            'steps of 0.9 and 0.225 s, fast size', 16, [500, 2000], &
            RefL1FocusFast_I(1:2), RefL1sFocusFast_I(1:2), &
            [RefL1Fast_I(2), RefL1sFast_I(2)])
    end if
    UseFocusing = .false.

  end subroutine test_FocusedFocusingStep
  !============================================================================
  subroutine test_FocusedFocusingMu96(IsFullIn)

    ! Streaming and focusing with twice the cells in mu of the Step test
    ! and its shorter step, 0.225 s: 32 cells in mu (fast) or 96 (IsFullIn
    ! = .true.).

    logical, optional, intent(in):: IsFullIn
    !--------------------------------------------------------------------------
    call set_size(IsFullIn)
    UseFocusing = .true.
    if(IsFull)then
       call run_test('test_FocusedFocusingMu96', &
            '96 cells in mu', 96, [16000], RefL1FocusFull_I(3:3), &
            RefL1sFocusFull_I(3:3))
    else
       call run_test('test_FocusedFocusingMu96', &
            '32 cells in mu, fast size (96 in the full size)', 32, [2000], &
            RefL1FocusFast_I(3:3), RefL1sFocusFast_I(3:3))
    end if
    UseFocusing = .false.

  end subroutine test_FocusedFocusingMu96
  !============================================================================
  subroutine test_FocusedScatterStep(IsFullIn)

    ! Pitch-angle scattering alone (see the module header): the release of
    ! the focusing test on the Parker spiral, then scatter_distribution of
    ! SP_ModDiffusion with the coefficient of set_diffusion_coef, to 1 h
    ! with steps of 4.5 s (800 steps, as in the report), 2.25 and 1.125 s
    ! (convergence in Dt), on 80 cells in s (fast) or 440 (IsFullIn =
    ! .true., the grid of the report). The cells in p and mu are those of
    ! M-FLAMPA, set at compile time: nMomentum must be nP = 80 (the cells
    ! of set_momentum_grid) and nPitchAngle even and >= 4 (48 in the
    ! report; the exact f needs the face mu = 0), e.g. Config.pl
    ! -g=20000,80,48.

    use SP_ModSize, ONLY: nMomentum, nPitchAngle
    use ModUtilities, ONLY: CON_stop

    logical, optional, intent(in):: IsFullIn

    ! Steps of the runs (in 1 h)
    integer, parameter:: nRun = 3, nStep_I(nRun) = [800, 1600, 3200]
    ! Results of the runs and A1 of each run at the samples
    real:: Result_VI(nResultScat,nRun), A1_II(0:nSample,nRun)
    integer:: iRun
    character(len=12):: NameStep
    ! The size in the banner and in the file names
    character(len=11):: NameSize
    character(len=6):: NameFull
    character(len=*), parameter:: NameTest = 'test_FocusedScatterStep'
    !--------------------------------------------------------------------------
    if(nMomentum /= nP .or. nPitchAngle < 4 .or. mod(nPitchAngle, 2) /= 0) &
         call CON_stop(NameTest//': needs the cells in p and mu of the'// &
         ' report, nMomentum = 80 and an even nPitchAngle >= 4: configure'// &
         ' with ./Config.pl -g=20000,80,48')
    call set_size(IsFullIn)
    ! Both sizes run to 1 h
    tFinal = 1.0
    if(nProc > nS) call CON_stop(NameTest//': nProc > nS')
    UseFocusing = .true.
    call set_momentum_grid
    call set_grid_mu_s(nPitchAngle)
    ! The cells in s of this processor
    iSFirst = 1 + (iProc*nS)/nProc
    iSLast = ((iProc + 1)*nS)/nProc
    call set_scatter_line(Lambda0Scat)
    call set_scatter_modes(nFineMu, DeltaMu, ModeExact)
    call set_scatter_modes(1, DeltaMu, ModeSemi)
    call set_scatter_modes(nFineMu, MuFloorReport, ModeReport)
    NameSize = ', fast size'
    NameFull = '_'
    if(IsFull)then
       NameSize = ''
       NameFull = '_full_'
    end if
    call print_scatter_setup(NameTest//': steps of 4.5, 2.25 and'// &
         ' 1.125 s'//trim(NameSize))
    do iRun = 1, nRun
       write(NameStep,'(i0)') nStep_I(iRun)
       call run_scatter(nStep_I(iRun), &
            NameTest//trim(NameFull)//trim(NameStep), Result_VI(:,iRun))
       A1_II(:,iRun) = SeriesScat_VI(2,:)
    end do
    call print_scatter_tables(nStep_I, Result_VI, A1_II)
    call check_scatter(NameTest, Result_VI)
    UseFocusing = .false.
    deallocate(RateScat_II, RateReport_II, SumScat_VI, SumScatMu_VII, &
         NumberS0_I, SeriesScat_VI, DistMuScat_VI)

  end subroutine test_FocusedScatterStep
  !============================================================================
  subroutine get_path(NameTest, iMfp)

    ! For Tests 5 and 7 select the upstream mean free path at 1 au
    ! and 1 GV. Each invocation initializes scattering only once.

    use ModUtilities, ONLY: CON_stop
    character(len=:), allocatable, intent(inout):: NameTest
    integer, intent(out):: iMfp
    character(len=16):: StringMfp
    integer:: iStatus
    !--------------------------------------------------------------------------
    iMfp = 1
    if(command_argument_count() > 1)then
       call get_command_argument(2, StringMfp, status=iStatus)
       if(iStatus /= 0 .or. command_argument_count() > 2) &
            call CON_stop(NameTest//': supply one lambda0 in au')
       select case(trim(StringMfp))
       case('0.5', '.5')
          iMfp = 1
       case('1.5')
          iMfp = 2; NameTest = NameTest//'_lambda15'
       case('5.0', '5')
          iMfp = 3; NameTest = NameTest//'_lambda50'
       case default
          call CON_stop(NameTest//': lambda0 must be 0.5, 1.5 or 5.0 au')
       end select
    end if

  end subroutine get_path
  !============================================================================
  subroutine test_FocusedStreamScatter(IsFullIn, UseFocusingIn)

    ! Stream (and focus on the spiral), then scatter at the new positions.
    ! The reference is the same split step at Dt/4, not an exact solution.
    ! The last run switches scattering off at the original Dt.

    use SP_ModSize, ONLY: nMomentum, nPitchAngle
    use ModUtilities, ONLY: CON_stop

    logical, optional, intent(in):: IsFullIn, UseFocusingIn
    character(len=:), allocatable:: NameTest
    integer:: nStep, iRun, iMfp
    ! The final f at Dt/4 on this processor and the results at Dt,
    ! Dt/2 and Dt/4. The off run uses the exact solution without scattering.
    real, allocatable:: Ref_CI(:,:,:)
    real:: Result_VI(nResult,3), Off_V(nResult), History_VII(2,0:nSample,3)
    character(len=12):: NameStep
    logical:: UseKorenSave
    !--------------------------------------------------------------------------
    UseFocusing = .false.
    if(present(UseFocusingIn)) UseFocusing = UseFocusingIn
    NameTest = 'test_FocusedStreamScatter'
    iMfp = 1
    if(UseFocusing)then
       NameTest = 'test_FocusedStreamFocusScatter'
       call get_path(NameTest, iMfp)
    end if
    if(nMomentum /= nP .or. nPitchAngle /= 48) call CON_stop(NameTest// &
         ': configure with ./Config.pl -g=20000,80,48')
    call set_size(IsFullIn)
    if(.not.IsFull .and. UseFocusing)then
       ! Six minutes keeps all three refinements plus the control short.
       tFinal = 0.1; NameTime = '0.1 h'
    elseif(.not.IsFull)then
       ! Twice the fast streaming interval: more time to scatter. Keep
       ! ds and the step sizes of the full test, with room for the pulse.
       nS = 160; SMax = 0.8175; tFinal = 0.25
    end if
    nStep = nint(3600*tFinal/merge(0.9, 4.5, UseFocusing))
    if(nProc > nS) call CON_stop(NameTest//': nProc > nS')
    UseKorenSave = UseKoren; UseKoren = .true.
    call set_momentum_grid
    call set_grid_mu_s(nPitchAngle)
    iSFirst = 1 + iProc*nS/nProc
    iSLast = (iProc + 1)*nS/nProc
    call set_scatter_line(Lambda0_I(iMfp))
    allocate(Ref_CI(nS,nMu,iFirst:iLast))
    if(iProc == 0)then
       if(UseFocusing)then
          write(*,'(/,a)') NameTest//': Parker spiral, no wind'
          write(*,'(a,f3.1,a)') ' MeanFreePath0InAu (lambda0) = ', &
               Lambda0_I(iMfp), ' au at 1 au and 1 GV'
       else
          write(*,'(/,a)') NameTest//': uniform tube, no focusing or wind'
       end if
       write(*,'(a)') ' implicit2 then scatter_distribution, live D_mumu'
       write(*,'(a,i0,a,f5.3,a,f5.3,a)') ' 80 x 48 x ', nS, &
            ' cells, t = ', tFinal, ' h; reference: ', 900*tFinal/nStep, &
            ' s steps on the same grid'
    end if
    do iRun = 3, 1, -1
       call run_stream_scatter(NameTest, nStep*2**(iRun-1), iRun == 3, &
            Ref_CI, Result_VI(:,iRun), History_VII(:,:,iRun))
    end do
    if(iProc == 0) write(*,'(a,f3.1,a)') ' scattering off: ', &
         3600*tFinal/nStep, ' s vs the exact solution'
    write(NameStep,'(i0)') nStep
    call run_pulse(nStep, NameTest//'_'//trim(NameStep)//'_off', Off_V)
    UseKoren = UseKorenSave
    deallocate(Ref_CI, RateScat_II, RateReport_II)
    if(iProc == 0) call check_stream_scatter(NameTest, nStep, &
         Result_VI, Off_V, History_VII, iMfp)
    UseFocusing = .false.

  end subroutine test_FocusedStreamScatter
  !============================================================================
  subroutine run_stream_scatter(NameTest, nStep, IsReference, Ref_CI, &
       Result_V, History_VI)

    ! Each momentum has a whole line for streaming. Scattering needs all
    ! momenta at each position (see scatter_step). Neither changes p.
    ! At the final time reuse the streaming norms with Ref_CI in place of
    ! the exact f. Record N/N0 and A1 = 3*<mu> during the run as well.

    use SP_ModDistribution, ONLY: Distribution_CB

    character(len=*), intent(in):: NameTest
    integer, intent(in):: nStep
    logical, intent(in):: IsReference
    real, intent(inout):: Ref_CI(nS,nMu,iFirst:iLast)
    real, intent(out):: Result_V(nResult), History_VI(2,0:nSample)

    real, allocatable:: Distr_GI(:,:,:), Hamiltonian_NI(:,:,:)
    real, allocatable:: Work_C(:,:,:), Part_VII(:,:,:)
    real:: MuSum_I(nMu), Dt, CpuTime
    integer:: i, j, iStep, iSample
    character(len=12):: NameStep
    !--------------------------------------------------------------------------
    allocate(Distr_GI(-1:nS+2,-1:nMu+2,iPMin:iPMax), &
         Hamiltonian_NI(-1:nS+1,-1:nMu+1,iFirst:iLast), &
         Work_C(iPMin:iPMax,nMu,nS), Part_VII(2,0:nSample,nP))
    Dt = tFinal/nStep
    call init_sums
    Part_VII = 0.0; Distribution_CB = 0.0
    call MPI_barrier(iComm, iError)
    CpuTime = MPI_wtime()
    do i = iFirst, iLast
       call set_initial_f(i, Distr_GI(:,:,i))
       call set_streaming(i, Hamiltonian_NI(:,:,i))
       call add_sums(i, Distr_GI(:,:,i))
    end do
    do iStep = 0, nStep
       if(iStep > 0)then
          do i = iFirst, iLast
             call set_ghost_cells(Distr_GI(:,:,i))
             call advance_streaming(Distr_GI(:,:,i), Hamiltonian_NI(:,:,i), &
                  Dt)
             DistrMin = min(DistrMin, minval(Distr_GI(1:nS,1:nMu,i)))
          end do
          call scatter_step(3600*Dt, Distr_GI, Work_C)
          DistrMin = min(DistrMin, minval(Distr_GI(1:nS,1:nMu,iFirst:iLast)))
       end if
       if(mod(iStep*nSample, nStep) /= 0) CYCLE
       iSample = iStep*nSample/nStep
       do i = iFirst, iLast
          ! Integrate over ds/B as in add_sums (RelVolume_I = 1 if
          ! focusing is off).
          do j = 1, nMu
             MuSum_I(j) = DeltaQ_I(i)*DeltaMu*DeltaS* &
                  sum(Distr_GI(1:nS,j,i)*RelVolume_I(1:nS))
          end do
          Part_VII(:,iSample,i) = [sum(MuSum_I), &
               3*dot_product(MuCell_I, MuSum_I)]
       end do
    end do
    do i = iFirst, iLast
       if(IsReference) Ref_CI(:,:,i) = Distr_GI(1:nS,1:nMu,i)
       call add_sums(i, Distr_GI(:,:,i), Ref_CI(:,:,i))
    end do
    call reduce_sums
    call MPI_allreduce(MPI_IN_PLACE, Part_VII, size(Part_VII), MPI_REAL, &
         MPI_SUM, iComm, iError)
    History_VI = sum(Part_VII, DIM=3)
    History_VI(2,:) = History_VI(2,:)/History_VI(1,:)
    History_VI(1,:) = History_VI(1,:)/sum(Sum_VI(1,:))
    CpuTime = MPI_wtime() - CpuTime
    call get_results(Dt, CpuTime, Result_V)
    if(iProc /= 0) RETURN
    write(*,'(i6,a,f6.3,a,2f12.8,a,f7.2,a)') nStep, ' steps of ', &
         3600*Dt, ' s: N/N0, A1 =', History_VI(:,nSample), &
         '  wall time ', CpuTime, ' s'
    if(IsReference) RETURN
    write(NameStep,'(i0)') nStep
    call save_files(NameTest//'_'//trim(NameStep), nStep, IsRefIn=.true.)

  end subroutine run_stream_scatter
  !============================================================================
  subroutine scatter_step(DtSi, Distr_GI, Work_C)

    ! Streaming needs whole lines and scattering needs all momenta. Each
    ! processor streams its block of p, then scatters its block of s.
    ! Gather the independent slabs along the last index in each layout.
    ! No interpolation or summation; the two small grids are replicated.

    use SP_ModDistribution, ONLY: Distribution_CB

    real, intent(in):: DtSi
    real, intent(inout):: Distr_GI(-1:nS+2,-1:nMu+2,iPMin:iPMax)
    real, intent(out):: Work_C(iPMin:iPMax,nMu,nS)
    integer:: nX
    !--------------------------------------------------------------------------
    call scatter_local(DtSi, Distr_GI)
    nX = iSLast - iSFirst + 2
    Work_C(:,:,iSFirst:iSLast) = Distribution_CB(iPMin:iPMax,:,2:nX,1)
    call to_streaming(Work_C, Distr_GI)

  end subroutine scatter_step
  !============================================================================
  subroutine scatter_local(DtSi, Distr_GI)

    use SP_ModDistribution, ONLY: Distribution_CB
    use SP_ModDiffusion, ONLY: scatter_distribution

    real, intent(in):: DtSi
    real, intent(inout):: Distr_GI(-1:nS+2,-1:nMu+2,iPMin:iPMax)

    real:: nSi_I(iSLast-iSFirst+2), BSi_I(iSLast-iSFirst+2)
    integer:: i, nX
    !--------------------------------------------------------------------------
    nX = iSLast - iSFirst + 2
    if(nProc > 1) call gather_blocks(Distr_GI)
    ! The first node of set_scatter_line is a dummy, not a physical cell.
    do i = iPMin, iPMax
       Distribution_CB(i,:,2:nX,1) = &
            transpose(Distr_GI(iSFirst:iSLast,1:nMu,i))
    end do
    nSi_I = nPlasmaSi; BSi_I = BPlasmaSi
    call scatter_distribution(1, nX, nSi_I, BSi_I, DtSi)

  end subroutine scatter_local
  !============================================================================
  subroutine to_streaming(Work_C, Distr_GI)

    real, intent(inout):: Work_C(iPMin:iPMax,nMu,nS)
    real, intent(inout):: Distr_GI(-1:nS+2,-1:nMu+2,iPMin:iPMax)
    integer:: i
    !--------------------------------------------------------------------------
    if(nProc > 1) call gather_blocks(Work_C)
    do i = iFirst, iLast
       Distr_GI(1:nS,1:nMu,i) = transpose(Work_C(i,:,:))
    end do

  end subroutine to_streaming
  !============================================================================
  subroutine gather_blocks(Data_C)

    real, intent(inout):: Data_C(:,:,:)
    integer:: nCount_I(0:nProc-1), Offset_I(0:nProc), nBlock, k
    !------------------------------------------------------------------------
    nBlock = size(Data_C,1)*size(Data_C,2)
    do k = 0, nProc
       Offset_I(k) = nBlock*(k*size(Data_C,3)/nProc)
    end do
    nCount_I = Offset_I(1:nProc) - Offset_I(0:nProc-1)
    call MPI_allgatherv(MPI_IN_PLACE, 0, MPI_REAL, Data_C, nCount_I, &
         Offset_I(0:nProc-1), MPI_REAL, iComm, iError)

  end subroutine gather_blocks
  !============================================================================
  subroutine check_stream_scatter(NameTest, nStep, Result_VI, Off_V, &
       History_VII, iMfp)

    ! Independent checks for 80 x 48 cells in p and mu. An upwind sweep
    ! along s for each mu (in order of increasing mu on the spiral),
    ! limited Koren corrections and a symmetric LDL^T solve per s for
    ! the live D_mumu give N/N0 and A1 at the finest step
    ! and L1, L1_s and L1_mu of the coarsest run against the finest.
    ! Halving the step should cut all three differences by about three
    ! (first-order time error, measured against Dt/4, not against zero).

    character(len=*), intent(in):: NameTest
    integer, intent(in):: nStep, iMfp
    real, intent(in):: Result_VI(nResult,3), Off_V(nResult), &
         History_VII(2,0:nSample,3)
    real:: Ref_I(5), Time_I(0:nSample), Plot_VI(6,0:nSample), TolOff
    character(len=24):: NameSteps
    integer:: i
    logical:: IsPass
    character(len=12):: NameStep
    !--------------------------------------------------------------------------
    if(UseFocusing)then
       TolOff = TolOutflow*abs(Off_V(2))
       NameSteps = '0.9, 0.45 and 0.225 s'
       if(IsFull)then
          select case(iMfp)
          case(1) ! 0.5 au
             Ref_I = [0.98926723, 1.33232136, 0.00319324, &
                  0.00156283, 0.00024101]
          case(2) ! 1.5 au
             Ref_I = [0.99383062, 1.95596583, 0.00592283, &
                  0.00234131, 0.00015672]
          case(3) ! 5.0 au
             Ref_I = [0.99594266, 2.44895569, 0.01408177, &
                  0.00331432, 0.00011500]
          end select
       else
          select case(iMfp)
          case(1) ! 0.5 au
             Ref_I = [0.99858440, 1.34278568, 0.00645244, &
                  0.00500336, 0.00111924]
          case(2) ! 1.5 au
             Ref_I = [0.99765040, 1.81699934, 0.00726071, &
                  0.00541702, 0.00119591]
          case(3) ! 5.0 au
             Ref_I = [0.99739481, 2.09443613, 0.00837622, &
                  0.00556933, 0.00141275]
          end select
       end if
    else
       TolOff = TolNumber
       NameSteps = '4.5, 2.25 and 1.125 s'
       if(IsFull)then
          Ref_I = [0.66400007, 0.60155473, 0.01153401, 0.00946173, 0.00690995]
       else
          Ref_I = [0.85885485, 0.63032501, 0.01655873, 0.01097994, 0.00330292]
       end if
    end if
    write(*,'(a)') '    dt[s]       N/N0         A1       L1       L1_s'// &
         '     L1_mu     min f'
    do i = 1, 3
       Plot_VI(2*i-1:2*i,:) = History_VII(:,:,i)
       write(*,'(f9.3,2f11.7,3f10.6,es11.2)') &
            3600*tFinal/(nStep*2**(i-1)), &
            1 + Result_VI(1,i), Result_VI(6,i), Result_VI(3:5,i), &
            Result_VI(14,i)
    end do
    write(*,'(a,2f11.7)') '      off', 1 + Off_V(1), Off_V(6)
    write(*,'(a,f5.3,a)') ' L1, L1_s and L1_mu relative to the ', &
         900*tFinal/nStep, ' s run'
    write(NameStep,'(i0)') nStep
    Time_I = [(tFinal*i/nSample, i=0,nSample)]
    call save_plot_file(NameFile=NameTest//'_'//trim(NameStep)// &
         '_hist.out', TypeFileIn='ascii', TimeIn=tFinal, nStepIn=nStep, &
         StringHeaderIn=NameTest//': t in h, N/N0 and A1 at '// &
         trim(NameSteps)//' steps', &
         NameVarIn='t N A1 NHalf A1Half NRef A1Ref', Coord1In_I=Time_I, &
         VarIn_VI=Plot_VI)
    IsPass = all(Result_VI(14,:) >= 0.0) .and. Off_V(14) >= 0.0 .and. &
         abs(Off_V(1) - Off_V(2)) <= TolOff .and. &
         all(abs(History_VII(1,nSample,:) - 1 - Result_VI(1,:)) &
         <= TolNumberScat) .and. &
         all(abs(History_VII(2,nSample,:) - Result_VI(6,:)) &
         <= TolNumberScat) .and. &
         all(History_VII(1,1:,:) <= History_VII(1,0:nSample-1,:) &
         + TolNumberScat) .and. &
         Result_VI(6,1) < Off_V(6) .and. &
         abs(1 + Result_VI(1,3) - Ref_I(1)) < 1e-4 .and. &
         abs(Result_VI(6,3) - Ref_I(2)) < 1e-4 .and. &
         all(abs(Result_VI(3:5,1)/Ref_I(3:5) - 1) < TolL1) .and. &
         all(abs(3*Result_VI(3:5,2) - Result_VI(3:5,1)) &
         < 0.1*Result_VI(3:5,1))
    write(*,'(a,es8.1)') ' check: nonnegative f, no gain in N,'// &
         ' lower A1 than off, |off N/N0 - exact| <=', TolOff
    write(*,'(a)') ' |fine N/N0, A1 errors| < 1e-4; coarse norms'// &
         ' within 2%, 3*half-step norms within 10% of coarse'
    if(IsPass)then
       write(*,'(a)') NameTest//': PASS'
    else
       write(*,'(a)') NameTest//': FAIL'
    end if

  end subroutine check_stream_scatter
  !============================================================================
  subroutine set_size(IsFullIn)

    ! The full size (IsFullIn = .true.) or the fast default: the line ends
    ! at SMax after nS cells of 0.005 au, and the runs end at tFinal. For
    ! streaming, the error of N/N0, that of the outflow through the inner
    ! end, is up to 1.0e-3 at 0.125 h (fast runs) and 1.2e-4 at 1 h (full
    ! runs), hence the two tolerances TolNumber. With focusing only 0.3% of
    ! the protons leave (2.96e-3 at 0.125 h, 3.04e-3 at 1 h), and TolNumber
    ! would accept anything from 0.1% to 0.5% in the fast size. The runs
    ! with focusing take TolOutflow instead, 10% of the exact outflow in
    ! both sizes, a fixed part of the quantity tested: their errors are
    ! 8.0e-6 (Step) and 1.12e-4 (Mu96) at 0.125 h, 1.42e-4 (Step) and
    ! 1.71e-4 (Mu96) at 1 h, i.e. 0.3%, 3.8%, 4.7% and 5.6% of the outflow,
    ! so the margins are 37, 2.6, 2.1 and 1.78.

    logical, optional, intent(in):: IsFullIn
    !--------------------------------------------------------------------------
    IsFull = .false.
    if(present(IsFullIn)) IsFull = IsFullIn
    if(IsFull)then
       nS = 440; SMax = 2.2175; tFinal = 1.0; TolNumber = 5e-4
       NameTime = '1 h'; NameRangeS = '(0.0175 to 2.2175 au)'
    else
       nS = 80; SMax = 0.4175; tFinal = 0.125; TolNumber = 2e-3
       NameTime = '0.125 h'; NameRangeS = '(0.0175 to 0.4175 au)'
    end if

  end subroutine set_size
  !============================================================================
  subroutine run_test(NameTest, NameCase, nMuIn, nStep_I, RefL1Run_I, &
       RefL1sRun_I, RefOffIn_I)

    ! Runs on nMuIn cells in mu with nStep_I steps, in the size of
    ! set_size and on the field line of UseFocusing: prints a banner and
    ! the setup, makes the runs, then prints the tables (one row per run)
    ! and PASS or FAIL. RefL1Run_I and RefL1sRun_I: the reference values of
    ! L1 and L1_s of the runs. If RefOffIn_I is present (with focusing):
    ! one more run, with nStep_I(1) steps and focusing switched off, a
    ! table of the effect of focusing, and RefOffIn_I, the reference values
    ! of L1 and L1_s of that run, for PASS.

    character(len=*), intent(in):: NameTest, NameCase
    integer, intent(in):: nMuIn, nStep_I(:)
    real, intent(in):: RefL1Run_I(:), RefL1sRun_I(:)
    real, optional, intent(in):: RefOffIn_I(2)

    ! Results of the runs and of the run with focusing switched off
    real:: Result_VI(nResult,size(nStep_I)), ResultOff_V(nResult)
    integer:: iRun
    character(len=12):: NameStep
    character(len=len(NameTest)+len(NameCase)+2):: NameTitle
    !--------------------------------------------------------------------------
    call set_momentum_grid
    call set_grid_mu_s(nMuIn)
    NameTitle = NameTest//': '//NameCase
    if(iProc == 0)then
       write(*,'(/,4x,a,/,4x,a)') NameTitle, repeat('-', len(NameTitle))
       if(UseFocusing)then
          write(*,'(a)') ' streaming and focusing: Parker spiral (rc ='// &
               ' 0.933 au), no scattering or'
          write(*,'(a)') ' plasma terms; exact f = f0 along ds/dt ='// &
               ' mu*v, dmu/dt = (1 - mu**2)*v/(2*L),'
          write(*,'(a)') ' 1/L = -dlnB/ds, from parcels; t = 0 to '// &
               trim(NameTime)//', s in au, p in p10 (10 MeV)'
       else
          write(*,'(a)') ' streaming alone: uniform tube, no focusing,'// &
               ' scattering or plasma terms;'
          write(*,'(a)') ' exact f = f0(s - mu*v*t, p, mu), t = 0 to '// &
               trim(NameTime)//', s in au, p in p10 (10 MeV)'
       end if
       write(*,'(a)') ' f0 = S(p)*(1 + 0.6*mu)*exp(-(s - 0.1)**2/'// &
            '(2*0.02**2)),'
       write(*,'(a)') ' S = exp(1 - 1/(1 - z**2)), z = ln(p)/0.35;'// &
            ' 80 log cells in p (0.27 to 1.5),'
       write(*,'(1x,i0,a,i0,a)') nS, ' cells in s '//trim(NameRangeS)// &
            ', ', nMu, ' cells in mu; implicit2 per p cell'
       write(*,'(a)') ' and step (s first, Koren limiter), Dt = '// &
            trim(NameTime)//'/nStep'
    end if
    UseKoren = .true.
    do iRun = 1, size(nStep_I)
       write(NameStep,'(i0)') nStep_I(iRun)
       call run_pulse(nStep_I(iRun), NameTest//'_'//trim(NameStep), &
            Result_VI(:,iRun))
    end do
    if(present(RefOffIn_I))then
       ! The first run once more in the uniform tube
       UseFocusing = .false.
       call set_grid_mu_s(nMuIn)
       if(iProc == 0) write(*,'(a)') ' focusing switched off (uniform tube):'
       write(NameStep,'(i0)') nStep_I(1)
       call run_pulse(nStep_I(1), NameTest//'_'//trim(NameStep)//'_off', &
            ResultOff_V)
       ! Back to the Parker spiral and its grid
       UseFocusing = .true.
       call set_grid_mu_s(nMuIn)
    end if
    UseKoren = .false.
    call print_tables(nStep_I, Result_VI, RefL1Run_I, RefL1sRun_I)
    if(present(RefOffIn_I))then
       call print_effect(nStep_I(1), Result_VI(:,1), ResultOff_V, &
            RefOffIn_I(1), RefOffIn_I(2))
       call check_runs(NameTest, &
            reshape([Result_VI, ResultOff_V], [nResult, size(nStep_I) + 1]), &
            [RefL1Run_I, RefOffIn_I(1)], [RefL1sRun_I, RefOffIn_I(2)], &
            size(nStep_I))
    elseif(UseFocusing)then
       call check_runs(NameTest, Result_VI, RefL1Run_I, RefL1sRun_I, &
            size(nStep_I))
    else
       call check_runs(NameTest, Result_VI, RefL1Run_I, RefL1sRun_I)
    end if

  end subroutine run_test
  !============================================================================
  subroutine run_pulse(nStep, NameFile, Result_V)

    ! One run with nStep steps to tFinal on the grids of set_momentum_grid
    ! and set_grid_mu_s; Result_V as described at nResult. Every quarter of
    ! the run, the exact solution, the sums and one line of diagnostics. If
    ! iProc = 0, writes NameFile.out and NameFile_mu.out. With focusing,
    ! the exact solution at the times of the diagnostics is found before
    ! the run (set_exact_focusing; not in the wall time of the run).

    integer, intent(in):: nStep
    character(len=*), intent(in):: NameFile
    real, intent(out):: Result_V(nResult)

    ! f of the momentum cells of this processor (s first, mu second, two
    ! layers of ghost cells) and -H_mus at the nodes
    real, allocatable:: Distr_GI(:,:,:), Hamiltonian_NI(:,:,:)
    ! Exact cell averages of one momentum cell
    real:: Exact_C(nS,nMu)
    ! The times of the diagnostics
    real:: Time_I(4)
    real:: Dt, Time, CpuTime
    integer:: i, iStep
    !--------------------------------------------------------------------------
    allocate(Distr_GI(-1:nS+2,-1:nMu+2,iFirst:iLast), &
         Hamiltonian_NI(-1:nS+1,-1:nMu+1,iFirst:iLast))
    Dt = tFinal/nStep
    if(UseFocusing)then
       ! The first step at or after each quarter of the run, as below (with
       ! fewer than 4 steps some quarters have none; their exact f, at
       ! tFinal, is not used)
       Time_I = tFinal
       do iStep = 1, nStep
          if(4*iStep/nStep == 4*(iStep - 1)/nStep) CYCLE
          Time_I(4*iStep/nStep) = tFinal*iStep/nStep
       end do
       Time_I(4) = tFinal
       call set_exact_focusing(Time_I)
    end if
    call init_sums
    call MPI_barrier(iComm, iError)
    CpuTime = MPI_wtime()
    do i = iFirst, iLast
       call set_initial_f(i, Distr_GI(:,:,i))
       call set_streaming(i, Hamiltonian_NI(:,:,i))
       call add_sums(i, Distr_GI(:,:,i))
    end do
    do iStep = 1, nStep
       do i = iFirst, iLast
          call set_ghost_cells(Distr_GI(:,:,i))
          call advance_streaming(Distr_GI(:,:,i), Hamiltonian_NI(:,:,i), &
               Dt)
          DistrMin = min(DistrMin, minval(Distr_GI(1:nS,1:nMu,i)))
       end do
       ! The first step at or after each quarter of the run
       if(4*iStep/nStep == 4*(iStep - 1)/nStep) CYCLE
       Time = tFinal*iStep/nStep
       if(iStep == nStep) Time = tFinal
       do i = iFirst, iLast
          if(UseFocusing)then
             call add_sums(i, Distr_GI(:,:,i), &
                  ExactFocus_CIII(:,:,4*iStep/nStep,i))
          else
             call set_exact_streaming(i, Time, Exact_C)
             call add_sums(i, Distr_GI(:,:,i), Exact_C)
          end if
       end do
       call show_progress(iStep, nStep, Time)
    end do
    call reduce_sums
    CpuTime = MPI_wtime() - CpuTime
    call get_results(Dt, CpuTime, Result_V)
    if(iProc == 0) call save_files(NameFile, nStep)
    deallocate(Distr_GI, Hamiltonian_NI)

  end subroutine run_pulse
  !============================================================================
  subroutine set_momentum_grid

    ! Momentum grid: nP logarithmic cells in p from PMin to PMax (0.73 to
    ! 22 MeV). The release spectrum
    !   S = exp(1 - 1/(1 - z**2)) for |z| < 1 (0 else), z = ln(p)/0.35,
    ! holds protons from 5 to 20 MeV, most at 10 MeV. Test 5 streams
    ! the 34 cells with S > 0. Test 7 streams all 80 in every run. The
    ! speed is relativistic: with x = p*p10/(m*c) (m: proton mass),
    ! v = c*x/sqrt(1 + x**2) (1.04 au/h at 10 MeV), and the kinetic energy
    ! is E = m*c**2*(sqrt(1 + x**2) - 1). The cell averages of S, v and E
    ! use the Gauss-Legendre rule in ln p with nGaussP0 nodes and the
    ! weight p**3 (i.e. p**2*dp). iBand: the cell with its center closest
    ! to p10.

    ! Gauss-Legendre nodes and weights on [-1,1]
    real:: x_I(nGaussP0), w_I(nGaussP0)
    real:: LnP, p, Weight
    integer:: i, l, nActive
    !--------------------------------------------------------------------------
    call gauss_legendre(nGaussP0, x_I, w_I)
    do i = 0, nP
       LnPFace_I(i) = log(PMin) + i*log(PMax/PMin)/nP
    end do
    do i = 1, nP
       DeltaQ_I(i) = (exp(3*LnPFace_I(i)) - exp(3*LnPFace_I(i-1)))/3
       Spectrum_I(i) = 0.0; Speed_I(i) = 0.0; Energy_I(i) = 0.0
       do l = 1, nGaussP0
          LnP = 0.5*(LnPFace_I(i-1) + LnPFace_I(i) &
               + (LnPFace_I(i) - LnPFace_I(i-1))*x_I(l))
          p = exp(LnP)
          Weight = 0.5*(LnPFace_I(i) - LnPFace_I(i-1))*w_I(l)*p**3 &
               /DeltaQ_I(i)
          Spectrum_I(i) = Spectrum_I(i) + Weight*spectrum(p)
          Speed_I(i) = Speed_I(i) + Weight*speed(p)
          Energy_I(i) = Energy_I(i) + Weight*kinetic(p)
       end do
    end do
    iBand = minloc(abs(LnPFace_I(0:nP-1) + LnPFace_I(1:nP)), DIM=1)
    iPMin = nP + 1; iPMax = 0
    do i = 1, nP
       if(Spectrum_I(i) <= 0.0) CYCLE
       iPMin = min(iPMin, i); iPMax = i
    end do
    nActive = iPMax - iPMin + 1
    iFirst = iPMin + (iProc*nActive)/nProc
    iLast  = iPMin + ((iProc + 1)*nActive)/nProc - 1

  end subroutine set_momentum_grid
  !============================================================================
  subroutine set_grid_mu_s(nMuIn)

    ! Grids in mu (nMuIn uniform cells from -1 to 1, one ghost face at
    ! either end) and in s (nS cells of 0.005 au from SMin to SMax), the
    ! field line of UseFocusing, the cell volumes dmu*int(ds/B) for
    ! implicit2, the cell averages in s of the pulse
    ! exp(-(s - s0)**2/(2*sigma**2)), s0 = 0.1 au and sigma = 0.02 au
    ! (Gauss-Legendre rule with nGaussS0 nodes), and nBelow, the number of
    ! cells with centers below s0. In the uniform tube (B = 1) the volumes
    ! are ds*dmu and the averages are over ds; on the Parker spiral, see
    ! set_parker_spiral.

    integer, intent(in):: nMuIn

    ! Gauss-Legendre nodes and weights on [-1,1]
    real:: x_I(nGaussS0), w_I(nGaussS0)
    integer:: j, k
    !--------------------------------------------------------------------------
    nMu = nMuIn
    if(allocated(Mu_I)) deallocate(Mu_I, MuCell_I, SFace_I, SCell_I, &
         Pulse_I, Volume_G, RFace_I, Tube_I, RelVolume_I)
    allocate(Mu_I(-1:nMu+1), MuCell_I(nMu), SFace_I(0:nS), SCell_I(nS), &
         Pulse_I(nS), Volume_G(0:nS+1,0:nMu+1), RFace_I(-1:nS+1), &
         Tube_I(-1:nS+1), RelVolume_I(0:nS+1))
    DeltaMu = 2.0/nMu
    do j = -1, nMu + 1
       Mu_I(j) = -1 + j*DeltaMu
    end do
    Mu_I(0) = -1.0; Mu_I(nMu) = 1.0
    MuCell_I = 0.5*(Mu_I(0:nMu-1) + Mu_I(1:nMu))
    DeltaS = (SMax - SMin)/nS
    do k = 0, nS
       SFace_I(k) = SMin + k*DeltaS
    end do
    SCell_I = 0.5*(SFace_I(0:nS-1) + SFace_I(1:nS))
    call gauss_legendre(nGaussS0, x_I, w_I)
    if(UseFocusing)then
       call set_parker_spiral(x_I, w_I)
    else
       RFace_I = 0.0; Tube_I = 1.0; RelVolume_I = 1.0
       do k = 1, nS
          Pulse_I(k) = 0.5*sum(w_I*exp_cut(0.5*((SCell_I(k) &
               + 0.5*DeltaS*x_I - sRelease)/Sigma)**2))
       end do
    end if
    do k = 0, nS + 1
       Volume_G(k,:) = DeltaS*DeltaMu*RelVolume_I(k)
    end do
    nBelow = count(SCell_I < sRelease - 0.25*DeltaS)

  end subroutine set_grid_mu_s
  !============================================================================
  subroutine set_parker_spiral(x_I, w_I)

    ! The Parker spiral (UseFocusing = .true.; see the module header):
    ! - r at the faces in s, with one ghost face at either end, from
    !   s = (r*sec(psi) + rc*asinh(r/rc))/2 (function radius), and
    !   1/B = r**2*cos(psi) there (function tube), for the Hamiltonian
    !   function at the nodes (set_streaming);
    ! - the cell volumes in s, int(ds/B) = d(r**3/3), divided by ds, with
    !   one ghost cell at either end (implicit2 needs the volumes of the
    !   ghost cells): 4.0e-4 in the first cell, 0.149 in the last one of the
    !   fast size and 1.30 in the last one of the full size;
    ! - the cell averages of the pulse with the weight ds/B, the volume of
    !   the phase space per unit flux: int(exp(...)*ds/B)/int(ds/B) by the
    !   Gauss-Legendre rule with the nodes x_I and weights w_I (on [-1,1]).
    ! The volumes and the nodes of the Hamiltonian function use the same B,
    ! which makes the discrete speeds right: in s, mu_j*v times the ratio
    ! of 1/B at the face to its average over the cell (1 to within the
    ! change of B across the cell); in mu, (1 - mu**2)*v/(2*L) averaged
    ! over the cell with the weight ds/B. (Any volumes would keep a uniform
    ! f uniform: the increments of H around a cell add up to 0.)

    real, intent(in):: x_I(nGaussS0), w_I(nGaussS0)

    ! Gauss-Legendre weights times 1/B at the nodes
    real:: Weight_I(nGaussS0)
    integer:: k, l
    !--------------------------------------------------------------------------
    do k = -1, nS + 1
       RFace_I(k) = radius(SMin + k*DeltaS)
       Tube_I(k) = tube(RFace_I(k))
    end do
    do k = 0, nS + 1
       RelVolume_I(k) = (RFace_I(k)**3 - RFace_I(k-1)**3)/(3*DeltaS)
    end do
    do k = 1, nS
       do l = 1, nGaussS0
          Weight_I(l) = w_I(l)*tube(radius(SCell_I(k) + 0.5*DeltaS*x_I(l)))
       end do
       Pulse_I(k) = 0.5*sum(Weight_I*exp_cut(0.5*((SCell_I(k) &
            + 0.5*DeltaS*x_I - sRelease)/Sigma)**2))/RelVolume_I(k)
    end do

  end subroutine set_parker_spiral
  !============================================================================
  subroutine set_initial_f(iP, Distr_G)

    ! f of the momentum cell iP at t = 0: the cell averages of
    !   f0 = S(p)*(1 + 0.6*mu)*exp(-(s - s0)**2/(2*sigma**2))
    ! (weight ds/B in s, see set_grid_mu_s; the factor 1 + 0.6*mu is
    ! linear: its value at the cell center), plus
    ! cFloor = 1e-30 in every physical cell, so that no value underflows
    ! (the tails of the pulse would; NAG reports underflows when the run
    ! ends); the floor changes no printed digit and the files by less than
    ! 2e-27 of their maximum. The ghost cells are 0.

    integer, intent(in):: iP
    real, intent(out):: Distr_G(-1:nS+2,-1:nMu+2)

    integer:: j
    !--------------------------------------------------------------------------
    Distr_G = 0.0
    do j = 1, nMu
       Distr_G(1:nS,j) = Spectrum_I(iP)*(1 + Tilt*MuCell_I(j))*Pulse_I &
            + cFloor
    end do

  end subroutine set_initial_f
  !============================================================================
  subroutine set_ghost_cells(Distr_G)

    ! Ghost cells in mu: mirror images beyond mu = -1 and 1 (with
    ! 1 - mu**2 = 0 at both ends there is no flux across them). The two
    ! layers of ghost cells beyond either end in s keep f = 0: no inflow,
    ! free outflow.

    real, intent(inout):: Distr_G(-1:nS+2,-1:nMu+2)
    !--------------------------------------------------------------------------
    Distr_G(:,0) = Distr_G(:,1); Distr_G(:,-1) = Distr_G(:,2)
    Distr_G(:,nMu+1) = Distr_G(:,nMu)
    Distr_G(:,nMu+2) = Distr_G(:,nMu-1)

  end subroutine set_ghost_cells
  !============================================================================
  subroutine set_streaming(iP, Hamiltonian_N)

    ! The streaming and focusing terms of the momentum cell iP: -H_mus at
    ! the nodes.
    !
    ! Poisson bracket form. Per unit magnetic flux, the phase volume of a
    ! flux tube is dV = (ds/B)*d(p**3/3)*dmu. With the Hamiltonian function
    !
    !   H_mus = (1 - mu**2)*v/(2*B),
    !
    ! streaming and focusing make one Poisson bracket in (mu, s):
    !
    !   (1/B)*df/dt + {f, H_mus}_{mu,s} = 0,
    !   {f, H}_{mu,s} = df/dmu*dH/ds - df/ds*dH/dmu,
    !
    ! since -dH/dmu = mu*v/B (streaming) and dH/ds = (1 - mu**2)*v/(2*B*L)
    ! (focusing). The bracket is a divergence in (mu, s): integrated over a
    ! cell it is a sum of fluxes f_face*deltaH, where deltaH, the difference
    ! of H between the two end nodes of the face, is the exact integral of
    ! the phase velocity across the face. H is given at the nodes
    ! (s_k+1/2, mu_j+1/2), with 1/B at the nodes from Tube_I (1 in the
    ! uniform tube, r**2*cos(psi) on the Parker spiral):
    ! - s faces: deltaH = v/(2*B)*((mu_j+1/2)**2 - (mu_j-1/2)**2)
    !   = mu_j*v*dmu/B, with the cell center mu_j: all particles in one cell
    !   in mu move at the speed mu_j*v (the pulses of neighboring cells are
    !   v*dmu*t apart, 0.044 au after 1 h at 10 MeV with 48 cells, while
    !   the exact f is sheared continuously across each cell; with
    !   focusing, the beam in the last cell moves at (1 - dmu/2)*v, 2.1%
    !   slower than v with 48 cells, and trails the exact beam);
    ! - mu faces: deltaH = (1 - (mu_j+1/2)**2)*v/2*(1/B(s_k+1/2) -
    !   1/B(s_k-1/2)), the focusing: 0 in the uniform tube; on the Parker
    !   spiral 1/B grows outward, so this flux goes toward larger mu in
    !   every cell, at the rate (1 - mu**2)*v/(2*L) averaged over the cell
    !   in s, and it is 0 across mu = -1 and 1.
    ! With the cell volume V = dmu*int(ds/B) (Volume_G), the cell averages
    ! in the uniform tube obey df_j,k/dt = -mu_j*v*(f_j,k+1/2 - f_j,k-1/2)/ds,
    ! the finite-volume form of the streaming term. The uniform tube
    ! switches off the focusing, and only that. implicit2 takes s as the
    ! first and mu as the second coordinate. Swapping the coordinates
    ! changes the sign of the bracket, so the nodes hold -H_mus.

    integer, intent(in):: iP
    real, intent(out):: Hamiltonian_N(-1:nS+1,-1:nMu+1)

    integer:: j
    !--------------------------------------------------------------------------
    do j = -1, nMu + 1
       Hamiltonian_N(:,j) = -0.5*(1 - Mu_I(j)**2)*Speed_I(iP)*Tube_I
    end do

  end subroutine set_streaming
  !============================================================================
  subroutine advance_streaming(Distr_G, Hamiltonian_N, Dt)

    ! One step Dt of the streaming (and focusing) terms for one momentum
    ! cell: implicit2 with s as the first and mu as the second coordinate
    ! (Volume_G = dmu*int(ds/B), Hamiltonian_N = -H_mus at the nodes). In
    ! the step:
    ! - the first-order upwind fluxes are implicit (backward Euler, the
    !   upwind neighbor at the new time level);
    ! - the second-order corrections are explicit, from f at the start of
    !   the step: on the outflow face, f_face = f + l with the Koren limiter
    !   (UseKoren = .true.), D = f_down - f, Du = f - f_up and
    !     l = sign(1,D)*min(|D|, max(2*|D| + sign(1,D)*Du, 0)/6),
    !   i.e. f_face = f + D/3 + Du/6 (third-order upwind-biased) where the
    !   limiter is not active; the sum of the corrections leaving a cell is
    !   also limited by the upwind difference (second limiter);
    ! - first order in time: the implicit upwind part adds the diffusion
    !   (mu*v)**2*Dt/2, which widens the pulse of width sigma to about
    !   sqrt(sigma**2 + (mu*v)**2*Dt*t) (0.039 au after 1 h at 3.6 s, for
    !   10 MeV and mu ~ 1); it offsets part of the error from the mu cells;
    ! - each row of fixed mu is one tridiagonal system along s, solved
    !   directly with the Thomas algorithm (IsTetradiagNoUu). In the uniform
    !   tube there is no flux across the mu faces and the rows are not
    !   coupled (Ll = Uu = 0). On the Parker spiral the focusing flux goes
    !   toward larger mu in every cell, so each row takes its inflow from
    !   the row below only (Uu = 0): the rows, from mu = -1 up, take the
    !   row below at the new time level, and the one sweep solves the
    !   implicit system exactly;
    ! - implicit, so Dt need not keep C = mu*v*Dt/ds <= 1 for stability,
    !   but f stays positive only for a smaller C (with 12 cells in mu,
    !   min f < 0 at max C = 1.05, not at 0.70); here max C = 0.29, 0.072
    !   and 0.018 for 3.6, 0.9 and 0.225 s (0.28, 0.069 and 0.017 with 16
    !   cells in mu). The Courant number of focusing,
    !   (1 - mu**2)*v*Dt/(2*L*dmu), is largest in the first cell in s (L =
    !   0.010 au averaged over that cell, 0.0088 au at the inner end): 0.44
    !   and 0.11 for 0.9 and 0.225 s with 48 cells in mu (0.15 and 0.037
    !   with 16), 0.22 for 0.225 s with 96 cells (0.073 with 32); with 96
    !   cells and 0.9 s (0.88), f stays positive too.
    ! The second limiter sums the outflow increments of all four faces of
    ! the cell, so it does not depend on the order of the coordinates.

    real, intent(inout):: Distr_G(-1:nS+2,-1:nMu+2)
    real, intent(in):: Hamiltonian_N(-1:nS+1,-1:nMu+1), Dt

    ! Time step for implicit2, which may change it
    real:: DtIn
    !--------------------------------------------------------------------------
    DtIn = Dt
    ! IsTetradiagNoUu: implicit2 solves the rows from mu = -1 up and drops
    ! Uu, the inflow from the row above. This is valid only because every
    ! mu-face increment of the nodes (H(i-1,j) - H(i,j) in implicit2, here
    ! (1 - (mu_j+1/2)**2)*v/2 times the increment of 1/B across the cell)
    ! is >= 0, as B falls outward everywhere on the line (0 in the uniform
    ! tube), and because no Diffusion_FY is passed. With Diffusion_FY or on
    ! a field line where B grows outward anywhere, call implicit2 without
    ! IsTetradiagNoUu (implicit2 only tests whether it is present, so
    ! .false. would not switch it off).
    call implicit2(nS, nMu, Distr_G, Volume_G, Hamiltonian_N, DtIn=DtIn, &
         IsTetradiagNoUu=.true.)

  end subroutine advance_streaming
  !============================================================================
  subroutine set_exact_streaming(iP, Time, Exact_C)

    ! Exact_C: the exact f of the momentum cell iP at Time,
    ! f0(s - mu*v*Time, p, mu) with f0 = 0 below SMin, averaged over each
    ! cell with Gauss-Legendre rules in ln p (nGaussP nodes, weight p**3)
    ! and in mu (nGaussMu nodes) and exactly in s with the error function
    ! (the shifted cell starts at SMin at the earliest)

    integer, intent(in):: iP
    real, intent(in):: Time
    real, intent(out):: Exact_C(nS,nMu)

    ! Gauss-Legendre nodes and weights on [-1,1] in ln p and in mu
    real:: xP_I(nGaussP), wP_I(nGaussP), xMu_I(nGaussMu), wMu_I(nGaussMu)
    real:: LnP, p, Weight, v, Mu, Shift, Erf_I(0:nS)
    integer:: j, k, l, m
    !--------------------------------------------------------------------------
    call gauss_legendre(nGaussP, xP_I, wP_I)
    call gauss_legendre(nGaussMu, xMu_I, wMu_I)
    Exact_C = 0.0
    do l = 1, nGaussP
       LnP = 0.5*(LnPFace_I(iP-1) + LnPFace_I(iP) &
            + (LnPFace_I(iP) - LnPFace_I(iP-1))*xP_I(l))
       p = exp(LnP)
       Weight = 0.5*(LnPFace_I(iP) - LnPFace_I(iP-1))*wP_I(l)*p**3 &
            /DeltaQ_I(iP)*spectrum(p)
       if(Weight <= 0.0) CYCLE
       v = speed(p)
       do j = 1, nMu; do m = 1, nGaussMu
          Mu = MuCell_I(j) + 0.5*DeltaMu*xMu_I(m)
          Shift = v*Mu*Time
          do k = 0, nS
             Erf_I(k) = erf((max(SFace_I(k) - Shift, SMin) - sRelease) &
                  /(sqrt(2.0)*Sigma))
          end do
          Exact_C(:,j) = Exact_C(:,j) + Weight*0.5*wMu_I(m) &
               *(1 + Tilt*Mu)*(Erf_I(1:nS) - Erf_I(0:nS-1))
       end do; end do
    end do
    Exact_C = Exact_C*sqrt(0.5*cPi)*Sigma/DeltaS

  end subroutine set_exact_streaming
  !============================================================================
  subroutine set_exact_focusing(Time_I)

    ! ExactFocus_CIII(:,:,iTime,iP): the exact f of the momentum cells iP
    ! of this processor at the times Time_I(iTime) of the diagnostics,
    ! averaged over each cell; found again only if the grid or the times
    ! have changed.
    !
    ! Along the characteristics of the Parker spiral,
    !   ds/dt = mu*v,   dmu/dt = (1 - mu**2)*v/(2*L),
    ! f is constant, and the flow keeps the phase volume dmu*ds/B
    ! (Liouville: d(mu*v/B)/ds + d((1 - mu**2)*v/(2*L*B))/dmu = 0 for
    ! 1/L = -dlnB/ds). The number of particles in a cell, the integral of
    ! f*dmu*ds/B over it (the V*f that implicit2 advances), is therefore
    ! the integral of f0 over the part of the phase space at t = 0 that the
    ! flow takes into the cell. The paths depend on v only through the path
    ! length l = v*t, so one set of paths serves all momenta. The cell
    ! averages come from parcels of f0 followed forward:
    ! - parcels: the nParcel points of a Fibonacci lattice, nParcel the
    !   first Fibonacci number from nParcelFast (fast size) or nParcelFull
    !   (full size) on, and a the one before it. Point n (0 to nParcel - 1)
    !   has mu0 = -1 + 2*(n + 1/2)/nParcel and s0 = 0.1 + 0.02*x, where the
    !   normal distribution function of x is u = (mod(n*a, nParcel) +
    !   1/2)/nParcel between its values at (SMin - 0.1)/0.02 and 8: the
    !   points are uniform in mu and follow the pulse in s. A point stands
    !   for the part of the phase volume (1 + 0.6*mu)*dmu*ds/B around it,
    !   so its weight is (1 + 0.6*mu0)/B(s0) times a constant;
    ! - paths: steps of DeltaLength in l for (r, mu) with the classical
    !   Runge-Kutta method (advance_parcel); a parcel leaves when it is at
    !   or beyond either end of the line after a step;
    ! - cells: after each step the weights of the parcels are summed in the
    !   cells in (s, mu) where they are, over all processors. Each node in
    !   ln p (nGaussP Gauss-Legendre nodes per cell, weight p**3*S(p), as
    !   in set_exact_streaming) at each time takes these sums interpolated
    !   linearly to its path length v*t (in one step a parcel moves by at
    !   most 0.4 of a cell in s, and in mu by (1 - mu**2)*DeltaLength/(2*L),
    !   up to 0.11 near the inner end: 0.9 of a cell with 16 cells in mu,
    !   5.5 cells with 96); the result is divided by the cell volume
    !   dmu*int(ds/B) and scaled so that the exact f holds the particles of
    !   the initial f at t = 0;
    ! - parallel: the parcels are split among the processors. The weights
    !   are rounded to whole multiples of a quantum, 2**-50 of an upper
    !   bound of their total (this changes a weight by less than 1e-6 of
    !   itself), so all sums of them are exact, in any order, and do not
    !   depend on nProc.
    ! With ten times more parcels, L1 of the fast runs changes by 0.08%
    ! with 16 cells in mu and by 0.4% with 32, L1_s by less than 0.1%, and
    ! N/N0 of the exact f by 3e-6. With half the step DeltaLength, L1
    ! changes by less than 0.1% (0.04% and 0.07% with 16 and 32 cells in
    ! mu in the fast size, 0.02% in the full size), L1_s by up to 0.43%
    ! (fast) and 0.04% (full), and N/N0 of the exact f by 1.3e-6 (fast)
    ! and 2.7e-6 (full), less than 0.1% of the outflow. Paths followed
    ! backward from nodes in each cell would fail: at 1 h the beam is
    ! narrower than one cell in mu.

    real, intent(in):: Time_I(4)

    ! Gauss-Legendre nodes and weights on [-1,1] in ln p
    real:: xP_I(nGaussP), wP_I(nGaussP)
    ! Nodes in ln p at the times of the diagnostics (momentum cells of this
    ! processor): path length v*t, weight, momentum cell and time
    real, allocatable:: Length_I(:), WeightNode_I(:)
    integer, allocatable:: iPNode_I(:), iTimeNode_I(:)
    ! Parcels of this processor: r, mu, weight (a whole number of quanta)
    ! and whether the parcel is on the line
    real, allocatable:: RParcel_I(:), MuParcel_I(:), WeightParcel_I(:)
    logical, allocatable:: IsOn_I(:)
    ! Sums of the weights in the cells after this step and the one before
    real:: Sum_C(nS,nMu), SumOld_C(nS,nMu)
    real:: LnP, p, Weight, LengthMax, Low, High, Quantum, SumWeight, Frac
    real:: CpuTime
    integer:: nParcel, nBefore, nNext, nNode, iNode, iP, l, iTime, n
    integer:: nFirstParcel, nLastParcel, nLevel, iLevel, k, j
    !--------------------------------------------------------------------------
    if(nMuExact == nMu .and. nSExact == nS .and. &
         all(abs(TimeExact_I - Time_I) <= 1e-12*tFinal)) RETURN
    nMuExact = nMu; nSExact = nS; TimeExact_I = Time_I
    CpuTime = MPI_wtime()
    if(allocated(ExactFocus_CIII)) deallocate(ExactFocus_CIII)
    allocate(ExactFocus_CIII(nS,nMu,4,iFirst:iLast))
    ExactFocus_CIII = 0.0
    ! The nodes in ln p of the momentum cells of this processor
    call gauss_legendre(nGaussP, xP_I, wP_I)
    nNode = 4*nGaussP*(iLast - iFirst + 1)
    allocate(Length_I(nNode), WeightNode_I(nNode), iPNode_I(nNode), &
         iTimeNode_I(nNode))
    nNode = 0
    do iP = iFirst, iLast
       do l = 1, nGaussP
          LnP = 0.5*(LnPFace_I(iP-1) + LnPFace_I(iP) &
               + (LnPFace_I(iP) - LnPFace_I(iP-1))*xP_I(l))
          p = exp(LnP)
          Weight = 0.5*(LnPFace_I(iP) - LnPFace_I(iP-1))*wP_I(l)*p**3 &
               /DeltaQ_I(iP)*spectrum(p)
          if(Weight <= 0.0) CYCLE
          do iTime = 1, 4
             nNode = nNode + 1
             Length_I(nNode) = speed(p)*Time_I(iTime)
             WeightNode_I(nNode) = Weight
             iPNode_I(nNode) = iP; iTimeNode_I(nNode) = iTime
          end do
       end do
    end do
    ! The steps in l, the same on all processors: to the longest path, that
    ! of the last node of the last cell with S > 0 at the last time
    LnP = 0.5*(LnPFace_I(iPMax-1) + LnPFace_I(iPMax) &
         + (LnPFace_I(iPMax) - LnPFace_I(iPMax-1))*xP_I(nGaussP))
    LengthMax = speed(exp(LnP))*maxval(Time_I)
    nLevel = ceiling(LengthMax/DeltaLength)
    ! The Fibonacci lattice
    nParcel = 1; nBefore = 1
    do while(nParcel < merge(nParcelFull, nParcelFast, IsFull))
       nNext = nParcel + nBefore; nBefore = nParcel; nParcel = nNext
    end do
    ! The normal distribution function at the ends of the release
    Low = 0.5*erfc((sRelease - SMin)/(sqrt(2.0)*Sigma))
    High = 0.5*erfc(-8/sqrt(2.0))
    ! The quantum: each weight is below 2**50/nParcel quanta
    Quantum = nParcel*(1 + Tilt)*tube(radius(sRelease + 8*Sigma))/2.0**50
    ! The parcels of this processor
    nFirstParcel = (iProc*nParcel)/nProc
    nLastParcel = ((iProc + 1)*nParcel)/nProc - 1
    allocate(RParcel_I(nFirstParcel:nLastParcel), &
         MuParcel_I(nFirstParcel:nLastParcel), &
         WeightParcel_I(nFirstParcel:nLastParcel), &
         IsOn_I(nFirstParcel:nLastParcel))
    do n = nFirstParcel, nLastParcel
       MuParcel_I(n) = -1 + 2*(n + 0.5)/nParcel
       RParcel_I(n) = radius(sRelease + Sigma*normal_quantile(Low &
            + (High - Low)*(mod(int(n, Int8_)*nBefore, int(nParcel, Int8_)) &
            + 0.5)/nParcel))
       WeightParcel_I(n) = anint((1 + Tilt*MuParcel_I(n)) &
            *tube(RParcel_I(n))/Quantum)
    end do
    IsOn_I = .true.
    SumWeight = sum(WeightParcel_I)
    call MPI_allreduce(MPI_IN_PLACE, SumWeight, 1, MPI_REAL, MPI_SUM, &
         iComm, iError)
    do iLevel = 0, nLevel
       if(iLevel > 0)then
          do n = nFirstParcel, nLastParcel
             if(.not.IsOn_I(n)) CYCLE
             call advance_parcel(RParcel_I(n), MuParcel_I(n))
             IsOn_I(n) = RParcel_I(n) > RFace_I(0) .and. &
                  RParcel_I(n) < RFace_I(nS)
          end do
       end if
       Sum_C = 0.0
       do n = nFirstParcel, nLastParcel
          if(.not.IsOn_I(n)) CYCLE
          k = min(nS, max(1, int((arc(RParcel_I(n)) - SMin)/DeltaS) + 1))
          j = min(nMu, int((MuParcel_I(n) + 1)/DeltaMu) + 1)
          Sum_C(k,j) = Sum_C(k,j) + WeightParcel_I(n)
       end do
       call MPI_allreduce(MPI_IN_PLACE, Sum_C, nS*nMu, MPI_REAL, MPI_SUM, &
            iComm, iError)
       if(iLevel > 0)then
          do iNode = 1, nNode
             Frac = Length_I(iNode)/DeltaLength - (iLevel - 1)
             if(Frac <= 0.0 .or. Frac > 1.0) CYCLE
             iP = iPNode_I(iNode); iTime = iTimeNode_I(iNode)
             ExactFocus_CIII(:,:,iTime,iP) = ExactFocus_CIII(:,:,iTime,iP) &
                  + WeightNode_I(iNode)*((1 - Frac)*SumOld_C + Frac*Sum_C)
          end do
       end if
       SumOld_C = Sum_C
    end do
    ! Divide by the cell volumes, and scale to 2*sum(int(ds/B)*Pulse), the
    ! particles of the initial f per unit S*d(p**3/3)*ds
    do k = 1, nS
       ExactFocus_CIII(k,:,:,:) = ExactFocus_CIII(k,:,:,:) &
            *(2*sum(RelVolume_I(1:nS)*Pulse_I)/SumWeight) &
            /(DeltaMu*RelVolume_I(k))
    end do
    CpuTime = MPI_wtime() - CpuTime
    if(iProc == 0) write(*,'(a,i0,a,i0,a,f6.1,a)') ' exact f: ', nParcel, &
         ' parcels, ', nLevel, ' steps in v*t,', CpuTime, ' s'

  end subroutine set_exact_focusing
  !============================================================================
  subroutine advance_parcel(r, Mu)

    ! One step DeltaLength in the path length l of a parcel at r with the
    ! pitch-angle cosine Mu, by the classical Runge-Kutta method, for
    !   dr/dl = mu*cos(psi),
    !   dmu/dl = (1 - mu**2)/(2*L)
    !          = (1 - mu**2)*cos(psi)*(1 + cos(psi)**2)/(2*r)
    ! (from ds/dl = mu, ds = sec(psi)*dr); Mu stays in [-1, 1]

    real, intent(inout):: r, Mu

    ! dr/dl and dmu/dl at the four stages
    real:: DrDl_I(4), DMuDl_I(4)
    !--------------------------------------------------------------------------
    call get_rates(r, Mu, DrDl_I(1), DMuDl_I(1))
    call get_rates(r + 0.5*DeltaLength*DrDl_I(1), &
         Mu + 0.5*DeltaLength*DMuDl_I(1), DrDl_I(2), DMuDl_I(2))
    call get_rates(r + 0.5*DeltaLength*DrDl_I(2), &
         Mu + 0.5*DeltaLength*DMuDl_I(2), DrDl_I(3), DMuDl_I(3))
    call get_rates(r + DeltaLength*DrDl_I(3), Mu + DeltaLength*DMuDl_I(3), &
         DrDl_I(4), DMuDl_I(4))
    r = r + DeltaLength*(DrDl_I(1) + 2*DrDl_I(2) + 2*DrDl_I(3) &
         + DrDl_I(4))/6
    Mu = max(-1.0, min(1.0, Mu + DeltaLength*(DMuDl_I(1) + 2*DMuDl_I(2) &
         + 2*DMuDl_I(3) + DMuDl_I(4))/6))

  end subroutine advance_parcel
  !============================================================================
  subroutine get_rates(r, Mu, DrDl, DMuDl)

    ! dr/dl and dmu/dl of a parcel at r with the pitch-angle cosine Mu (see
    ! advance_parcel)

    real, intent(in):: r, Mu
    real, intent(out):: DrDl, DMuDl

    real:: CosPsi
    !--------------------------------------------------------------------------
    CosPsi = 1/secant(r)
    DrDl = Mu*CosPsi
    DMuDl = 0.5*(1 - Mu**2)*CosPsi*(1 + CosPsi**2)/r

  end subroutine get_rates
  !============================================================================
  subroutine init_sums

    ! Allocates the sums and the distributions for the grids of
    ! set_grid_mu_s and sets the sums and min f to 0
    !--------------------------------------------------------------------------
    if(allocated(SumS_VII)) deallocate(SumS_VII, SumMu_VII, Band_VI, &
         DistS_VI, DistMu_VI)
    allocate(SumS_VII(2,nS,nP), SumMu_VII(2,nMu,nP), Band_VI(2,nS), &
         DistS_VI(2,nS), DistMu_VI(2,nMu))
    Sum_VI = 0.0; SumS_VII = 0.0; SumMu_VII = 0.0; Band_VI = 0.0
    DistrMin = 0.0

  end subroutine init_sums
  !============================================================================
  subroutine add_sums(iP, Distr_G, Exact_C)

    ! Sums of the momentum cell iP with the cell volumes
    ! V = d(p**3/3)*dmu*int(ds/B): V*f at t = 0 (Exact_C absent); else
    ! V*f, V*fExact, V*|f - fExact| and V*|fExact|, V*f and V*fExact summed
    ! over mu and over s, and f and exact f of the 10 MeV pulse in the last
    ! cell in mu. Each sum is d(p**3/3)*dmu*ds times a sum of f (or exact
    ! f) times int(ds/B)/ds, which is 1 in the uniform tube.

    integer, intent(in):: iP
    real, intent(in):: Distr_G(-1:nS+2,-1:nMu+2)
    real, optional, intent(in):: Exact_C(nS,nMu)

    real:: Volume
    ! f and exact f times int(ds/B)/ds
    real:: VDistr_C(nS,nMu), VExact_C(nS,nMu)
    integer:: j
    !--------------------------------------------------------------------------
    Volume = DeltaQ_I(iP)*DeltaMu*DeltaS
    do j = 1, nMu
       VDistr_C(:,j) = Distr_G(1:nS,j)*RelVolume_I(1:nS)
    end do
    if(.not.present(Exact_C))then
       Sum_VI(1,iP) = Volume*sum(VDistr_C)
       RETURN
    end if
    do j = 1, nMu
       VExact_C(:,j) = Exact_C(:,j)*RelVolume_I(1:nS)
    end do
    Sum_VI(2,iP) = Volume*sum(VDistr_C)
    Sum_VI(3,iP) = Volume*sum(VExact_C)
    Sum_VI(4,iP) = Volume*sum(abs(VDistr_C - VExact_C))
    Sum_VI(5,iP) = Volume*sum(abs(VExact_C))
    SumS_VII(1,:,iP) = Volume*sum(VDistr_C, DIM=2)
    SumS_VII(2,:,iP) = Volume*sum(VExact_C, DIM=2)
    SumMu_VII(1,:,iP) = Volume*sum(VDistr_C, DIM=1)
    SumMu_VII(2,:,iP) = Volume*sum(VExact_C, DIM=1)
    if(iP /= iBand) RETURN
    Band_VI(1,:) = Distr_G(1:nS,nMu)
    Band_VI(2,:) = Exact_C(:,nMu)

  end subroutine add_sums
  !============================================================================
  subroutine show_progress(iStep, nStep, Time)

    ! One line of diagnostics at Time (step iStep of nStep) from the sums of
    ! add_sums on all processors: N/N0 - 1 of f and of the exact f, min f
    ! since t = 0 (0 if larger) and L1. Processor 0 prints it, after a
    ! header at the first quarter of the run.

    integer, intent(in):: iStep, nStep
    real, intent(in):: Time

    ! The sums and min f of all processors
    real:: SumAll_VI(5,nP), DistrMinAll, Number0
    !--------------------------------------------------------------------------
    SumAll_VI = Sum_VI
    call MPI_allreduce(MPI_IN_PLACE, SumAll_VI, size(SumAll_VI), MPI_REAL, &
         MPI_SUM, iComm, iError)
    call MPI_allreduce(DistrMin, DistrMinAll, 1, MPI_REAL, MPI_MIN, iComm, &
         iError)
    if(iProc /= 0) RETURN
    Number0 = sum(SumAll_VI(1,:))
    if(4*(iStep - 1) < nStep) write(*,'(a)') &
         ' nMu nStep    t[h]    N/N0-1     exact     min f        L1'
    write(*,'(i4,i6,f8.4,2f10.6,es10.2,f10.5)') nMu, nStep, Time, &
         sum(SumAll_VI(2,:))/Number0 - 1, sum(SumAll_VI(3,:))/Number0 - 1, &
         DistrMinAll, sum(SumAll_VI(4,:))/sum(SumAll_VI(5,:))

  end subroutine show_progress
  !============================================================================
  subroutine reduce_sums

    ! Adds the sums of all processors (each element is nonzero on one
    ! processor at most) and takes the smallest min f
    !--------------------------------------------------------------------------
    call MPI_allreduce(MPI_IN_PLACE, Sum_VI, size(Sum_VI), MPI_REAL, &
         MPI_SUM, iComm, iError)
    call MPI_allreduce(MPI_IN_PLACE, SumS_VII, size(SumS_VII), MPI_REAL, &
         MPI_SUM, iComm, iError)
    call MPI_allreduce(MPI_IN_PLACE, SumMu_VII, size(SumMu_VII), &
         MPI_REAL, MPI_SUM, iComm, iError)
    call MPI_allreduce(MPI_IN_PLACE, Band_VI, size(Band_VI), MPI_REAL, &
         MPI_SUM, iComm, iError)
    call MPI_allreduce(MPI_IN_PLACE, DistrMin, 1, MPI_REAL, MPI_MIN, &
         iComm, iError)

  end subroutine reduce_sums
  !============================================================================
  subroutine get_results(Dt, CpuTime, Result_V)

    ! Result_V (see nResult) of a run with the step Dt and the wall time
    ! CpuTime, from the sums of all momentum cells added in a fixed order,
    ! and the distributions in s and in mu (dN/N0 per cell):
    ! - N/N0 - 1: minus the part of the protons that has left the grid;
    ! - L1 = sum(V*|f - fExact|)/sum(V*|fExact|) over all (p, mu, s) cells;
    ! - L1_s and L1_mu: the same for the distributions in s and in mu, the
    !   sums of V*f over the two other coordinates divided by N0;
    ! - A1 = 3*<mu> (cell centers) and the mean kinetic energy <E>/<E0>;
    ! - the root-mean-square width in s of the 10 MeV pulse in the last
    !   cell in mu, and the part of the protons on the grid below s0
    !   (cell centers below s0);
    ! - min f, the largest Courant number mu*v*Dt/ds (with focusing, the
    !   larger of it and (1 - mu**2)*v*Dt/(2*L*dmu), from the increments of
    !   the Hamiltonian function, mu = 0) and the wall time.

    real, intent(in):: Dt, CpuTime
    real, intent(out):: Result_V(nResult)

    real:: Number0, Energy0
    !--------------------------------------------------------------------------
    Number0 = sum(Sum_VI(1,:))
    DistS_VI = sum(SumS_VII, DIM=3)/Number0
    DistMu_VI = sum(SumMu_VII, DIM=3)/Number0
    Energy0 = sum(Energy_I*Sum_VI(1,:))/Number0
    Result_V(1:2) = [sum(Sum_VI(2,:)), sum(Sum_VI(3,:))]/Number0 - 1
    Result_V(3) = sum(Sum_VI(4,:))/sum(Sum_VI(5,:))
    Result_V(4) = sum(abs(DistS_VI(1,:) - DistS_VI(2,:))) &
         /sum(DistS_VI(2,:))
    Result_V(5) = sum(abs(DistMu_VI(1,:) - DistMu_VI(2,:))) &
         /sum(DistMu_VI(2,:))
    Result_V(6:7) = 3*matmul(DistMu_VI, MuCell_I)/sum(DistMu_VI, DIM=2)
    Result_V(8:9) = matmul(Sum_VI(2:3,:), Energy_I) &
         /sum(Sum_VI(2:3,:), DIM=2)/Energy0
    Result_V(10:11) = [rms_width(Band_VI(1,:)), rms_width(Band_VI(2,:))]
    Result_V(12:13) = sum(DistS_VI(:,1:nBelow), DIM=2) &
         /sum(DistS_VI, DIM=2)
    Result_V(14) = DistrMin
    Result_V(15) = MuCell_I(nMu)*Speed_I(iPMax)*Dt/DeltaS
    if(UseFocusing) Result_V(15) = max(Result_V(15), &
         0.5*Speed_I(iPMax)*Dt/DeltaMu*maxval((Tube_I(1:nS) &
         - Tube_I(0:nS-1))/(DeltaS*RelVolume_I(1:nS))))
    Result_V(16) = CpuTime

  end subroutine get_results
  !============================================================================
  subroutine save_files(NameFile, nStep, IsRefIn)

    ! The files of a run with nStep steps, NameFile = <NameTest>_<nStep>:
    !   NameFile.out     s, dN/(N0*ds) (f and exact f), and f and exact f
    !                    of the 10 MeV pulse in the last cell in mu
    !   NameFile_mu.out  mu, dN/(N0*dmu) (f and exact f)
    ! The step counts of the fast runs (125, 500 and 2000; focusing 500 and
    ! 2000) differ from those of the full runs (1000, 4000 and 16000;
    ! focusing 4000 and 16000), so their files do not overwrite each other.

    character(len=*), intent(in):: NameFile
    integer, intent(in):: nStep

    ! With IsRefIn the second profile is the fine run, not exact f.
    logical, optional, intent(in):: IsRefIn
    character(len=12):: NameRef
    character(len=7):: Label
    ! Plot data in s and in mu
    real:: PlotS_VI(4,nS), PlotMu_VI(2,nMu)
    !--------------------------------------------------------------------------
    NameRef = 'exact f'; Label = 'Exact'
    if(present(IsRefIn))then
       if(IsRefIn)then
          NameRef = merge('0.225 s run', '1.125 s run', UseFocusing)
          Label = 'Ref'
       end if
    end if
    PlotS_VI(1:2,:) = DistS_VI/DeltaS
    PlotS_VI(3:4,:) = Band_VI
    PlotMu_VI = DistMu_VI/DeltaMu
    call save_plot_file(NameFile=NameFile//'.out', TypeFileIn='ascii', &
         TimeIn=tFinal, nStepIn=nStep, StringHeaderIn=NameFile// &
         ': dN/(N0*ds) (f, '//trim(NameRef)//'), f of 10 MeV in the'// &
         ' last mu cell (f, '//trim(NameRef)//'); s in au, t in h', &
         NameVarIn='s G G'//trim(Label)//' fBand fBand'//trim(Label)// &
         ' EBand', &
         ParamIn_I=[Energy_I(iBand)], Coord1In_I=SCell_I, &
         VarIn_VI=PlotS_VI)
    call save_plot_file(NameFile=NameFile//'_mu.out', TypeFileIn='ascii', &
         TimeIn=tFinal, nStepIn=nStep, StringHeaderIn=NameFile// &
         ': dN/(N0*dmu) (f, '//trim(NameRef)//'); t in h', &
         NameVarIn='mu G G'//trim(Label), Coord1In_I=MuCell_I, &
         VarIn_VI=PlotMu_VI)

  end subroutine save_files
  !============================================================================
  subroutine print_tables(nStep_I, Result_VI, RefL1Run_I, RefL1sRun_I)

    ! Processor 0: four tables with one row per run (nStep_I steps):
    ! wall time, step, Courant number, N/N0 - 1 and min f; L1 and L1_s
    ! with their reference values RefL1Run_I and RefL1sRun_I, and L1_mu;
    ! A1 and <E>/<E0>; the width of the 10 MeV pulse and the part below s0

    integer, intent(in):: nStep_I(:)
    real, intent(in):: Result_VI(:,:), RefL1Run_I(:), RefL1sRun_I(:)

    integer:: iRun
    !--------------------------------------------------------------------------
    if(iProc /= 0) RETURN
    write(*,'(a)') ' nMu nStep wall[s]  dt[s] max C    N/N0-1     exact'// &
         '     min f'
    do iRun = 1, size(nStep_I)
       write(*,'(i4,i6,f8.1,f7.3,f6.3,2f10.6,es10.2)') nMu, &
            nStep_I(iRun), Result_VI(16,iRun), 3600*tFinal/nStep_I(iRun), &
            Result_VI(15,iRun), Result_VI(1:2,iRun), Result_VI(14,iRun)
    end do
    write(*,'(a)') ' nMu nStep       L1   ref L1      L1_s  ref L1_s'// &
         '     L1_mu'
    do iRun = 1, size(nStep_I)
       write(*,'(i4,i6,2f9.5,3es10.3)') nMu, nStep_I(iRun), &
            Result_VI(3,iRun), RefL1Run_I(iRun), Result_VI(4,iRun), &
            RefL1sRun_I(iRun), Result_VI(5,iRun)
    end do
    write(*,'(a)') ' nMu nStep        A1     exact  <E>/<E0>     exact'
    do iRun = 1, size(nStep_I)
       write(*,'(i4,i6,4f10.6)') nMu, nStep_I(iRun), Result_VI(6:9,iRun)
    end do
    write(*,'(a)') ' nMu nStep  width[au]     exact  below s0     exact'
    do iRun = 1, size(nStep_I)
       write(*,'(i4,i6,f11.5,f10.5,2f10.5)') nMu, nStep_I(iRun), &
            Result_VI(10:13,iRun)
    end do
    if(UseFocusing)then
       write(*,'(a)') ' exact f: f0 along the characteristics, cell'// &
            ' averages; max C: in s or in mu;'
       write(*,'(a)') ' width: rms width in s of 10 MeV f in the last mu'// &
            ' cell; below s0: part of the'
       write(*,'(a)') ' protons on the grid'
    else
       write(*,'(a)') ' exact f: f0 at s - mu*v*t averaged over each'// &
            ' cell; width: rms width in s'
       write(*,'(a)') ' of 10 MeV f in the last mu cell; below s0: part'// &
            ' of the protons on the grid'
    end if

  end subroutine print_tables
  !============================================================================
  subroutine print_effect(nStep, ResultOn_V, ResultOff_V, RefL1Off, &
       RefL1sOff)

    ! Processor 0: the effect of focusing, from the runs with nStep steps
    ! with focusing (ResultOn_V) and without (ResultOff_V, the uniform
    ! tube): N/N0 - 1, A1 and the part below s0 (f and exact f), then L1
    ! and L1_s of the run without focusing with their reference values
    ! RefL1Off and RefL1sOff (those of the streaming test)

    integer, intent(in):: nStep
    real, intent(in):: ResultOn_V(nResult), ResultOff_V(nResult), &
         RefL1Off, RefL1sOff
    !--------------------------------------------------------------------------
    if(iProc /= 0) RETURN
    write(*,'(a,i0,a,i0,a)') ' effect of focusing (', nMu, ' cells in mu, ', &
         nStep, ' steps), f and exact f:'
    write(*,'(a)') ' focusing    N/N0-1     exact        A1     exact'// &
         '  below s0     exact'
    write(*,'(a,4f10.6,2f10.5)') '       on', ResultOn_V(1:2), &
         ResultOn_V(6:7), ResultOn_V(12:13)
    write(*,'(a,4f10.6,2f10.5)') '      off', ResultOff_V(1:2), &
         ResultOff_V(6:7), ResultOff_V(12:13)
    write(*,'(a,f8.5,a,f8.5,a,es10.3,a,es10.3,a)') ' off: L1', &
         ResultOff_V(3), ' (ref', RefL1Off, '), L1_s', ResultOff_V(4), &
         ' (ref', RefL1sOff, ')'

  end subroutine print_effect
  !============================================================================
  subroutine check_runs(NameTest, Result_VI, RefL1Run_I, RefL1sRun_I, &
       nFocusIn)

    ! PASS (every run): min f >= 0, N/N0 close to NExact/N0, and L1 and
    ! L1_s within the relative tolerances TolL1 and TolL1s of the reference
    ! values RefL1Run_I and RefL1sRun_I. N/N0: |N/N0 - NExact/N0| <=
    ! TolOutflow*|NExact/N0 - 1| for the first nFocusIn runs (with
    ! focusing, see set_size), <= TolNumber for the others. Processor 0
    ! prints the tolerances and NameTest: PASS or FAIL.

    character(len=*), intent(in):: NameTest
    real, intent(in):: Result_VI(:,:), RefL1Run_I(:), RefL1sRun_I(:)
    integer, optional, intent(in):: nFocusIn

    ! The tolerance of |N/N0 - NExact/N0| of each run
    real:: TolNumber_I(size(Result_VI, 2))
    ! The tolerance of the run with focusing switched off, as text
    character(len=18):: NameOff
    integer:: nFocus
    logical:: IsPass
    !--------------------------------------------------------------------------
    if(iProc /= 0) RETURN
    nFocus = 0
    if(present(nFocusIn)) nFocus = nFocusIn
    TolNumber_I = TolNumber
    TolNumber_I(1:nFocus) = TolOutflow*abs(Result_VI(2,1:nFocus))
    IsPass = all(Result_VI(14,:) >= 0.0) .and. &
         all(abs(Result_VI(1,:) - Result_VI(2,:)) <= TolNumber_I) .and. &
         all(abs(Result_VI(3,:)/RefL1Run_I - 1) <= TolL1) .and. &
         all(abs(Result_VI(4,:)/RefL1sRun_I - 1) <= TolL1s)
    NameOff = ''
    if(nFocus == 0)then
       write(*,'(a,es8.1,a)') ' tolerances: min f >= 0, |N/N0 - exact| <=', &
            TolNumber, ','
    else
       write(*,'(a,f5.2,a,es8.1,a)') ' tolerances: min f >= 0,'// &
            ' |N/N0 - exact| <=', TolOutflow, '*|exact| =', &
            TolNumber_I(1), ','
       if(nFocus < size(Result_VI, 2)) &
            write(NameOff,'(a,es8.1,a)') ' off run:', TolNumber, ','
    end if
    write(*,'(a,2(a,f5.2))') trim(NameOff), ' |L1/ref L1 - 1| <=', TolL1, &
         ', |L1_s/ref L1_s - 1| <=', TolL1s
    if(IsPass)then
       write(*,'(a)') NameTest//': PASS'
    else
       write(*,'(a)') NameTest//': FAIL'
    end if

  end subroutine check_runs
  !============================================================================
  subroutine set_scatter_line(Lambda0)

    ! M-FLAMPA for the scattering test, as in a run, on this processor:
    ! - the units and the momentum grid (init of SP_ModUnit and of
    !   SP_ModDistribution, first call only). Cell iP of M-FLAMPA has its
    !   center at p_inj*exp(iP*dLogP) and its faces half a cell from it,
    !   so EnergyInjIo and EnergyMaxIo, the kinetic energies (keV) of
    !   p_inj = PMin*exp(-dLogP/2) and of PMax*exp(-dLogP/2), with
    !   dLogP = log(PMax/PMin)/nP, give the cells of set_momentum_grid
    !   (checked to 1e-4 in ln p: the constants of ModConst differ);
    ! - the mean free path: #USEFIXEDMFPUPSTREAM with Lambda0 in au,
    !   read by read_param of SP_ModDiffusion from a file that is written
    !   here and deleted after reading (first call only);
    ! - one field line with nX = iSLast - iSFirst + 2 nodes: first a node
    !   at r = rNodeShock = 0.01 au, the shock of set_diffusion_coef, then
    !   the cells iSFirst to iSLast, with r at the cell centers. Beyond
    !   1.1*r of the shock, i.e. at all cells, the coefficient of
    !   #USEFIXEDMFPUPSTREAM replaces that of the turbulence (sokolov2004,
    !   which needs waves > 0: 1 J/m**3 here). Distribution_CB holds f at
    !   these nodes (f = 0 at the first node);
    ! - set_diffusion_coef (CoefLambdaMuMu_II = lambda_mumu), then the
    !   rates of D_mumu of the cells, RateScat_II as in
    !   scatter_distribution_c, and RateReport_II as in the report: the
    !   average of v*(p*c/1 GeV)**(-1/3) over the cell in p (weight
    !   p**2*dp, nGaussP0 nodes, as Speed_I) times 27/(14*lambda0*r).
    ! The floor of D_mumu acts on the faces with v*|mu| < 10*V_A: the test
    ! stops if that would include a face other than mu = 0.

    use ModConst, ONLY: cAu, cMu, cAtomicMass, cProtonMass, cLightSpeed
    use ModIoUnit, ONLY: UnitTmp_
    use ModReadParam, ONLY: read_file, read_init, read_line, &
         read_command, n_line_read, lStringLine, read_echo_set
    use ModUtilities, ONLY: open_file, close_file, CON_stop
    use SP_ModSize, ONLY: nVertexMax
    use SP_ModGrid, ONLY: nLine, MhData_VIB, State_VIB, LagrID_, nMhData, &
         nVar, R_, Wave1_, Wave2_
    use SP_ModUnit, ONLY: init_unit => init, Io2Si_V, UnitX_
    use SP_ModDistribution, ONLY: init_dist => init, EnergyInjIo, &
         EnergyMaxIo, MomentumInjSi, Distribution_CB, SpeedSi_G, Momentum_G
    use SP_ModDiffusion, ONLY: read_param_diffusion => read_param, &
         set_diffusion_coef, CoefLambdaMuMu_II

    real, intent(in):: Lambda0
    character(len=*), parameter:: NameParamFile = 'test_scatter_PARAM.in'
    character(len=*), parameter:: StringTab = char(9)//char(9)//char(9)
    character(len=lStringLine):: NameCommand
    ! B at the nodes (T) and r (au) at the cells
    real, allocatable:: BSi_I(:), RCell_I(:)
    ! Gauss-Legendre nodes and weights on [-1,1]
    real:: x_I(nGaussP0), w_I(nGaussP0)
    real:: dLogP, LnP, p, Weight, RateReport, AlfvenSpeed
    integer:: nX, iP, k, l
    character(len=*), parameter:: NameSub = 'set_scatter_line'
    !--------------------------------------------------------------------------
    if(.not.IsScatterInit)then
       call init_unit
       if(allocated(Distribution_CB)) call CON_stop(NameSub// &
            ': the momentum grid of M-FLAMPA is set already;'// &
            ' run the scattering test alone')
       dLogP = log(PMax/PMin)/nP
       EnergyInjIo = 1000*kinetic(PMin*exp(-0.5*dLogP))
       EnergyMaxIo = 1000*kinetic(PMax*exp(-0.5*dLogP))
       ! The grids of M-FLAMPA, with no lines
       nLine = 0
       call init_dist
       if(iProc == 0)then
          call open_file(File=NameParamFile, NameCaller=NameSub)
          write(UnitTmp_,'(a)') '#USEFIXEDMFPUPSTREAM'
          write(UnitTmp_,'(a)') 'T'//StringTab// &
               'UseFixedMeanFreePathUpstream'
          write(UnitTmp_,'(es22.15,a)') Lambda0, &
               StringTab//'MeanFreePath0InAu'
          call close_file(NameCaller=NameSub)
       end if
       ! Quiet, as in set_param_line of ModTestDperp
       call read_file(NameParamFile, iComm, IsVerbose=.false.)
       call read_echo_set(.false.)
       if(iProc == 0)then
          call open_file(File=NameParamFile, Status='old', &
               NameCaller=NameSub)
          call close_file(Status='delete', NameCaller=NameSub)
       end if
       call read_init(nLineIn=n_line_read())
       do
          if(.not.read_line()) EXIT
          if(.not.read_command(NameCommand)) CYCLE
          select case(NameCommand)
          case('#USEFIXEDMFPUPSTREAM')
             call read_param_diffusion(NameCommand)
          case default
             call CON_stop(NameSub//': unknown command '//NameCommand)
          end select
       end do
       IsScatterInit = .true.
    end if
    do iP = 1, nP
       LnP = log(MomentumInjSi*Momentum_G(iP) &
            /(cProtonMass*cLightSpeed*p10))
       if(abs(LnP - 0.5*(LnPFace_I(iP-1) + LnPFace_I(iP))) > 1e-4) &
            call CON_stop(NameSub// &
            ': the cells in p differ from set_momentum_grid')
    end do
    AlfvenSpeed = BPlasmaSi/sqrt(cMu*nPlasmaSi*cAtomicMass)
    if(minval(SpeedSi_G(1:nP))*DeltaMu < 10*AlfvenSpeed) &
         call CON_stop(NameSub//': the floor of D_mumu would act beyond'// &
         ' mu = 0 (V_A too large)')
    nX = iSLast - iSFirst + 2
    if(nX > nVertexMax) call CON_stop(NameSub//': nVertexMax < nS + 1')
    allocate(MhData_VIB(LagrID_:nMhData,nX,1), &
         State_VIB(nMhData+1:nVar,nX,1), BSi_I(nX), RCell_I(nX-1))
    MhData_VIB = 0.0; State_VIB = 0.0
    MhData_VIB(Wave1_:Wave2_,:,1) = 1.0
    State_VIB(R_,1,1) = rNodeShock*cAu/Io2Si_V(UnitX_)
    do k = 2, nX
       RCell_I(k-1) = radius(SCell_I(iSFirst+k-2))
       State_VIB(R_,k,1) = RCell_I(k-1)*cAu/Io2Si_V(UnitX_)
    end do
    BSi_I = BPlasmaSi
    call set_diffusion_coef(1, nX, 1, BSi_I)
    if(allocated(RateScat_II)) deallocate(RateScat_II, RateReport_II)
    allocate(RateScat_II(nX-1,nP), RateReport_II(nX-1,nP))
    call gauss_legendre(nGaussP0, x_I, w_I)
    do iP = 1, nP
       RateScat_II(:,iP) = SpeedSi_G(iP) &
            /(CoefLambdaMuMu_II(2:nX,iP)*Momentum_G(iP))
       ! The report: speed in au/h, lambda0 in au, r in au, rate in 1/s
       RateReport = 0.0
       do l = 1, nGaussP0
          LnP = 0.5*(LnPFace_I(iP-1) + LnPFace_I(iP) &
               + (LnPFace_I(iP) - LnPFace_I(iP-1))*x_I(l))
          p = exp(LnP)
          Weight = 0.5*(LnPFace_I(iP) - LnPFace_I(iP-1))*w_I(l)*p**3 &
               /DeltaQ_I(iP)
          RateReport = RateReport &
               + Weight*speed(p)*(cRestMeV*p10*p/1000)**(-1.0/3)
       end do
       RateReport_II(:,iP) = RateReport*27/(14*Lambda0) &
            /(3600*RCell_I)
    end do
    deallocate(MhData_VIB, State_VIB, BSi_I, RCell_I)
    if(allocated(Distribution_CB)) deallocate(Distribution_CB)
    allocate(Distribution_CB(0:nP+1,nMu,nX,1))

  end subroutine set_scatter_line
  !============================================================================
  subroutine set_scatter_modes(nFine, MuFloor, Mode)

    ! Eigenmodes of the anisotropy g = f/fIso - 1 of a cell in (s, p),
    !
    !   dg/dtau = d/dmu(Phi*dg/dmu),  Phi = (1 - z**2)*z**(2/3),
    !   z = max(|mu|, MuFloor),
    !
    ! with no flux at mu = -1 and 1 (Phi = 0 there), on nFine uniform cells
    ! per cell of M-FLAMPA (nFine = 1: the cells of M-FLAMPA). Phi is even
    ! and g = Tilt*mu at tau = 0 is odd, so g stays odd: the modes are
    ! those of the half mu > 0 (n = nMu/2*nFine cells of width dmu =
    ! DeltaMu/nFine, faces mu_i = i*dmu) with g = 0 at mu = 0, i.e. with
    ! the cell beyond mu = 0 at -g_1. With Phi_i at the faces,
    !
    !   dg_i/dtau = -(T g)_i,
    !   (T g)_i = (Phi_i-1*(g_i - g_i-1) - Phi_i*(g_i+1 - g_i))/dmu**2,
    !
    ! where g_0 = -g_1 (the face mu = 0 counts twice in the first row) and
    ! Phi_n = 0. T is symmetric tridiagonal; with its eigenvalues Rate_k
    ! and orthonormal eigenvectors V_k (eigen_tridiag),
    !
    !   g(tau) = sum_k Coef_k*exp(-Rate_k*tau)*V_k,  Coef_k = V_k.g(0),
    !
    ! with g(0) = Tilt*mu at the cell centers (the cell averages). Mode
    ! gets Rate_I, Coef_I, the averages Avg_II of V_k over the cells of
    ! M-FLAMPA with mu > 0 (the cell averages of g there), and Moment_I =
    ! 2*sum(mu*Avg) over these cells (cell centers), the sum of mu*g over
    ! all cells (mu*g is even).

    integer, intent(in):: nFine
    real, intent(in):: MuFloor
    type(ModeType), intent(inout):: Mode

    ! Phi at the faces, the diagonal and off-diagonal of T, g(0) and the
    ! eigenvectors
    real, allocatable:: Phi_I(:), Diag_I(:), Off_I(:), Init_I(:), &
         Vector_II(:,:)
    real:: dMu
    integer:: n, nHalf, i, iMode
    !--------------------------------------------------------------------------
    nHalf = nMu/2
    n = nHalf*nFine
    dMu = DeltaMu/nFine
    if(allocated(Mode%Rate_I)) deallocate(Mode%Rate_I, Mode%Coef_I, &
         Mode%Avg_II, Mode%Moment_I)
    allocate(Mode%Rate_I(n), Mode%Coef_I(n), Mode%Avg_II(nHalf,n), &
         Mode%Moment_I(n))
    allocate(Phi_I(0:n), Diag_I(n), Off_I(n-1), Init_I(n), Vector_II(n,n))
    do i = 0, n - 1
       Phi_I(i) = phi_mu(i*dMu, MuFloor)
    end do
    Phi_I(n) = 0.0
    Diag_I(1) = (2*Phi_I(0) + Phi_I(1))/dMu**2
    do i = 2, n
       Diag_I(i) = (Phi_I(i-1) + Phi_I(i))/dMu**2
    end do
    Off_I = -Phi_I(1:n-1)/dMu**2
    call eigen_tridiag(n, Diag_I, Off_I, Mode%Rate_I, Vector_II)
    do i = 1, n
       Init_I(i) = Tilt*(i - 0.5)*dMu
    end do
    Mode%Coef_I = matmul(Init_I, Vector_II)
    do iMode = 1, n
       Mode%Avg_II(:,iMode) = &
            sum(reshape(Vector_II(:,iMode), [nFine, nHalf]), DIM=1)/nFine
    end do
    Mode%Moment_I = 2*matmul(MuCell_I(nHalf+1:nMu), Mode%Avg_II)
    deallocate(Phi_I, Diag_I, Off_I, Init_I, Vector_II)

  end subroutine set_scatter_modes
  !============================================================================
  subroutine get_aniso(Mode, Tau, Aniso_I)

    ! The cell averages of g in the cells of M-FLAMPA with mu > 0 at tau,
    ! from the modes Mode: the sum of Coef_k*exp(-Rate_k*tau)*Avg_k over
    ! the modes with Rate_k*tau <= ExpCutMode (the rates ascend)

    type(ModeType), intent(in):: Mode
    real, intent(in):: Tau
    real, intent(out):: Aniso_I(:)

    integer:: iMode
    !--------------------------------------------------------------------------
    Aniso_I = 0.0
    do iMode = 1, size(Mode%Rate_I)
       if(Mode%Rate_I(iMode)*Tau > ExpCutMode) EXIT
       Aniso_I = Aniso_I + Mode%Coef_I(iMode) &
            *exp(-Mode%Rate_I(iMode)*Tau)*Mode%Avg_II(:,iMode)
    end do

  end subroutine get_aniso
  !============================================================================
  real function moment_sum(Mode, Tau)

    ! The sum of mu*g over the cells of M-FLAMPA at tau (cell centers),
    ! from the moments of the modes Mode (see get_aniso)

    type(ModeType), intent(in):: Mode
    real, intent(in):: Tau

    integer:: iMode
    !--------------------------------------------------------------------------
    moment_sum = 0.0
    do iMode = 1, size(Mode%Rate_I)
       if(Mode%Rate_I(iMode)*Tau > ExpCutMode) EXIT
       moment_sum = moment_sum + Mode%Coef_I(iMode) &
            *exp(-Mode%Rate_I(iMode)*Tau)*Mode%Moment_I(iMode)
    end do

  end function moment_sum
  !============================================================================
  subroutine print_scatter_setup(NameTitle)

    ! Processor 0: the banner NameTitle and the setup of the scattering
    ! test, with the floor of D_mumu and the factor p_inj/p of the routine
    ! at the lowest, 10 MeV and highest cells with S > 0

    use SP_ModDistribution, ONLY: Momentum_G

    character(len=*), intent(in):: NameTitle
    !--------------------------------------------------------------------------
    if(iProc /= 0) RETURN
    write(*,'(/,4x,a,/,4x,a)') NameTitle, repeat('-', len(NameTitle))
    write(*,'(a)') ' scattering alone: Parker spiral, no streaming,'// &
         ' focusing or plasma terms;'
    write(*,'(a)') ' df/dt = d/dmu(D_mumu*df/dmu) by scatter_distribution'// &
         ' of M-FLAMPA, with'
    write(*,'(a)') ' D_mumu = v/(lambda_mumu*p/p_inj)*(1 - mu**2)*'// &
         '|mu|**(2/3) (set_diffusion_coef),'
    write(*,'(a)') ' lambda_mumu = (14/27)*0.5 au*(r/1 au)*(p*c/1 GeV)'// &
         '**(1/3), t = 0 to 1 h;'
    write(*,'(a)') ' exact f: eigenmodes in mu on 25 times finer cells;'// &
         ' s in au, p in p10 (10 MeV)'
    write(*,'(a)') ' f0 = S(p)*(1 + 0.6*mu)*exp(-(s - 0.1)**2/'// &
         '(2*0.02**2)),'
    write(*,'(a)') ' S = exp(1 - 1/(1 - z**2)), z = ln(p)/0.35;'// &
         ' 80 log cells in p (0.27 to 1.5),'
    write(*,'(1x,i0,a,i0,a)') nS, ' cells in s '//trim(NameRangeS)// &
         ', ', nMu, ' cells in mu; Dt = 1 h/nStep'
    write(*,'(a,f7.4,a,f6.4,a,f7.4,a)') ' floor of D_mumu: ', &
         phi_mu(0.0, DeltaMu), ' below |mu| = ', DeltaMu, &
         ' (report: ', phi_mu(0.0, MuFloorReport), ' below 0.05)'
    write(*,'(a,3(f6.3,a,f5.1,a))') ' p_inj/p:', 1/Momentum_G(iPMin), &
         ' (', Energy_I(iPMin), ' MeV),', 1/Momentum_G(iBand), ' (', &
         Energy_I(iBand), ' MeV),', 1/Momentum_G(iPMax), ' (', &
         Energy_I(iPMax), ' MeV)'

  end subroutine print_scatter_setup
  !============================================================================
  subroutine run_scatter(nStep, NameFile, Result_V)

    ! One run with nStep steps of Dt = tFinal/nStep: f0 as in
    ! set_initial_f (with cFloor) in Distribution_CB, then at each step
    ! scatter_distribution of SP_ModDiffusion (scatter_distribution_s, a
    ! global Dt; the plasma n and B at the nodes). It makes one implicit
    ! (backward Euler) step in each cell in (s, p): with d_j =
    ! D_mumu*Dt/dmu**2 on the face j between the cells j and j+1 in mu
    ! (d_0 = d_nMu = 0, no flux at mu = -1 and 1),
    !
    !   f_j - d_j*(f_j+1 - f_j) + d_j-1*(f_j - f_j-1) = f_j(old),
    !
    ! solved by the Thomas algorithm (tridiag of SP_ModDiffusion). The
    ! columns of the matrix add up to 1, so sum(f_j) stays (to round-off);
    ! it is an M-matrix, so f stays >= 0 for any Dt; the error is of first
    ! order in Dt. Every nStep/nSample steps (0.01 h) the sums and the
    ! series (add_scatter_sums), at t = 0 and every quarter of the run one
    ! line (show_scatter_progress), min f after every step. Result_V: see
    ! nResultScat. If iProc = 0, writes NameFile.out and NameFile_mu.out.

    use SP_ModDistribution, ONLY: Distribution_CB
    use SP_ModDiffusion, ONLY: scatter_distribution

    integer, intent(in):: nStep
    character(len=*), intent(in):: NameFile
    real, intent(out):: Result_V(nResultScat)

    ! Number density (m**-3) and B (T) at the nodes of the line
    real:: nSi_I(iSLast-iSFirst+2), BSi_I(iSLast-iSFirst+2)
    real:: DtSi, CpuTime
    integer:: nX, j, k, iStep, iSample
    !--------------------------------------------------------------------------
    nX = iSLast - iSFirst + 2
    nSi_I = nPlasmaSi; BSi_I = BPlasmaSi
    DtSi = 3600*tFinal/nStep
    if(.not.allocated(SumScat_VI)) allocate(SumScat_VI(9,nS), &
         SumScatMu_VII(2,nMu,nS), NumberS0_I(nS), &
         SeriesScat_VI(nSeriesScat,0:nSample), DistMuScat_VI(2,nMu))
    DistrMin = 0.0
    Distribution_CB = 0.0
    do k = 2, nX
       do j = 1, nMu
          Distribution_CB(1:nP,j,k,1) = Spectrum_I*(1 + Tilt*MuCell_I(j)) &
               *Pulse_I(iSFirst+k-2) + cFloor
       end do
    end do
    call MPI_barrier(iComm, iError)
    CpuTime = MPI_wtime()
    call add_scatter_sums(0)
    call show_scatter_progress(0, nStep)
    do iStep = 1, nStep
       call scatter_distribution(1, nX, nSi_I, BSi_I, DtSi)
       DistrMin = min(DistrMin, minval(Distribution_CB(1:nP,:,2:nX,1)))
       if(mod(iStep*nSample, nStep) /= 0) CYCLE
       iSample = (iStep*nSample)/nStep
       call add_scatter_sums(iSample)
       if(mod(4*iSample, nSample) == 0) &
            call show_scatter_progress(iSample, nStep)
    end do
    CpuTime = MPI_wtime() - CpuTime
    call get_scatter_results(CpuTime, Result_V)
    if(iProc == 0) call save_scatter_files(NameFile, nStep)

  end subroutine run_scatter
  !============================================================================
  subroutine add_scatter_sums(iSample)

    ! Sample iSample, at t = iSample*0.01 h. For each cell in s of this
    ! processor, the sums over p and mu with the volumes V =
    ! d(p**3/3)*dmu*int(ds/B) (as in add_sums) of V*f, V*mu*f, V*mu*fExact,
    ! V*mu*fSemi, V*mu*fReport, V*|f - fExact|, V*|fExact|, V*|f - fSemi|
    ! and V*|fSemi|, and per cell in mu of V*f and V*fExact (mu at the cell
    ! centers). fExact, fSemi and fReport are fIso + S*G*g with fIso = S*G
    ! + cFloor and g from the modes at tau = Rate*t of the cell (fReport
    ! only for the sum of mu*f, from the moments). All processors add
    ! these up per cell in s (each cell is on one processor), then over s
    ! in a fixed order: the series of the sample (see nSeriesScat), and at
    ! iSampleMu the distribution in mu.

    use SP_ModDistribution, ONLY: Distribution_CB

    integer, intent(in):: iSample

    ! f, exact f and fSemi of one cell in (s, p), and g in the cells with
    ! mu > 0
    real:: Distr_I(nMu), Exact_I(nMu), Semi_I(nMu), Aniso_I(nMu/2)
    ! The time (s), V, S*G and fIso of a cell, the sum of mu*fReport/V,
    ! and the number of protons at t = 0 and now
    real:: Time, Volume, Amplitude, DistrIso, SumMuReport, Number0, Number
    integer:: iS, k, iP, nHalf
    !--------------------------------------------------------------------------
    nHalf = nMu/2
    Time = 3600*tFinal*iSample/nSample
    SumScat_VI = 0.0; SumScatMu_VII = 0.0
    do iS = iSFirst, iSLast
       k = iS - iSFirst + 1
       do iP = 1, nP
          Volume = DeltaQ_I(iP)*DeltaMu*DeltaS*RelVolume_I(iS)
          Distr_I = Distribution_CB(iP,:,k+1,1)
          ! S*G, or 0 if S or G is below AnisoMin: then S*G + cFloor =
          ! cFloor, and the product could underflow in the tail of G
          Amplitude = 0.0
          if(min(Spectrum_I(iP), Pulse_I(iS)) > AnisoMin) &
               Amplitude = Spectrum_I(iP)*Pulse_I(iS)
          DistrIso = Amplitude + cFloor
          Exact_I = DistrIso; Semi_I = DistrIso; SumMuReport = 0.0
          if(Amplitude > AnisoMin)then
             call get_aniso(ModeExact, Time*RateScat_II(k,iP), Aniso_I)
             Exact_I(nHalf+1:nMu) = DistrIso + Amplitude*Aniso_I
             Exact_I(nHalf:1:-1) = DistrIso - Amplitude*Aniso_I
             call get_aniso(ModeSemi, Time*RateScat_II(k,iP), Aniso_I)
             Semi_I(nHalf+1:nMu) = DistrIso + Amplitude*Aniso_I
             Semi_I(nHalf:1:-1) = DistrIso - Amplitude*Aniso_I
             SumMuReport = Amplitude &
                  *moment_sum(ModeReport, Time*RateReport_II(k,iP))
          end if
          SumScat_VI(:,iS) = SumScat_VI(:,iS) + Volume*[sum(Distr_I), &
               sum(MuCell_I*Distr_I), sum(MuCell_I*Exact_I), &
               sum(MuCell_I*Semi_I), SumMuReport, &
               sum(abs(Distr_I - Exact_I)), sum(abs(Exact_I)), &
               sum(abs(Distr_I - Semi_I)), sum(abs(Semi_I))]
          SumScatMu_VII(1,:,iS) = SumScatMu_VII(1,:,iS) + Volume*Distr_I
          SumScatMu_VII(2,:,iS) = SumScatMu_VII(2,:,iS) + Volume*Exact_I
       end do
    end do
    call MPI_allreduce(MPI_IN_PLACE, SumScat_VI, size(SumScat_VI), &
         MPI_REAL, MPI_SUM, iComm, iError)
    call MPI_allreduce(MPI_IN_PLACE, SumScatMu_VII, size(SumScatMu_VII), &
         MPI_REAL, MPI_SUM, iComm, iError)
    call MPI_allreduce(MPI_IN_PLACE, DistrMin, 1, MPI_REAL, MPI_MIN, &
         iComm, iError)
    if(iSample == 0) NumberS0_I = SumScat_VI(1,:)
    Number0 = sum(NumberS0_I)
    Number = sum(SumScat_VI(1,:))
    SeriesScat_VI(1,iSample) = Number/Number0 - 1
    SeriesScat_VI(2,iSample) = 3*sum(SumScat_VI(2,:))/Number
    SeriesScat_VI(3,iSample) = 3*sum(SumScat_VI(3,:))/sum(SumScat_VI(7,:))
    SeriesScat_VI(4,iSample) = 3*sum(SumScat_VI(4,:))/sum(SumScat_VI(9,:))
    SeriesScat_VI(5,iSample) = 3*sum(SumScat_VI(5,:))/Number0
    SeriesScat_VI(6,iSample) = sum(SumScat_VI(6,:))/sum(SumScat_VI(7,:))
    SeriesScat_VI(7,iSample) = sum(SumScat_VI(8,:))/sum(SumScat_VI(9,:))
    SeriesScat_VI(8,iSample) = sum(abs(sum(SumScatMu_VII(1,:,:) &
         - SumScatMu_VII(2,:,:), DIM=2)))/sum(SumScatMu_VII(2,:,:))
    SeriesScat_VI(9,iSample) = sum(abs(SumScat_VI(1,:) - NumberS0_I)) &
         /Number0
    SeriesScat_VI(10,iSample) = DistrMin
    if(iSample == iSampleMu) &
         DistMuScat_VI = sum(SumScatMu_VII, DIM=3)/Number0

  end subroutine add_scatter_sums
  !============================================================================
  subroutine show_scatter_progress(iSample, nStep)

    ! Processor 0: one line of the series at the sample iSample of the run
    ! with nStep steps (after a header at t = 0): N/N0 - 1, A1 and exact
    ! A1, min f since t = 0 (0 if larger) and L1

    integer, intent(in):: iSample, nStep
    !--------------------------------------------------------------------------
    if(iProc /= 0) RETURN
    if(iSample == 0) write(*,'(a)') &
         ' nMu nStep    t[h]    N/N0-1        A1     exact     min f'// &
         '        L1'
    write(*,'(i4,i6,f8.4,es10.2,2f10.6,2es10.2)') nMu, nStep, &
         tFinal*iSample/nSample, SeriesScat_VI(1,iSample), &
         SeriesScat_VI(2:3,iSample), SeriesScat_VI(10,iSample), &
         SeriesScat_VI(6,iSample)

  end subroutine show_scatter_progress
  !============================================================================
  subroutine get_scatter_results(CpuTime, Result_V)

    ! Result_V (see nResultScat) of a run with the wall time CpuTime, from
    ! the series of its samples. A1 of fSemi minus A1 exact is the error of
    ! the cells in mu, and L1_t (f against fSemi) that of the time step.

    real, intent(in):: CpuTime
    real, intent(out):: Result_V(nResultScat)

    integer:: i
    !--------------------------------------------------------------------------
    Result_V(1) = maxval(abs(SeriesScat_VI(1,:)))
    Result_V(2) = DistrMin
    Result_V(3) = maxval(SeriesScat_VI(6,:))
    Result_V(4) = tFinal*(maxloc(SeriesScat_VI(6,:), DIM=1) - 1)/nSample
    Result_V(5) = maxval(SeriesScat_VI(8,:))
    Result_V(6) = maxval(SeriesScat_VI(9,:))
    Result_V(7) = maxval(SeriesScat_VI(7,:))
    Result_V(8) = maxval(abs(SeriesScat_VI(2,:) - SeriesScat_VI(3,:)))
    Result_V(9) = tFinal*(maxloc(abs(SeriesScat_VI(2,:) &
         - SeriesScat_VI(3,:)), DIM=1) - 1)/nSample
    do i = 1, 4
       Result_V(9+i) = cross_time(SeriesScat_VI(1+i,:))
    end do
    Result_V(14) = maxval(abs(SeriesScat_VI(4,:) - SeriesScat_VI(3,:)))
    Result_V(15) = CpuTime

  end subroutine get_scatter_results
  !============================================================================
  real function cross_time(A1_I)

    ! The time (h) when A1_I (samples 0 to nSample) first falls below
    ! A1Cross, log-linear between two samples (linear if A1 <= 0 at the
    ! second); -1 if it does not

    real, intent(in):: A1_I(0:)

    integer:: i
    !--------------------------------------------------------------------------
    cross_time = -1.0
    do i = 1, nSample
       if(A1_I(i) < A1Cross) EXIT
    end do
    if(i > nSample) RETURN
    if(A1_I(i) > 0.0)then
       cross_time = tFinal*(i - 1 + log(A1_I(i-1)/A1Cross) &
            /log(A1_I(i-1)/A1_I(i)))/nSample
    else
       cross_time = tFinal*(i - 1 + (A1_I(i-1) - A1Cross) &
            /(A1_I(i-1) - A1_I(i)))/nSample
    end if

  end function cross_time
  !============================================================================
  subroutine save_scatter_files(NameFile, nStep)

    ! The files of a scattering run with nStep steps:
    !   NameFile.out     t, A1 (f, exact f, fSemi, the report), N/N0 - 1,
    !                    L1 and L1_t at the samples (every 0.01 h)
    !   NameFile_mu.out  mu, dN/(N0*dmu) (f and exact f) at 0.05 h
    ! NameFile = test_FocusedScatterStep_<nStep> (fast size) or
    ! test_FocusedScatterStep_full_<nStep> (full size).

    character(len=*), intent(in):: NameFile
    integer, intent(in):: nStep

    ! The times of the samples and the series in the file
    real:: Time_I(0:nSample), Plot_VI(7,0:nSample)
    integer:: i
    !--------------------------------------------------------------------------
    do i = 0, nSample
       Time_I(i) = tFinal*i/nSample
    end do
    Plot_VI(1:4,:) = SeriesScat_VI(2:5,:)
    Plot_VI(5,:) = SeriesScat_VI(1,:)
    Plot_VI(6:7,:) = SeriesScat_VI(6:7,:)
    call save_plot_file(NameFile=NameFile//'.out', TypeFileIn='ascii', &
         TimeIn=tFinal, nStepIn=nStep, StringHeaderIn=NameFile// &
         ': A1 (f, exact f, f exact in time, report), N/N0 - 1, L1,'// &
         ' L1 of the time step; t in h', &
         NameVarIn='t A1 A1Exact A1Semi A1Report dN L1 L1t', &
         Coord1In_I=Time_I, VarIn_VI=Plot_VI)
    call save_plot_file(NameFile=NameFile//'_mu.out', TypeFileIn='ascii', &
         TimeIn=Time_I(iSampleMu), nStepIn=(nStep*iSampleMu)/nSample, &
         StringHeaderIn=NameFile//': dN/(N0*dmu) (f, exact f) at 0.05 h', &
         NameVarIn='mu G GExact', Coord1In_I=MuCell_I, &
         VarIn_VI=DistMuScat_VI/DeltaMu)

  end subroutine save_scatter_files
  !============================================================================
  subroutine print_scatter_tables(nStep_I, Result_VI, A1_II)

    ! Processor 0: the tables of the scattering runs (nStep_I steps, one
    ! row per run): wall time, step, max |N/N0 - 1| and min f; the largest
    ! L1 over the samples with its reference value and time, L1_mu, L1_s,
    ! L1_t and the ratio of L1_t to that of the next run; the largest
    ! |A1 - A1 exact| with its reference value and time, and the time when
    ! A1 falls below 0.01; then A1 (each run A1_II, fSemi, exact f and the
    ! report) at some of the samples

    integer, intent(in):: nStep_I(:)
    real, intent(in):: Result_VI(:,:), A1_II(0:,:)

    ! Samples in the table of A1
    integer, parameter:: iSample_I(13) = &
         [0, 1, 2, 5, 10, 15, 20, 30, 40, 50, 60, 80, 100]
    integer:: iRun, i
    real:: Ratio
    !--------------------------------------------------------------------------
    if(iProc /= 0) RETURN
    write(*,'(a)') ' nMu nStep wall[s]  dt[s] max|N/N0-1|     min f'
    do iRun = 1, size(nStep_I)
       write(*,'(i4,i6,f8.1,f7.3,es12.2,es10.2)') nMu, nStep_I(iRun), &
            Result_VI(15,iRun), 3600*tFinal/nStep_I(iRun), &
            Result_VI(1:2,iRun)
    end do
    write(*,'(a)') ' nMu nStep    max L1    ref L1 t[min]     L1_mu'// &
         '      L1_s      L1_t  ratio'
    do iRun = 1, size(nStep_I)
       Ratio = 0.0
       if(iRun < size(nStep_I)) Ratio = Result_VI(7,iRun) &
            /Result_VI(7,iRun+1)
       write(*,'(i4,i6,2es10.3,f7.2,3es10.2,f7.3)') nMu, nStep_I(iRun), &
            Result_VI(3,iRun), RefL1Scat_I(iRun), 60*Result_VI(4,iRun), &
            Result_VI(5:7,iRun), Ratio
    end do
    write(*,'(a)') ' nMu nStep max|A1-exact|   ref   t[min]'// &
         '  A1 < 0.01 after [min]'
    do iRun = 1, size(nStep_I)
       write(*,'(i4,i6,es11.3,es10.3,f7.2,f12.3)') nMu, nStep_I(iRun), &
            Result_VI(8,iRun), RefDA1Scat_I(iRun), 60*Result_VI(9,iRun), &
            60*Result_VI(10,iRun)
    end do
    write(*,'(a,3(f8.3,a))') ' A1 < 0.01 after [min]: exact', &
         60*Result_VI(11,1), ', fSemi', 60*Result_VI(12,1), ', report', &
         60*Result_VI(13,1)
    write(*,'(a,es10.3)') ' max |A1 of fSemi - exact A1| (the cells in'// &
         ' mu):', Result_VI(14,1)
    write(*,'(a)') ' t[min]  A1:  800 steps       1600       3200'// &
         '      fSemi      exact     report'
    do i = 1, size(iSample_I)
       write(*,'(f7.1,6es11.4)') 60*tFinal*iSample_I(i)/nSample, &
            A1_II(iSample_I(i),:), SeriesScat_VI(4,iSample_I(i)), &
            SeriesScat_VI(3,iSample_I(i)), SeriesScat_VI(5,iSample_I(i))
    end do
    write(*,'(a)') ' exact f: eigenmodes in mu (25 times finer cells);'// &
         ' fSemi: the same on the'
    write(*,'(a)') ' cells of M-FLAMPA (the scheme exact in time);'// &
         ' report: exact, with the D_mumu'
    write(*,'(a)') ' of the report (no factor p_inj/p, floor below'// &
         ' |mu| = 0.05); L1_t: f vs fSemi'

  end subroutine print_scatter_tables
  !============================================================================
  subroutine check_scatter(NameTest, Result_VI)

    ! PASS (every run): min f >= 0; |N/N0 - 1| and L1_s (the protons of
    ! each cell in s, which keep their number) to round-off, TolNumberScat;
    ! the largest L1 and |A1 - A1 exact| within the relative tolerance
    ! TolL1 of their reference values RefL1Scat_I and RefDA1Scat_I; and
    ! the error of the time step L1_t halving with Dt: the ratio of L1_t
    ! of two runs within TolRatioScat of 2. Processor 0 prints the
    ! tolerances and NameTest: PASS or FAIL.

    character(len=*), intent(in):: NameTest
    real, intent(in):: Result_VI(:,:)

    integer:: nRun
    logical:: IsPass
    !--------------------------------------------------------------------------
    if(iProc /= 0) RETURN
    nRun = size(Result_VI, 2)
    IsPass = all(Result_VI(2,:) >= 0.0) .and. &
         all(Result_VI(1,:) <= TolNumberScat) .and. &
         all(Result_VI(6,:) <= TolNumberScat) .and. &
         all(abs(Result_VI(3,:)/RefL1Scat_I - 1) <= TolL1) .and. &
         all(abs(Result_VI(8,:)/RefDA1Scat_I - 1) <= TolL1) .and. &
         all(abs(Result_VI(7,1:nRun-1)/Result_VI(7,2:nRun)/2 - 1) &
         <= TolRatioScat)
    write(*,'(a,es8.1,a)') ' tolerances: min f >= 0, |N/N0 - 1| and'// &
         ' L1_s <=', TolNumberScat, ','
    write(*,'(a,f5.2,a,f5.2)') ' |max L1/ref - 1| and |max dA1/ref - 1|'// &
         ' <=', TolL1, ', |ratio/2 - 1| <=', TolRatioScat
    if(IsPass)then
       write(*,'(a)') NameTest//': PASS'
    else
       write(*,'(a)') NameTest//': FAIL'
    end if

  end subroutine check_scatter
  !============================================================================
  subroutine eigen_tridiag(n, Diag_I, Off_I, Value_I, Vector_II)

    ! Eigenvalues Value_I (ascending) and orthonormal eigenvectors (the
    ! columns of Vector_II) of the real symmetric tridiagonal n x n matrix
    ! with the diagonal Diag_I and the off-diagonal Off_I (Off_I(i) in the
    ! rows i and i+1): the QL algorithm with implicit shifts. For each l,
    ! the block l:m that ends at the first negligible off-diagonal element
    ! is reduced by plane rotations (the shift is the eigenvalue of the
    ! leading 2 x 2 block closer to its first element) until e(l) is
    ! negligible; the rotations accumulate in Vector_II. Then a sort.

    use ModUtilities, ONLY: CON_stop

    integer, intent(in):: n
    real, intent(in):: Diag_I(n), Off_I(n-1)
    real, intent(out):: Value_I(n), Vector_II(n,n)

    ! The off-diagonal (e_I(n) = 0) and a column of Vector_II
    real:: e_I(n), Column_I(n)
    real:: g, r, s, c, p, f, b
    integer:: l, m, i, iIter
    logical:: IsSplit
    !--------------------------------------------------------------------------
    Value_I = Diag_I
    e_I(1:n-1) = Off_I; e_I(n) = 0.0
    Vector_II = 0.0
    do i = 1, n
       Vector_II(i,i) = 1.0
    end do
    do l = 1, n
       iIter = 0
       do
          do m = l, n - 1
             if(abs(e_I(m)) <= &
                  epsilon(1.0)*(abs(Value_I(m)) + abs(Value_I(m+1)))) EXIT
          end do
          if(m == l) EXIT
          iIter = iIter + 1
          if(iIter > 60) call CON_stop('eigen_tridiag: no convergence')
          g = (Value_I(l+1) - Value_I(l))/(2*e_I(l))
          r = hypot(g, 1.0)
          g = Value_I(m) - Value_I(l) + e_I(l)/(g + sign(r, g))
          s = 1.0; c = 1.0; p = 0.0
          IsSplit = .false.
          do i = m - 1, l, -1
             f = s*e_I(i)
             b = c*e_I(i)
             r = hypot(f, g)
             e_I(i+1) = r
             ! The block splits at i+1 if r (>= 0) vanishes
             IsSplit = r < tiny(r)
             if(IsSplit)then
                Value_I(i+1) = Value_I(i+1) - p
                e_I(m) = 0.0
                EXIT
             end if
             s = f/r
             c = g/r
             g = Value_I(i+1) - p
             r = (Value_I(i) - g)*s + 2*c*b
             p = s*r
             Value_I(i+1) = g + p
             g = c*r - b
             Column_I = Vector_II(:,i+1)
             Vector_II(:,i+1) = s*Vector_II(:,i) + c*Column_I
             Vector_II(:,i) = c*Vector_II(:,i) - s*Column_I
          end do
          if(IsSplit) CYCLE
          Value_I(l) = Value_I(l) - p
          e_I(l) = g
          e_I(m) = 0.0
       end do
    end do
    do l = 1, n - 1
       m = l - 1 + minloc(Value_I(l:n), DIM=1)
       if(m == l) CYCLE
       p = Value_I(l); Value_I(l) = Value_I(m); Value_I(m) = p
       Column_I = Vector_II(:,l)
       Vector_II(:,l) = Vector_II(:,m)
       Vector_II(:,m) = Column_I
    end do

  end subroutine eigen_tridiag
  !============================================================================
  real function phi_mu(Mu, MuFloor)

    ! The dependence of D_mumu on mu, (1 - z**2)*z**(2/3) with
    ! z = max(|Mu|, MuFloor), as FactorMu_F and LowerLimMu of
    ! scatter_distribution_c

    real, intent(in):: Mu, MuFloor

    real:: z
    !--------------------------------------------------------------------------
    z = max(abs(Mu), MuFloor)
    phi_mu = (1.0 - z**2)*z**(2.0/3.0)

  end function phi_mu
  !============================================================================
  real function rms_width(Distr_I)

    ! Root-mean-square width in s of the profile Distr_I (size nS)

    real, intent(in):: Distr_I(:)

    real:: sMean
    !--------------------------------------------------------------------------
    sMean = sum(Distr_I*SCell_I)/sum(Distr_I)
    rms_width = sqrt(sum(Distr_I*(SCell_I - sMean)**2)/sum(Distr_I))

  end function rms_width
  !============================================================================
  real function spectrum(p)

    ! S(p) = exp(1 - 1/(1 - z**2)), z = ln(p)/WidthLnP (0 for |z| >= 1)

    real, intent(in):: p

    real:: z2
    !--------------------------------------------------------------------------
    z2 = (log(p)/WidthLnP)**2
    spectrum = 0.0
    if(z2 < 1.0) spectrum = exp_cut(1/(1 - z2) - 1)

  end function spectrum
  !============================================================================
  elemental real function exp_cut(x)

    ! exp(-x), and 0 for x > ExpMax (no underflow)

    real, intent(in):: x
    !--------------------------------------------------------------------------
    exp_cut = 0.0
    if(x <= ExpMax) exp_cut = exp(-x)

  end function exp_cut
  !============================================================================
  real function speed(p)

    ! Proton speed (au/h) at the momentum p (units of p10)

    real, intent(in):: p
    !--------------------------------------------------------------------------
    speed = cLight*p*p10/sqrt(1 + (p*p10)**2)

  end function speed
  !============================================================================
  real function kinetic(p)

    ! Kinetic energy (MeV) of a proton at the momentum p (units of p10)

    real, intent(in):: p
    !--------------------------------------------------------------------------
    kinetic = cRestMeV*(p*p10)**2/(sqrt(1 + (p*p10)**2) + 1)

  end function kinetic
  !============================================================================
  real function radius(s)

    ! The heliocentric distance r (au) at the distance s (au) along the
    ! Parker spiral: Newton iterations for arc(r) = s from r = s, until the
    ! step is below 1e-15 au (arc(r) >= r and arc is convex, so r decreases
    ! monotonically to the root)

    real, intent(in):: s

    real:: Step
    integer:: iIter
    !--------------------------------------------------------------------------
    radius = s
    do iIter = 1, 100
       Step = (arc(radius) - s)/secant(radius)
       radius = radius - Step
       if(abs(Step) < 1e-15) EXIT
    end do

  end function radius
  !============================================================================
  real function arc(r)

    ! The distance (au) along the Parker spiral from the center of the Sun
    ! to the heliocentric distance r (au): (r*sec(psi) + rc*asinh(r/rc))/2

    real, intent(in):: r
    !--------------------------------------------------------------------------
    arc = 0.5*(r*secant(r) + RSpiral*asinh(r/RSpiral))

  end function arc
  !============================================================================
  real function secant(r)

    ! sec(psi) = B/B_r = sqrt(1 + (r/rc)**2) on the Parker spiral at r (au)

    real, intent(in):: r
    !--------------------------------------------------------------------------
    secant = sqrt(1 + (r/RSpiral)**2)

  end function secant
  !============================================================================
  real function tube(r)

    ! 1/B = r**2*cos(psi) on the Parker spiral at r (au), with B_r*r**2 = 1:
    ! the cross section of the flux tube per unit magnetic flux

    real, intent(in):: r
    !--------------------------------------------------------------------------
    tube = r**2/secant(r)

  end function tube
  !============================================================================
  real function normal_quantile(u)

    ! The x with Phi(x) = u (0 < u < 1) for the normal distribution
    ! function Phi(x) = erfc(-x/sqrt(2))/2: the rational approximation
    ! 26.2.23 of Abramowitz and Stegun (error below 4.5e-4), then three
    ! Newton steps

    real, intent(in):: u

    real:: t, x
    integer:: iIter
    !--------------------------------------------------------------------------
    t = sqrt(-2*log(min(u, 1 - u)))
    x = t - (2.515517 + 0.802853*t + 0.010328*t**2) &
         /(1 + 1.432788*t + 0.189269*t**2 + 0.001308*t**3)
    if(u < 0.5) x = -x
    do iIter = 1, 3
       x = x - (0.5*erfc(-x/sqrt(2.0)) - u)*sqrt(2*cPi)*exp(0.5*x**2)
    end do
    normal_quantile = x

  end function normal_quantile
  !============================================================================
  subroutine gauss_legendre(n, x_I, w_I)

    ! Nodes x_I (ascending) and weights w_I of the n-point Gauss-Legendre
    ! rule on [-1,1]: Newton iterations for the roots of P_n

    integer, intent(in):: n
    real, intent(out):: x_I(n), w_I(n)

    real:: z, zOld, p1, p2, p3, DpDz
    integer:: i, j, iIter
    !--------------------------------------------------------------------------
    do i = 1, (n + 1)/2
       z = cos(cPi*(i - 0.25)/(n + 0.5))
       do iIter = 1, 100
          ! P_n(z) by the recurrence j*P_j = (2j-1)*z*P_j-1 - (j-1)*P_j-2
          p1 = 1.0; p2 = 0.0
          do j = 1, n
             p3 = p2; p2 = p1
             p1 = ((2*j - 1)*z*p2 - (j - 1)*p3)/j
          end do
          DpDz = n*(z*p1 - p2)/(z**2 - 1)
          zOld = z
          z = zOld - p1/DpDz
          if(abs(z - zOld) <= 1e-15) EXIT
       end do
       x_I(i) = -z; x_I(n+1-i) = z
       w_I(i) = 2/((1 - z**2)*DpDz**2); w_I(n+1-i) = w_I(i)
    end do

  end subroutine gauss_legendre
  !============================================================================
end module ModTestTransport
!==============================================================================
program test_transport

  use ModTestDperp, ONLY: test_UniSphere3d, test_R2Sphere3d, &
       test_Line2Sphere3d
  use ModTestDrift, ONLY: test_DriftRotation3d, test_DriftUniform3d, &
       test_DriftRadial3d, test_DriftLine3d
  use ModTestAcceleration, ONLY: test_FocusedBetatron, test_FocusedFermi, &
       test_FocusedIsoCompression
  use ModTestTransport, ONLY: test_FocusedStreamingStep, &
       test_FocusedStreamingMu96, test_FocusedFocusingStep, &
       test_FocusedFocusingMu96, test_FocusedScatterStep, &
       test_FocusedStreamScatter, test_FocusedCooling, test_FocusedWind
  use ModUtilities, ONLY: CON_stop, lower_case
  use ModMpi
  use SP_ModProc, ONLY: iComm, iProc, nProc, iError

  implicit none

  character(len=40):: NameTest = ''
  !----------------------------------------------------------------------------
  ! MPI on 1 or more processors, as in SP_stand_alone
  call MPI_init(iError)
  iComm = MPI_COMM_WORLD
  call MPI_comm_rank(iComm, iProc, iError)
  call MPI_comm_size(iComm, nProc, iError)

  if(command_argument_count() > 0) call get_command_argument(1, NameTest)
  ! The test names are not case sensitive
  call lower_case(NameTest)
  select case(NameTest)
  case('')
     ! All tests of ModTestDperp, ModTestDrift and ModTestAcceleration
     call test_UniSphere3d
     call test_R2Sphere3d
     call test_Line2Sphere3d
     call test_DriftRotation3d
     call test_DriftUniform3d
     call test_DriftRadial3d
     call test_DriftLine3d
     call test_FocusedBetatron
     call test_FocusedFermi
     call test_FocusedIsoCompression
  case('dperp')
     ! All tests of ModTestDperp
     call test_UniSphere3d
     call test_R2Sphere3d
     call test_Line2Sphere3d
  case('unisphere3d')
     call test_UniSphere3d
  case('r2sphere3d')
     call test_R2Sphere3d
  case('line2sphere3d')
     call test_Line2Sphere3d
  case('drift')
     ! All tests of ModTestDrift
     call test_DriftRotation3d
     call test_DriftUniform3d
     call test_DriftRadial3d
     call test_DriftLine3d
  case('driftrotation', 'driftrotation3d')
     call test_DriftRotation3d
  case('driftuniform', 'driftuniform3d')
     call test_DriftUniform3d
  case('driftradial', 'driftradial3d')
     call test_DriftRadial3d
  case('driftline', 'driftline3d')
     call test_DriftLine3d
  case('focused_acce')
     ! All tests of ModTestAcceleration
     call test_FocusedBetatron
     call test_FocusedFermi
     call test_FocusedIsoCompression
  case('focused_betatron')
     call test_FocusedBetatron
  case('focused_fermi')
     call test_FocusedFermi
  case('focused_isocomp')
     call test_FocusedIsoCompression
  case('focused_stream')
     ! The streaming tests of ModTestTransport in the fast size (not in
     ! the run without a test name: about 10 to 20 s on 1 processor)
     call test_FocusedStreamingStep
     call test_FocusedStreamingMu96
  case('focused_stream_step')
     call test_FocusedStreamingStep
  case('focused_stream_mu96')
     call test_FocusedStreamingMu96
  case('focused_stream_full')
     ! The streaming tests in the full size (about 4 to 10 min on 4
     ! processors)
     call test_FocusedStreamingStep(IsFullIn=.true.)
     call test_FocusedStreamingMu96(IsFullIn=.true.)
  case('focused_focus')
     ! The focusing tests of ModTestTransport in the fast size (not in the
     ! run without a test name: about 15 to 30 s on 1 processor)
     call test_FocusedFocusingStep
     call test_FocusedFocusingMu96
  case('focused_focus_step')
     call test_FocusedFocusingStep
  case('focused_focus_mu96')
     call test_FocusedFocusingMu96
  case('focused_focus_full')
     ! The focusing tests in the full size (about 6 to 15 min on 4
     ! processors)
     call test_FocusedFocusingStep(IsFullIn=.true.)
     call test_FocusedFocusingMu96(IsFullIn=.true.)
  case('focused_stream_scatter')
     call test_FocusedStreamScatter
  case('focused_stream_scatter_full')
     call test_FocusedStreamScatter(IsFullIn=.true.)
  case('focused_stream_focus_scatter')
     call test_FocusedStreamScatter(UseFocusingIn=.true.)
  case('focused_stream_focus_scatter_full')
     call test_FocusedStreamScatter(IsFullIn=.true., UseFocusingIn=.true.)
  case('focused_stream_focus_scatter_cool')
     call test_FocusedWind
  case('focused_stream_focus_scatter_cool_full')
     call test_FocusedWind(IsFullIn=.true.)
  case('focused_cool')
     call test_FocusedCooling
  case('focused_cool_full')
     call test_FocusedCooling(IsFullIn=.true.)
  case('focused_scatter')
     ! The scattering test of ModTestTransport in the fast size (not in
     ! the run without a test name: it needs nPitchAngle > 1, see the
     ! usage at the top; about 20 to 30 s on 1 processor)
     call test_FocusedScatterStep
  case('focused_scatter_full')
     ! The scattering test in the full size, the grid of the report
     ! (about 2 to 2.5 min on 1 processor, 30 to 40 s on 4)
     call test_FocusedScatterStep(IsFullIn=.true.)
  case default
     call CON_stop('test_transport: unknown test '//trim(NameTest)// &
          '; use dperp, unisphere3d, r2sphere3d, line2sphere3d, drift, '// &
          'driftrotation, driftuniform, driftradial, driftline, '// &
          'focused_acce, focused_betatron, focused_fermi, '// &
          'focused_isocomp, focused_stream, focused_stream_step, '// &
          'focused_stream_mu96, focused_stream_full, focused_focus, '// &
          'focused_focus_step, focused_focus_mu96, focused_focus_full, '// &
          'focused_scatter, focused_scatter_full, '// &
          'focused_stream_scatter, focused_stream_scatter_full, '// &
          'focused_stream_focus_scatter, focused_stream_focus_scatter_full, '// &
          'focused_cool, focused_cool_full, '// &
          'focused_stream_focus_scatter_cool or '// &
          'focused_stream_focus_scatter_cool_full')
  end select

  call MPI_finalize(iError)

end program test_transport
!==============================================================================
