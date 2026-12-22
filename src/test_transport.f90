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
!                   line: streaming, focusing, pitch-angle scattering, and
!                   the solar wind with its adiabatic cooling. One routine,
!                   test_FocusedTransport, has a switch for each term. The
!                   terms that are on select the test:
!                   1 streaming (in a uniform tube)
!                   2 streaming, focusing (on the Parker spiral)
!                   3 scattering
!                   4 streaming, scattering
!                   5 streaming, focusing, scattering
!                   6 cooling (the solar wind alone)
!                   7 all four
!                   8 streaming, cooling (on the spiral, without focusing)
! In the other modules each test is one subroutine that contains its own
! helper routines (the tests of ModTestDrift also share four routines of
! the module).
! Usage: ./test_transport.exe [NameTest [lambda0]]; without NameTest all
! tests of ModTestDperp, ModTestDrift and ModTestAcceleration run.
! NameTest is not case sensitive: the name of one test without test_
! (e.g. R2Sphere3d or DriftRotation3d; the drift tests also without 3d,
! e.g. DriftRotation), dperp for all tests of ModTestDperp, drift for
! all tests of ModTestDrift, focused_acce for all tests
! of ModTestAcceleration, or focused_betatron, focused_fermi and
! focused_isocomp for one of them.
! For ModTestTransport NameTest is focused_ and the terms to switch on, with
! _ between them: stream, focus (streaming too), scatter, cool. The names of
! the eight tests are
!   1 focused_stream                    2 focused_focus
!   3 focused_scatter                   4 focused_stream_scatter
!   5 focused_stream_focus_scatter      6 focused_cool
!   7 focused_stream_focus_scatter_cool 8 focused_stream_cool
! The other three choices, focused_focus_cool, focused_stream_scatter_cool
! and focused_scatter_cool, run with the general checks only, as there is no
! reference for them.
! At the end of the name, _full selects the full size: minutes on 4
! processors instead of 10 to 60 s on 1 processor. For tests 1 and 2, _step
! or _mu96 selects only the runs with different time steps or only the run
! with twice the cells in mu, e.g. focused_stream_step.
! With scattering on the spiral (tests 5 and 7, focused_scatter_cool,
! focused_stream_scatter_cool) an optional second argument sets the mean
! free path lambda0 in au: 0.5 (the default), 1.5 or 5.0; the other tests of
! ModTestTransport stop with it.
! Make one run of the program for each lambda0, e.g.
!   ./test_transport.exe focused_stream_focus_scatter_cool 1.5
! The tests with scattering call the M-FLAMPA routine: the cells in p and mu
! are set at compile time. Use nMomentum = 80 and nPitchAngle = 48:
!   ./Config.pl -g=20000,80,48
! Scattering alone also runs with any other even nPitchAngle >= 4, but its
! reference values are for 48 and are then not used.
! With the default sizes (nMomentum = 100, nPitchAngle = 1) each stops
! and says so. Tests without scattering work in both builds; for the other
! tests configure back with
!   ./Config.pl -g=20000,100,1
! The program runs on 1 or more MPI processors, e.g.
!   mpirun -np 4 ./test_transport.exe dperp
! and the results do not depend on the number of processors. Tests with the
! wind need at least three cells along the field line per processor.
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

  ! Tests of the focused transport of energetic protons along a magnetic
  ! field line. One routine, test_FocusedTransport, makes all of them: it
  ! releases the same pulse, advances it by the terms of the model that are
  ! switched on, and compares it with a reference solution.
  !
  ! MODEL. The gyrotropic distribution function f(s,p,mu,t) of protons with
  ! momentum p, speed v and pitch-angle cosine mu at the distance s along
  ! the field line obeys
  !
  !   df/dt + mu*v*df/ds                       streaming    UseStreaming
  !         + (1 - mu**2)*v/(2*L)*df/dmu       focusing     UseFocusing
  !         + u_s*df/ds + (dp/dt)*df/dp
  !                     + (dmu/dt)*df/dmu      solar wind   UseCooling
  !         = d/dmu(D_mumu*df/dmu)             scattering   UseScattering
  !
  ! with the focusing length L, 1/L = -dlnB/ds. A term that is off is left
  ! out. A time step makes the terms one after the other: the wind (explicit
  ! of ModPoissonBracket), streaming with focusing (implicit2 of
  ! ModPoissonBracket), scattering (scatter_distribution of SP_ModDiffusion).
  !
  ! TESTS (set_runs). A test is a list of runs. A control run differs from
  ! the others only in its switches: one term off, or a part of the wind.
  ! The names of the output files and of the PASS lines are test_Focused and
  ! the word in the second column, then _lambda15 or _lambda50 if lambda0 is
  ! 1.5 or 5 au.
  !
  !   terms that are on       test_Focused...    reference runs
  !   1 streaming             StreamingStep      exact f   3.6, 0.9, 0.225 s
  !                           StreamingMu96      exact f   0.225 s, finer mu
  !   2 streaming, focusing   FocusingStep       exact f   0.9, 0.225 s;
  !                                                        focusing off
  !                           FocusingMu96       exact f   0.225 s, finer mu
  !   3 scattering            ScatterStep        exact f   4.5, 2.25, 1.125 s
  !   4 streaming, scattering StreamScatter      first run 1.125, 2.25, 4.5 s;
  !                                                        scattering off
  !   5 streaming, focusing,  StreamFocusScatter first run 0.225, 0.45, 0.9 s;
  !     scattering                                         scattering off
  !   6 cooling               Cooling            exact f   45 s
  !   7 all four              Wind               numbers   0.9 s: no wind, its
  !                                                        advection, isotropic
  !                                                        cooling, full wind
  !   8 streaming, cooling    StreamCool         exact f   as Test 7
  !   streaming, focusing,    StreamFocusCool    none      as Test 7
  !     cooling
  !   streaming, scattering,  StreamScatterCool  none      as Test 7
  !     cooling
  !   scattering, cooling     ScatterCool        none      as Test 7
  !
  ! The run with scattering off is compared with the exact f. The reference
  ! numbers of Test 7 are for 6 min. Without a reference only the general
  ! checks apply (check_runs).
  !
  ! PULSE. f0 = S(p)*(1 + 0.6*mu)*exp(-(s - s0)**2/(2*sigma**2)) with s0 =
  ! 0.1 au and sigma = 0.02 au. S(p) = exp(1 - 1/(1 - z**2)), z =
  ! ln(p)/0.35, holds protons from 5 to 20 MeV. Lengths are in au, times in
  ! h, and p is in units of p10, the momentum of a 10 MeV proton. Nothing
  ! enters through the ends of the line; what reaches an end leaves.
  !
  ! STREAMING AND FOCUSING. Each particle keeps p and moves along
  !
  !   ds/dt = mu*v,   dmu/dt = (1 - mu**2)*v/(2*L),
  !
  ! on which f is constant.
  ! - In a uniform tube (L = oo) mu is constant and f(s,p,mu,t) =
  !   f0(s - mu*v*t, p, mu). The protons that move toward the Sun leave
  !   through the inner end: 10.8% within 0.125 h, 31.3% within 1 h.
  ! - On the Parker spiral B falls outward and mu grows. (1 - mu**2)/B is
  !   constant: the protons form a beam along the field (<mu> = 0.82 at
  !   0.125 h; at 1 h 99.8% have mu > 0.979), and those that move toward the
  !   Sun are reflected unless they are within 10 degrees of the field, so
  !   only 0.30% leave. The cells in mu limit the accuracy, because the beam
  !   in the last cell streams at (1 - dmu/2)*v (see set_streaming).
  ! - Test 8 leaves out the focusing on the Parker spiral. This is no
  !   physical model, but it tests streaming and the wind together against an
  !   exact f. Streaming alone has the divergence mu*v/L, which focusing
  !   cancels: the number of protons is not conserved but grows with 1/B on
  !   the way outward, to 1.8*N0 in 0.1 h and 22*N0 in 1 h.
  !
  ! SCATTERING. scatter_distribution takes D_mumu from set_diffusion_coef
  ! with the mean free path of #USEFIXEDMFPUPSTREAM on the whole line:
  !
  !   D_mumu = v/(lambda_mumu*p/p_inj)*(1 - mu**2)*|mu|**(2/3),
  !   lambda_mumu = (14/27)*lambda_par,
  !   lambda_par = lambda0*(r/1 au)*(p*c/1 GeV)**(1/3),
  !
  ! with lambda0 = 0.5 au (with focusing or cooling also 1.5 or 5 au), v and
  ! p at the center of the cell in p, r at the center of the cell in s (in
  ! the uniform tube too), and p_inj half a cell below the lowest face in p.
  ! On the faces with v*|mu| < 10*V_A (here only mu = 0) the routine replaces
  ! (1 - mu**2)*|mu|**(2/3) by its value at |mu| = dmu, 0.1200 for 48 cells.
  !
  ! For comparison Test 3 also has the exact f of a second D_mumu, called
  ! 'report' here: without the factor p_inj/p (here 0.378, 0.267 and 0.188
  ! at 5, 10 and 20 MeV; it depends on the grid in p) and with the floor at
  ! |mu| < 0.05 (0.1354). With this one, scattering alone brings the
  ! anisotropy A1 = 3*<mu> below 0.01 after 4.8 min, with that of the
  ! routine after 19.5 min.
  !
  ! Scattering keeps the number of protons in each cell in (s, p). With
  ! streaming it changes which protons reach the open ends, and A1 need not
  ! fall to zero. A longer lambda0 weakens it: the beam stays stronger.
  !
  ! WIND. The plasma moves at u = 400 km/s in the radius, dr/dt = u, and at
  ! u_s = u*sec(psi) along the field line in the rotating frame. A plasma
  ! element is stretched on its way, which changes p and mu. With C =
  ! cos(psi)**2 and without inertial forces (smaller by u/v),
  !
  !   d ln p/dt = -u/r*((1 - mu**2)*(1 + C)/2 + mu**2*(1 - C)),
  !   d mu/dt   =  u/r*mu*(1 - mu**2)*(3*C - 1)/2.
  !
  ! This term in dmu/dt is not the focusing of streaming particles. Tests 7
  ! and 8 add the wind in steps to separate its effects: advection alone at
  ! fixed p and mu (it conserves the number, not f), then the isotropic
  ! cooling d ln p/dt = -div(u)/3 = -2*u/(3*r), then the full terms.
  !
  ! FIELD LINE. The Parker spiral of the wind from a Sun that rotates at
  ! Omega (sidereal period 25.38 d): the angle psi between B and the radius
  ! has tan(psi) = r/rc, rc = u/Omega = 0.933 au. B_r*r**2 is constant (here
  ! 1) and B = B_r*sec(psi). With ds = sec(psi)*dr,
  !
  !   s = (r*sec(psi) + rc*asinh(r/rc))/2,   1/B = r**2*cos(psi),
  !   int ds/B = d(r**3/3),   1/L = cos(psi)*(1 + cos(psi)**2)/r,
  !
  ! so L = 0.0088 au at the inner end, 0.050 au at s0 and 1.0 au at r = 1 au.
  ! Streaming without focusing and without the wind takes the uniform tube
  ! with B = 1 instead: this switches off the focusing, and only that.
  !
  ! SIZES (set_runs). 80 cells in ln(p), and cells of 0.005 au in s from
  ! 0.0175 au on. The cells in p and mu of the runs with scattering are those
  ! of M-FLAMPA, set at compile time (see the usage at the top of the file).
  !
  !              fast (default)                 full
  !   test    cells in s  in mu   time     cells in s  in mu   time
  !   1, 2        80      16, 32  0.125 h     440      48, 96  1 h
  !   3           80      48      1 h         440      48      1 h
  !   4          160      48      0.25 h      440      48      1 h
  !   5, 7, 8     80      48      0.1 h       440      48      1 h
  !   6           80      48      12 h        440      48      12 h
  !
  ! PROCESSORS. Streaming needs whole lines: each processor has a block of
  ! cells in p. The wind and scattering need all p: each processor has a
  ! block of cells in s, kept in Distribution_CB of M-FLAMPA. f changes from
  ! one layout to the other only when the next term needs it. The references
  ! and the sums use the blocks of s. The sums of each cell in s are made by
  ! one processor and added in the order of s, so the results do not depend
  ! on the number of processors.

  use ModPoissonBracket, ONLY: implicit2, explicit, UseKoren
  use ModPlotFile, ONLY: save_plot_file
  use ModUtilities, ONLY: CON_stop
  use ModNumConst, ONLY: cPi
  use ModKind, ONLY: Int8_
  use ModMpi
  use SP_ModProc, ONLY: iComm, iProc, nProc, iError
  use SP_ModDistribution, ONLY: Distribution_CB

  implicit none

  private ! except

  public:: test_FocusedTransport ! all tests, one switch per term

  ! The terms that are on: first those of the test, then those of each run
  logical:: UseStreaming = .false., UseFocusing = .false., &
       UseScattering = .false., UseCooling = .false.
  ! The terms of the test by name, e.g. 'streaming, focusing'
  character(len=50):: NameModel = ''
  ! Full or fast size
  logical:: IsFull = .false.

  ! Proton rest energy (MeV), speed of light (au/h) and p10 in units of m*c
  real, parameter:: cRestMeV = 938.27208816, &
       cLight = 299792.458*3600/149597870.7, &
       p10 = sqrt(10*(10 + 2*cRestMeV))/cRestMeV
  ! The pulse: center and width (au), half width in ln p, anisotropy; the
  ! floor added to f at t = 0; exp(-x) with x > ExpMax counts as 0
  real, parameter:: sRelease = 0.1, Sigma = 0.02, WidthLnP = 0.35, &
       Tilt = 0.6, cFloor = 1e-30, ExpMax = 700.0
  ! Cells and range of the momentum grid; the inner end of the line (au)
  integer, parameter:: nP = 80
  real, parameter:: PMin = 0.27, PMax = 1.5, SMin = 0.0175
  ! Wind speed (au/h) and rc of the Parker spiral (au)
  real, parameter:: Wind = 400*3600/149597870.7, &
       RSpiral = Wind/(2*cPi/(25.38*24))
  ! Scattering: number density (m**-3) and B (T) of the plasma, which enter
  ! only through V_A = 6.9 km/s in the floor of D_mumu; the floor in |mu| of
  ! the report
  real, parameter:: nPlasmaSi = 1e7, BPlasmaSi = 1e-9, MuFloorReport = 0.05
  ! Nodes of the Gauss-Legendre rules per cell: f0, v and E in ln p, f0 in
  ! s, the exact f in ln p and in mu
  integer, parameter:: nGaussP0 = 48, nGaussS0 = 12, nGaussP = 6, &
       nGaussMu = 8
  ! Step in the path length v*t (au) of the parcels of set_exact_focusing
  real, parameter:: DeltaLength = 2e-3
  ! The classical Runge-Kutta method: how far its four stages are along the
  ! step, and their weights
  real, parameter:: StepRk_I(4) = [0.0, 0.5, 0.5, 1.0], &
       WeightRk_I(4) = [1.0, 2.0, 2.0, 1.0]

  ! Results of a run at each sample. The first eight are the columns of the
  ! table: N/N0, mean energy E (MeV) and A1 of f; the L1 norm of f - fRef
  ! over (p,mu,s) and of its sums over the other coordinates in s, mu and p,
  ! relative to fRef; min f since t = 0
  integer, parameter:: N_ = 1, E_ = 2, A1_ = 3, L1_ = 4, L1s_ = 5, &
       L1mu_ = 6, L1p_ = 7, MinF_ = 8
  ! f against fRef: |N - NRef|/N0, the same relative to the protons lost by
  ! fRef, |E - ERef|/E0, |A1 - A1Ref|; A1 minus A1 of the run before
  integer, parameter:: DiffN_ = 9, DiffLost_ = 10, DiffE_ = 11, &
       DiffA1_ = 12, ChangeA1_ = 13
  ! N/N0, E and A1 of fRef; Test 3: A1 of the two other solutions and L1
  ! against the second one, the error of the time step (set_exact_scattering)
  integer, parameter:: NRef_ = 14, ERef_ = 15, A1Ref_ = 16, A1Semi_ = 17, &
       A1Report_ = 18, L1t_ = 19, nResult = 19
  character(len=10), parameter:: NameResult_V(nResult) = &
       [character(len=10):: 'N/N0', 'E [MeV]', 'A1', 'L1', 'L1_s', &
       'L1_mu', 'L1_p', 'min f', '|dN|/N0', '|dN|/lost', '|dE|/E0', &
       '|dA1|', 'change A1', 'N/N0 ref', 'E ref', 'A1 ref', 'A1 semi', &
       'A1 report', 'L1_t']

  ! One run: what it does, what its results must be, and its results
  type RunType
     ! The test (for PASS or FAIL) and the run (for the screen)
     character(len=50):: NameTest = '', NameRun = ''
     ! Cells in mu, time steps, samples (at equal intervals of the time)
     integer:: nMu = 0, nStep = 0, nSample = 0
     ! The terms that are on, the part of the wind (none, advection,
     ! isotropic or full), whether a term of the test is off, and whether
     ! the field line is the Parker spiral or a uniform tube
     logical:: UseStreaming = .false., UseFocusing = .false., &
          UseScattering = .false., IsTermOff = .false., IsSpiral = .false.
     character(len=10):: TypeWind = 'none'
     ! The reference solution (set_reference)
     character(len=10):: TypeRef = 'none'
     ! Reference values and tolerances of the results (huge: no check); the
     ! value that is checked is the largest one of the samples iCheck_I(1) to
     ! iCheck_I(2). N/N0 stays above NumberMin
     real:: Ref_V(nResult) = 0.0, Tol_V(nResult) = huge(1.0), &
          NumberMin = 0.0
     integer:: iCheck_I(2) = 0
     ! The times (h) of the samples and the results; dN/N0 per cell in s, mu
     ! and p, of f (0) and of fRef (1), at each sample; f and fRef of 10 MeV
     ! in the last cell in mu at the last sample
     real, allocatable:: Time_I(:), Result_VI(:,:), DistS_VII(:,:,:), &
          DistMu_VII(:,:,:), DistP_VII(:,:,:), Band_VI(:,:)
  end type RunType
  integer:: nRun = 0
  type(RunType):: Run_I(4)
  ! Samples of a run with a time series, and which one of them (at 0.05 h)
  ! gives the profile in mu of Test 3
  integer, parameter:: nSampleSeries = 100, iSampleMu = 5

  ! Cells in s, the outer end of the line (au) and the end time (h)
  integer:: nS = 0
  real:: SMax = 0.0, tFinal = 0.0
  ! The mean free paths lambda0 (au) with reference values, what they add to
  ! the name of the test, and which of them the test has
  real, parameter:: Lambda0_I(3) = [0.5, 1.5, 5.0]
  character(len=9), parameter:: NamePath_I(3) = &
       ['         ', '_lambda15', '_lambda50']
  integer:: iPath = 1

  ! Momentum grid (set_momentum_grid): faces in ln p, widths in p**3/3, cell
  ! averages of S, v (au/h) and E (MeV); the cell of 10 MeV; the cells of
  ! the test (those with S > 0, or all with the wind)
  real:: LnPFace_I(0:nP), DeltaQ_I(nP), Spectrum_I(nP), Speed_I(nP), &
       Energy_I(nP)
  integer:: iBand = 0, iPMin = 0, iPMax = 0
  ! Grids in mu and s (set_grid): widths, faces and centers of the cells; r
  ! and 1/B at the faces in s, int(ds/B)/ds of the cells in s, the volumes
  ! dmu*int(ds/B) and the averages of the pulse in s
  integer:: nMu = 0
  real:: DeltaMu = 0.0, DeltaS = 0.0
  real, allocatable:: Mu_I(:), MuCell_I(:), SFace_I(:), SCell_I(:), &
       RFace_I(:), Tube_I(:), RelVolume_I(:), Volume_G(:,:), Pulse_I(:)

  ! The cells in p and in s of this processor. Distribution_CB has nX nodes
  ! in s: node 1 is not a cell (set_scattering), node 2 is the cell iSFirst
  integer:: iFirst = 0, iLast = 0, iSFirst = 0, iSLast = 0, nX = 0
  ! f in the two layouts, Line_GI(s,mu,p) and Distribution_CB(p,mu,s,1), and
  ! which of them have the present f; f of all processors (p,mu,s)
  real, allocatable:: Line_GI(:,:,:), Work_C(:,:,:)
  logical:: IsNewLine = .false., IsNewBlock = .false.
  ! Streaming (set_streaming): -H_mus at the nodes and the volumes
  real, allocatable:: Hamiltonian_NI(:,:,:), VolumeLine_G(:,:)
  ! Wind (set_wind): its cells in s; f with ghost cells, the volumes, the
  ! change of f, H12 and H13 at the nodes, the flux of the advection alone
  integer:: iSLow = 0, iSHigh = 0
  real, allocatable:: Wind_G(:,:,:), VolumeWind_G(:,:,:), Source_C(:,:,:), &
       H12_N(:,:,:), H13_N(:,:,:), Flux_F(:,:,:)

  ! The reference solutions in the block of s, (p,mu,s,iRef), and the exact
  ! f with focusing at the samples TimeExact_I (h), (p,mu,s,iSample)
  real, allocatable:: Ref_CI(:,:,:,:), ExactFocus_CI(:,:,:,:)
  real:: TimeExact_I(4) = -1.0
  ! Test 3 (set_modes), for each of its three solutions: the eigenmodes in
  ! mu > 0 with their rates (ascending), coefficients at t = 0 and averages
  ! over the cells in mu; the rate of D_mumu (1/s) in the cells (iRef,p,s)
  type ModeType
     real, allocatable:: Rate_I(:), Coef_I(:), Avg_II(:,:)
  end type ModeType
  type(ModeType):: Mode_I(3)
  real, allocatable:: RateScatter_III(:,:,:)

  ! The number of protons at t = 0, and min f since then
  real:: Number0 = 0.0, DistrMin = 0.0

  ! Tolerances relative to the reference values of L1 and of L1_s, to the
  ! protons lost, and to the changes by the wind in Test 8; for sums that
  ! agree to round-off (here to 6e-14)
  real, parameter:: TolL1 = 0.02, TolL1s = 0.1, TolLost = 0.1, &
       TolWind = 0.02, TolSum = 1e-12

contains
  !============================================================================
  subroutine test_FocusedTransport(UseStreamingIn, UseFocusingIn, &
       UseScatteringIn, UseCoolingIn, IsFullIn, TypeRunIn, Lambda0In)

    ! Tests the terms that are switched on (a switch that is absent is off)
    ! in the fast size or, with IsFullIn = .true., in the full size.
    ! TypeRunIn selects a part of Tests 1 and 2: 'step' the runs with
    ! different time steps, 'mu96' the run with twice the cells in mu.
    ! Lambda0In is the mean free path lambda0 in au (0.5, 1.5 or 5.0) for
    ! scattering with focusing or cooling; it is 0.5 if absent

    use SP_ModSize, ONLY: nMomentum, nPitchAngle

    logical, optional, intent(in):: UseStreamingIn, UseFocusingIn, &
         UseScatteringIn, UseCoolingIn, IsFullIn
    character(len=*), optional, intent(in):: TypeRunIn
    real, optional, intent(in):: Lambda0In

    character(len=10):: TypeRun
    logical:: IsGridOk, UseKorenSave
    integer:: iRun
    character(len=*), parameter:: NameSub = 'test_FocusedTransport'
    !--------------------------------------------------------------------------
    UseStreaming  = is_on(UseStreamingIn)
    UseFocusing   = is_on(UseFocusingIn)
    UseScattering = is_on(UseScatteringIn)
    UseCooling    = is_on(UseCoolingIn)
    IsFull        = is_on(IsFullIn)
    TypeRun = ''
    if(present(TypeRunIn)) TypeRun = TypeRunIn
    NameModel = ''
    if(UseStreaming)  NameModel = trim(NameModel)//', streaming'
    if(UseFocusing)   NameModel = trim(NameModel)//', focusing'
    if(UseScattering) NameModel = trim(NameModel)//', scattering'
    if(UseCooling)    NameModel = trim(NameModel)//', cooling'
    NameModel = NameModel(3:)

    ! Choices that are refused
    if(NameModel == '') call CON_stop(NameSub// &
         ': all terms are off, switch on at least one')
    if(UseFocusing .and. .not.UseStreaming) call CON_stop(NameSub// &
         ': focusing acts on streaming protons, switch on streaming too')
    if(TypeRun /= '' .and. (UseScattering .or. UseCooling)) &
         call CON_stop(NameSub//': only the tests of streaming, with or'// &
         ' without focusing, have the parts step and mu96')
    if(all(TypeRun /= ['    ', 'step', 'mu96'])) call CON_stop(NameSub// &
         ': unknown part '//TypeRun)
    iPath = 1
    if(present(Lambda0In))then
       if(.not.UseScattering .or. .not.(UseFocusing .or. UseCooling)) &
            call CON_stop(NameSub//': lambda0 can be set only for'// &
            ' scattering with focusing or cooling')
       if(.not.any(abs(Lambda0_I - Lambda0In) < 1e-6)) &
            call CON_stop(NameSub//': lambda0 must be 0.5, 1.5 or 5.0 au')
       iPath = minloc(abs(Lambda0_I - Lambda0In), DIM=1)
    end if
    ! scatter_distribution has the cells in p and mu of M-FLAMPA. The
    ! reference values are for 48 cells in mu; the exact solution of
    ! scattering alone works for other even numbers too
    if(UseScattering)then
       IsGridOk = nPitchAngle == 48
       if(NameModel == 'scattering') &
            IsGridOk = nPitchAngle >= 4 .and. mod(nPitchAngle, 2) == 0
       if(nMomentum /= nP .or. .not.IsGridOk) call CON_stop(NameSub// &
            ': scattering needs the cells in p and mu of the test,'// &
            ' configure with ./Config.pl -g=20000,80,48')
    end if

    call set_runs(TypeRun)
    if((UseScattering .and. nProc > nS) .or. &
         (UseCooling .and. 3*nProc > nS)) call CON_stop(NameSub// &
         ': too many processors, scattering needs one cell in s on each,'// &
         ' the wind three')
    call set_momentum_grid
    ! D_mumu is set once: all runs of a test with scattering have one grid
    if(UseScattering)then
       call set_grid(Run_I(1))
       call set_scattering
       if(NameModel == 'scattering') call set_modes
    end if
    if(iProc == 0) call print_setup
    ! The limited third-order upwind-biased fluxes in both solvers
    UseKorenSave = UseKoren; UseKoren = .true.
    do iRun = 1, nRun
       call make_run(Run_I(iRun))
       if(iProc == 0) call save_files(iRun)
    end do
    UseKoren = UseKorenSave
    if(allocated(ExactFocus_CI)) deallocate(ExactFocus_CI)
    if(iProc == 0) call check_runs

  contains
    !==========================================================================
    logical function is_on(UseIn)

      logical, optional, intent(in):: UseIn
      !------------------------------------------------------------------------
      is_on = .false.
      if(present(UseIn)) is_on = UseIn

    end function is_on
    !==========================================================================
  end subroutine test_FocusedTransport
  !============================================================================
  subroutine set_runs(TypeRun)

    ! The size of the test and the list of its runs, in the order in which
    ! they are made. expect tells what the results of the run added just
    ! before must be: the reference values, Fast_I and Full_I for the two
    ! sizes, and the tolerances.
    !
    ! The values of Tests 4 and 5 are from an independent program (an upwind
    ! sweep along s for each mu, limited corrections, and a symmetric solve
    ! in mu for each s with the same D_mumu). Those of the other tests are
    ! from these runs; independent programs confirm the full size of Tests 1
    ! and 2 with 48 cells in mu, of Test 1 with 96 (L1 to 2e-13 in Test 1, to
    ! 0.02% in Test 2) and all of Test 3 (to 1e-8).

    use SP_ModSize, ONLY: nPitchAngle

    character(len=*), intent(in):: TypeRun

    ! Tests 4 and 5: N/N0 and A1 of the run with the shortest step, then L1,
    ! L1_s and L1_mu of the run with the longest step. Test 5 for each
    ! lambda0
    real, parameter:: FastTube_V(5) = &
         [0.85885485, 0.63032501, 0.01655873, 0.01097994, 0.00330292], &
         FullTube_V(5) = &
         [0.66400007, 0.60155473, 0.01153401, 0.00946173, 0.00690995], &
         FastSpiral_VI(5,3) = reshape([ &
         0.99858440, 1.34278568, 0.00645244, 0.00500336, 0.00111924, &
         0.99765040, 1.81699934, 0.00726071, 0.00541702, 0.00119591, &
         0.99739481, 2.09443613, 0.00837622, 0.00556933, 0.00141275], &
         [5, 3]), &
         FullSpiral_VI(5,3) = reshape([ &
         0.98926723, 1.33232136, 0.00319324, 0.00156283, 0.00024101, &
         0.99383062, 1.95596583, 0.00592283, 0.00234131, 0.00015672, &
         0.99594266, 2.44895569, 0.01408177, 0.00331432, 0.00011500], &
         [5, 3])
    ! Tests 7 and 8: the parts of the wind of their four runs
    character(len=9), parameter:: TypeWind_I(4) = &
         ['none     ', 'advection', 'isotropic', 'full     ']
    ! Test 7 at 6 min, when both sizes still agree, for each lambda0: N/N0 of
    ! the runs; A1 without the wind and how much each run changes it; E with
    ! the full wind
    real, parameter:: RefN_II(4,3) = reshape([ &
         0.9985657, 0.9986904, 0.9987259, 0.9987089, &
         0.9976525, 0.9978113, 0.9978450, 0.9978029, &
         0.9974083, 0.9975450, 0.9975659, 0.9975019], [4, 3]), &
         RefA1_II(4,3) = reshape([ &
         1.3411167, -0.0022631, -0.0040320, 0.0005738, &
         1.8153236, -0.0038562, -0.0038940, 0.0009800, &
         2.0927769, -0.0048661, -0.0036713, 0.0015062], [4, 3]), &
         RefE_I(3) = [11.4597771, 11.4661869, 11.4710000]
    ! L1 and L1_s of streaming with 0.9 s steps, a run of Tests 1 and 2
    real, parameter:: FastStream_I(2) = [0.02785, 4.4120e-3], &
         FullStream_I(2) = [0.10385, 4.7649e-3]
    ! Test 3: L1 and |A1 - A1Ref| of its three runs
    real, parameter:: RefL1_I(3) = [2.2866e-3, 1.8196e-3, 1.5848e-3], &
         RefDiffA1_I(3) = [3.6473e-3, 2.8128e-3, 2.3936e-3]
    ! Tolerances of L1 and L1_s in Tests 1 and 2
    real, parameter:: Tol_I(2) = [TolL1, TolL1s]
    ! Test 8: the tolerances of L1, L1_s and the errors of N, E and A1, 1.3
    ! to 2 times the largest errors of the four runs
    real, parameter:: FastPaths_I(5) = [0.045, 0.014, 2.7e-3, 1.6e-4, 6e-4], &
         FullPaths_I(5) = [0.14, 0.0095, 0.028, 3.3e-4, 6.5e-4]

    character(len=50):: NameTest
    real:: DtSi, Fast_V(5), Full_V(5)
    integer:: nMuStream, i
    !--------------------------------------------------------------------------
    nRun = 0
    nS = 80; SMax = 0.4175; nMuStream = 16
    if(IsFull)then
       nS = 440; SMax = 2.2175; nMuStream = 48
    end if
    select case(NameModel)
    case('streaming')
       ! Test 1. L1 need not fall with the step: a longer step widens the
       ! pulse, which offsets a part of the error of the cells in mu
       tFinal = merge(1.0, 0.125, IsFull)
       NameTest = 'test_FocusedStreamingStep'
       if(TypeRun /= 'mu96')then
          call add_run(NameTest, 3.6, nMuStream, 'streaming')
          call expect([L1_, L1s_], Fast_I=[0.04956, 1.5839e-2], &
               Full_I=[0.21384, 7.0034e-3], TolRel_I=Tol_I)
          call add_run(NameTest, 0.9, nMuStream, 'streaming')
          call expect([L1_, L1s_], Fast_I=FastStream_I, &
               Full_I=FullStream_I, TolRel_I=Tol_I)
          call add_run(NameTest, 0.225, nMuStream, 'streaming')
          call expect([L1_, L1s_], Fast_I=[0.02927, 2.8052e-3], &
               Full_I=[0.12549, 4.6468e-3], TolRel_I=Tol_I)
       end if
       NameTest = 'test_FocusedStreamingMu96'
       if(TypeRun /= 'step')then
          call add_run(NameTest, 0.225, 2*nMuStream, 'streaming')
          call expect([L1_, L1s_], Fast_I=[0.02211, 2.5115e-3], &
               Full_I=[0.08243, 1.4465e-3], TolRel_I=Tol_I)
       end if
    case('streaming, focusing')
       ! Test 2. With focusing off its run is the second one of Test 1. In
       ! the full size L1 is larger with 96 cells in mu than with 48, as the
       ! beam reaches the last cell late (L1_s is smaller)
       tFinal = merge(1.0, 0.125, IsFull)
       NameTest = 'test_FocusedFocusingStep'
       if(TypeRun /= 'mu96')then
          call add_run(NameTest, 0.9, nMuStream, 'focusing')
          call expect([L1_, L1s_], Fast_I=[0.11037, 1.5875e-2], &
               Full_I=[0.08807, 3.8999e-2], TolRel_I=Tol_I)
          call add_run(NameTest, 0.225, nMuStream, 'focusing')
          call expect([L1_, L1s_], Fast_I=[0.11353, 1.6350e-2], &
               Full_I=[0.08989, 3.8522e-2], TolRel_I=Tol_I)
          call add_run(NameTest, 0.9, nMuStream, 'streaming', &
               NameOffIn='focusing')
          call expect([L1_, L1s_], Fast_I=FastStream_I, &
               Full_I=FullStream_I, TolRel_I=Tol_I)
       end if
       NameTest = 'test_FocusedFocusingMu96'
       if(TypeRun /= 'step')then
          call add_run(NameTest, 0.225, 2*nMuStream, 'focusing')
          call expect([L1_, L1s_], Fast_I=[0.06110, 1.2305e-2], &
               Full_I=[0.13779, 9.4236e-3], TolRel_I=Tol_I)
       end if
    case('scattering')
       ! Test 3. Scattering moves nothing in s, so N and the profile in s
       ! stay to round-off. The reference values are for 48 cells in mu
       tFinal = 1.0
       NameTest = 'test_FocusedScatterStep'
       do i = 1, 3
          call add_run(NameTest, 4.5/2**(i-1), nPitchAngle, 'modes')
          if(nPitchAngle == 48) call expect([L1_, DiffA1_], &
               Fast_I=[RefL1_I(i), RefDiffA1_I(i)], TolRel_I=[TolL1, TolL1])
          call expect([DiffN_, L1s_], TolAbs_I=[TolSum, TolSum])
       end do
    case('streaming, scattering', 'streaming, focusing, scattering')
       ! Tests 4 and 5
       if(UseFocusing)then
          ! Shorter steps than in the tube: on the spiral the run without
          ! scattering has f < 0 with 4.5 s
          NameTest = 'test_FocusedStreamFocusScatter'//NamePath_I(iPath)
          DtSi = 0.9; tFinal = merge(1.0, 0.1, IsFull)
          Fast_V = FastSpiral_VI(:,iPath); Full_V = FullSpiral_VI(:,iPath)
       else
          NameTest = 'test_FocusedStreamScatter'
          DtSi = 4.5; tFinal = merge(1.0, 0.25, IsFull)
          Fast_V = FastTube_V; Full_V = FullTube_V
          ! More time to scatter needs a longer line
          if(.not.IsFull) nS = 160
          if(.not.IsFull) SMax = 0.8175
       end if
       call add_run(NameTest, DtSi/4, nPitchAngle, 'self')
       call expect([N_, A1_], Fast_I=Fast_V(1:2), Full_I=Full_V(1:2), &
            TolAbs_I=[1e-4, 1e-4])
       call add_run(NameTest, DtSi/2, nPitchAngle, 'finest')
       call add_run(NameTest, DtSi, nPitchAngle, 'finest')
       call expect([L1_, L1s_, L1mu_], Fast_I=Fast_V(3:5), &
            Full_I=Full_V(3:5), TolRel_I=[TolL1, TolL1, TolL1])
       call add_run(NameTest, DtSi, nPitchAngle, &
            merge('focusing ', 'streaming', UseFocusing), &
            NameOffIn='scattering')
    case('cooling')
       ! Test 6. The release is at r = 0.215 au after 12 h, inside both
       ! lines. The largest errors of L1_p, L1_s and L1 are 0.0049, 0.041
       ! and 0.060, those of E and A1 3.1e-4 and 2.4e-4. The protons lost
       ! cool below PMin
       tFinal = 12.0
       call add_run('test_FocusedCooling', 45.0, 48, 'wind')
       call expect([L1_, L1s_, L1p_, DiffE_, DiffA1_], &
            TolAbs_I=[0.075, 0.05, 0.006, 5e-4, 1e-3])
       Run_I(nRun)%NumberMin = 1 - 1e-4
    case('streaming, cooling')
       ! Test 8, the runs of Test 7 against the exact f
       tFinal = merge(1.0, 0.1, IsFull)
       do i = 1, 4
          call add_run('test_FocusedStreamCool', 0.9, 48, 'paths', &
               TypeWindIn=TypeWind_I(i))
          call expect([L1_, L1s_, DiffN_, DiffE_, DiffA1_], &
               TolAbs_I=merge(FullPaths_I, FastPaths_I, IsFull))
       end do
    case('streaming, focusing, scattering, cooling', &
         'streaming, focusing, cooling', 'streaming, scattering, cooling', &
         'scattering, cooling')
       ! Test 7, or the same runs without the terms that are off
       tFinal = merge(1.0, 0.1, IsFull)
       NameTest = 'test_FocusedWind'
       if(.not.UseScattering) NameTest = 'test_FocusedStreamFocusCool'
       if(.not.UseFocusing) NameTest = 'test_FocusedStreamScatterCool'
       if(.not.UseStreaming) NameTest = 'test_FocusedScatterCool'
       NameTest = trim(NameTest)//NamePath_I(iPath)
       do i = 1, 4
          call add_run(NameTest, 0.9, 48, 'none', TypeWindIn=TypeWind_I(i))
          if(.not.(UseFocusing .and. UseScattering)) CYCLE
          Run_I(nRun)%iCheck_I = nint(0.1*Run_I(nRun)%nSample/tFinal)
          Run_I(nRun)%NumberMin = 0.95
          call expect([N_], Fast_I=RefN_II(i:i,iPath), TolAbs_I=[1e-6])
          call expect([merge(A1_, ChangeA1_, i == 1)], &
               Fast_I=RefA1_II(i:i,iPath), TolAbs_I=[1e-5])
          if(i == 4) &
               call expect([E_], Fast_I=[RefE_I(iPath)], TolAbs_I=[1e-5])
       end do
    case default
       call CON_stop('set_runs: no runs for '//NameModel)
    end select

  end subroutine set_runs
  !============================================================================
  subroutine add_run(NameTest, DtSi, nMuRun, TypeRef, NameOffIn, TypeWindIn)

    ! One more run for the test NameTest, with steps of DtSi seconds and
    ! nMuRun cells in mu, against the reference TypeRef (set_reference). It
    ! has the terms of the test, without NameOffIn, and the part TypeWindIn
    ! of the wind (all of it by default)

    character(len=*), intent(in):: NameTest, TypeRef
    real, intent(in):: DtSi
    integer, intent(in):: nMuRun
    character(len=*), optional, intent(in):: NameOffIn, TypeWindIn

    type(RunType):: Run
    !--------------------------------------------------------------------------
    if(nRun == size(Run_I)) call CON_stop('add_run: Run_I is too short')
    Run%NameTest = NameTest
    write(Run%NameRun,'(f6.3,a,i0,a)') &
         DtSi, ' s steps, ', nMuRun, ' cells in mu'
    Run%nMu = nMuRun
    Run%nStep = nint(3600*tFinal/DtSi)
    Run%TypeRef = TypeRef
    Run%UseStreaming = UseStreaming
    Run%UseFocusing = UseFocusing
    Run%UseScattering = UseScattering
    if(UseCooling) Run%TypeWind = 'full'
    if(present(TypeWindIn))then
       Run%TypeWind = TypeWindIn
       Run%NameRun = trim(Run%NameRun)//', wind: '//TypeWindIn
    end if
    if(present(NameOffIn))then
       Run%IsTermOff = .true.
       Run%UseFocusing = UseFocusing .and. NameOffIn /= 'focusing'
       Run%UseScattering = UseScattering .and. NameOffIn /= 'scattering'
       Run%NameRun = trim(Run%NameRun)//', '//NameOffIn//' off'
    end if
    ! Without focusing and without the wind streaming takes the uniform tube
    Run%IsSpiral = Run%UseFocusing .or. UseCooling .or. .not.UseStreaming
    ! The results at the end are checked, against exact solutions for
    ! scattering or the wind those of all samples
    select case(TypeRef)
    case('streaming', 'focusing', 'paths')
       Run%nSample = 4
    case('wind')
       Run%nSample = 2
    case default
       Run%nSample = nSampleSeries
    end select
    Run%iCheck_I = Run%nSample
    if(any(TypeRef == ['modes', 'wind ', 'paths'])) Run%iCheck_I(1) = 0
    ! The protons lost through the ends, against the exact number. In the
    ! uniform tube the errors are up to 1.0e-3 (fast) and 1.3e-4 (full). With
    ! focusing only 0.3% leave, so these tolerances would mean little; the
    ! errors are 0.1% to 5.6% of that number
    if(TypeRef == 'streaming') Run%Tol_V(DiffN_) = merge(5e-4, 2e-3, IsFull)
    if(TypeRef == 'focusing') Run%Tol_V(DiffLost_) = TolLost
    nRun = nRun + 1
    Run_I(nRun) = Run

  end subroutine add_run
  !============================================================================
  subroutine expect(iResult_I, Fast_I, Full_I, TolRel_I, TolAbs_I)

    ! The results iResult_I of the last run in the list must be Fast_I, or
    ! Full_I in the full size if it is present (0 if both are absent), with
    ! tolerances relative to these values or absolute

    integer, intent(in):: iResult_I(:)
    real, optional, intent(in):: Fast_I(:), Full_I(:), TolRel_I(:), &
         TolAbs_I(:)
    !--------------------------------------------------------------------------
    associate(Run => Run_I(nRun))
      if(present(Fast_I)) Run%Ref_V(iResult_I) = Fast_I
      if(present(Full_I))then
         if(IsFull) Run%Ref_V(iResult_I) = Full_I
      end if
      if(present(TolRel_I)) &
           Run%Tol_V(iResult_I) = TolRel_I*Run%Ref_V(iResult_I)
      if(present(TolAbs_I)) Run%Tol_V(iResult_I) = TolAbs_I
    end associate

  end subroutine expect
  !============================================================================
  subroutine make_run(Run)

    ! One run: the pulse, then nStep steps to tFinal, each with the terms
    ! that are on, one after the other. A sample is taken at the first step
    ! that reaches its time; a row of the table is printed at t = 0 and at
    ! every quarter of the run (Test 6 has two samples: at every half)

    type(RunType), intent(inout):: Run

    real:: Dt, TimeStart
    integer:: nStep, nSample, iStep, iSample
    !--------------------------------------------------------------------------
    UseStreaming = Run%UseStreaming; UseFocusing = Run%UseFocusing
    UseScattering = Run%UseScattering; UseCooling = Run%TypeWind /= 'none'
    nStep = Run%nStep; nSample = Run%nSample
    Dt = tFinal/nStep
    call set_grid(Run)
    allocate(Run%Time_I(0:nSample), Run%Result_VI(nResult,0:nSample), &
         Run%DistS_VII(0:1,nS,0:nSample), Run%DistMu_VII(0:1,nMu,0:nSample), &
         Run%DistP_VII(0:1,nP,0:nSample), Run%Band_VI(0:1,nS))
    do iSample = 0, nSample
       iStep = (iSample*nStep + nSample - 1)/nSample
       Run%Time_I(iSample) = tFinal*iStep/nStep
    end do
    if(Run%TypeRef == 'focusing') call set_exact_focusing(Run%Time_I(1:4))
    ! The runs with the reference 'finest' keep that of the run before
    if(Run%TypeRef /= 'finest')then
       if(allocated(Ref_CI)) deallocate(Ref_CI)
       allocate(Ref_CI(iPMin:iPMax,nMu,iSFirst:iSLast, &
            merge(3, 1, Run%TypeRef == 'modes')))
    end if
    call set_initial_f
    if(UseCooling) call set_wind
    if(UseStreaming) call set_streaming
    if(iProc == 0) write(*,'(a)') trim(Run%NameRun)

    call MPI_barrier(iComm, iError)
    TimeStart = MPI_wtime()
    iSample = 0
    call get_sums(Run, iSample)
    if(iProc == 0) call print_row
    do iStep = 1, nStep
       if(UseCooling) call advance_wind(Run%TypeWind, Dt)
       if(UseStreaming) call advance_streaming(Dt)
       if(UseScattering) call advance_scattering(Dt)
       if(iStep*nSample < (iSample + 1)*nStep) CYCLE
       iSample = iSample + 1
       call get_sums(Run, iSample)
       if(iProc == 0 .and. mod(4*iSample, nSample) == 0) call print_row
    end do

  contains
    !==========================================================================
    subroutine print_row

      ! The time, the first eight results ('-' if there is no reference at
      ! this sample) and the wall time since the start of the run

      character(len=10):: String_V(L1_:L1p_)
      integer:: i
      !------------------------------------------------------------------------
      String_V = '         -'
      associate(Result_V => Run%Result_VI(:,iSample))
        do i = L1_, L1p_
           if(Result_V(i) >= 0.0) write(String_V(i),'(es10.3)') Result_V(i)
        end do
        write(*,'(f9.4,f11.7,2f10.6,4a10,es10.2e3,f9.1)') &
             Run%Time_I(iSample), Result_V(N_:A1_), String_V, &
             Result_V(MinF_), MPI_wtime() - TimeStart
      end associate

    end subroutine print_row
    !==========================================================================
  end subroutine make_run
  !============================================================================
  subroutine set_momentum_grid

    ! nP logarithmic cells in p from PMin to PMax (0.73 to 22 MeV). S, v and
    ! E are averages over the cells with the weight p**2*dp. The test has
    ! the 34 cells with S > 0, or all of them with the wind, which takes
    ! protons to smaller p. For streaming the processors share these cells.

    real:: p_I(nGaussP0), Weight_I(nGaussP0)
    integer:: nActive, i, l
    !--------------------------------------------------------------------------
    do i = 0, nP
       LnPFace_I(i) = log(PMin) + i*log(PMax/PMin)/nP
    end do
    Spectrum_I = 0.0; Speed_I = 0.0; Energy_I = 0.0
    iPMin = nP + 1; iPMax = 0
    do i = 1, nP
       DeltaQ_I(i) = (exp(3*LnPFace_I(i)) - exp(3*LnPFace_I(i-1)))/3
       call get_p_nodes(i, nGaussP0, p_I, Weight_I)
       do l = 1, nGaussP0
          Spectrum_I(i) = Spectrum_I(i) + Weight_I(l)*spectrum(p_I(l))
          Speed_I(i) = Speed_I(i) + Weight_I(l)*speed(p_I(l))
          Energy_I(i) = Energy_I(i) + Weight_I(l)*kinetic(p_I(l))
       end do
       if(Spectrum_I(i) <= 0.0 .and. .not.UseCooling) CYCLE
       iPMin = min(iPMin, i); iPMax = i
    end do
    ! The cell with its center closest to p10
    iBand = minloc(abs(LnPFace_I(0:nP-1) + LnPFace_I(1:nP)), DIM=1)
    nActive = iPMax - iPMin + 1
    iFirst = iPMin + (iProc*nActive)/nProc
    iLast  = iPMin + ((iProc + 1)*nActive)/nProc - 1

  end subroutine set_momentum_grid
  !============================================================================
  subroutine get_p_nodes(iP, n, p_I, Weight_I)

    ! The Gauss-Legendre rule in ln p with n nodes for the average over the
    ! cell iP with the weight p**2*dp: the nodes p_I and their weights,
    ! which add up to 1

    integer, intent(in):: iP, n
    real, intent(out):: p_I(n), Weight_I(n)

    ! Nodes and weights on [-1,1]
    real:: x_I(n), w_I(n)
    !--------------------------------------------------------------------------
    call gauss_legendre(n, x_I, w_I)
    p_I = exp(0.5*(LnPFace_I(iP-1) + LnPFace_I(iP) &
         + (LnPFace_I(iP) - LnPFace_I(iP-1))*x_I))
    Weight_I = 0.5*(LnPFace_I(iP) - LnPFace_I(iP-1))*w_I*p_I**3 &
         /DeltaQ_I(iP)

  end subroutine get_p_nodes
  !============================================================================
  subroutine set_grid(Run)

    ! The grids of the run in mu (from -1 to 1) and in s (nS cells from SMin
    ! to SMax), the field line, the averages of the pulse over the cells in
    ! s with the weight ds/B, and the arrays of f. The volumes int(ds/B) and
    ! 1/B at the faces, for the Hamiltonian functions, come from the same B:
    ! this makes the discrete speeds right.

    type(RunType), intent(in):: Run

    ! Nodes and weights on [-1,1]
    real:: x_I(nGaussS0), w_I(nGaussS0), s, x, Weight
    integer:: j, k, l
    !--------------------------------------------------------------------------
    nMu = Run%nMu
    iSFirst = 1 + (iProc*nS)/nProc
    iSLast = ((iProc + 1)*nS)/nProc
    nX = iSLast - iSFirst + 2
    if(allocated(Mu_I)) deallocate(Mu_I, MuCell_I, SFace_I, SCell_I, &
         RFace_I, Tube_I, RelVolume_I, Volume_G, Pulse_I, Line_GI, Work_C)
    if(allocated(Distribution_CB)) deallocate(Distribution_CB)
    allocate(Mu_I(-1:nMu+1), MuCell_I(nMu), SFace_I(0:nS), SCell_I(nS), &
         RFace_I(-1:nS+1), Tube_I(-1:nS+1), RelVolume_I(0:nS+1), &
         Volume_G(0:nS+1,0:nMu+1), Pulse_I(nS), &
         Line_GI(-1:nS+2,-1:nMu+2,iPMin:iPMax), Work_C(iPMin:iPMax,nMu,nS), &
         Distribution_CB(0:nP+1,nMu,nX,1))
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

    ! The uniform tube or the Parker spiral
    RFace_I = 0.0; Tube_I = 1.0; RelVolume_I = 1.0
    if(Run%IsSpiral)then
       do k = -1, nS + 1
          RFace_I(k) = radius(SMin + k*DeltaS)
          Tube_I(k) = tube(RFace_I(k))
       end do
       do k = 0, nS + 1
          RelVolume_I(k) = (RFace_I(k)**3 - RFace_I(k-1)**3)/(3*DeltaS)
       end do
    end if
    do k = 0, nS + 1
       Volume_G(k,:) = DeltaS*DeltaMu*RelVolume_I(k)
    end do
    call gauss_legendre(nGaussS0, x_I, w_I)
    Pulse_I = 0.0
    do k = 1, nS
       do l = 1, nGaussS0
          s = SCell_I(k) + 0.5*DeltaS*x_I(l)
          x = 0.5*((s - sRelease)/Sigma)**2
          if(x > ExpMax) CYCLE
          Weight = w_I(l)
          if(Run%IsSpiral) Weight = w_I(l)*tube(radius(s))
          Pulse_I(k) = Pulse_I(k) + Weight*exp(-x)
       end do
       Pulse_I(k) = 0.5*Pulse_I(k)/RelVolume_I(k)
    end do

  end subroutine set_grid
  !============================================================================
  subroutine set_initial_f

    ! f0 = S(p)*(1 + 0.6*mu)*exp(-(s - s0)**2/(2*sigma**2)), averaged over
    ! the cells, in the blocks of s. The floor cFloor keeps the tails of the
    ! pulse from underflow; it changes no printed digit but min f. The ghost
    ! cells and the cells in p outside of the test are 0

    integer:: j, k
    !--------------------------------------------------------------------------
    Distribution_CB = 0.0; Line_GI = 0.0
    do k = iSFirst, iSLast
       do j = 1, nMu
          Distribution_CB(iPMin:iPMax,j,k-iSFirst+2,1) = &
               Spectrum_I(iPMin:iPMax)*(1 + Tilt*MuCell_I(j))*Pulse_I(k) &
               + cFloor
       end do
    end do
    DistrMin = minval(Distribution_CB(iPMin:iPMax,:,2:nX,1))
    IsNewBlock = .true.; IsNewLine = .false.

  end subroutine set_initial_f
  !============================================================================
  subroutine to_lines

    ! If the lines do not have the present f, copy it from the blocks of s

    integer:: i
    !--------------------------------------------------------------------------
    if(IsNewLine) RETURN
    Work_C(:,:,iSFirst:iSLast) = Distribution_CB(iPMin:iPMax,:,2:nX,1)
    call gather_blocks(Work_C)
    do i = iFirst, iLast
       Line_GI(1:nS,1:nMu,i) = transpose(Work_C(i,:,:))
    end do
    IsNewLine = .true.

  end subroutine to_lines
  !============================================================================
  subroutine to_block

    ! If the blocks of s do not have the present f, copy it from the lines

    integer:: i
    !--------------------------------------------------------------------------
    if(IsNewBlock) RETURN
    call gather_blocks(Line_GI)
    do i = iPMin, iPMax
       Distribution_CB(i,:,2:nX,1) = &
            transpose(Line_GI(iSFirst:iSLast,1:nMu,i))
    end do
    IsNewBlock = .true.

  end subroutine to_block
  !============================================================================
  subroutine gather_blocks(Data_III)

    ! Each processor has its block of the last index of Data_III: give all
    ! blocks to all processors

    real, intent(inout):: Data_III(:,:,:)

    integer:: nCount_I(0:nProc-1), Offset_I(0:nProc), i
    !--------------------------------------------------------------------------
    if(nProc == 1) RETURN
    do i = 0, nProc
       Offset_I(i) = size(Data_III, 1)*size(Data_III, 2) &
            *((i*size(Data_III, 3))/nProc)
    end do
    nCount_I = Offset_I(1:nProc) - Offset_I(0:nProc-1)
    call MPI_allgatherv(MPI_IN_PLACE, 0, MPI_REAL, Data_III, nCount_I, &
         Offset_I(0:nProc-1), MPI_REAL, iComm, iError)

  end subroutine gather_blocks
  !============================================================================
  subroutine set_streaming

    ! The streaming and focusing terms: -H_mus at the nodes of the lines.
    !
    ! Per unit magnetic flux the phase volume of a flux tube is dV =
    ! (ds/B)*d(p**3/3)*dmu. With H_mus = (1 - mu**2)*v/(2*B) the two terms
    ! make one Poisson bracket,
    !
    !   (1/B)*df/dt + df/dmu*dH_mus/ds - df/ds*dH_mus/dmu = 0,
    !
    ! as -dH_mus/dmu = mu*v/B and dH_mus/ds = (1 - mu**2)*v/(2*B*L). Over a
    ! cell it is a sum of fluxes f*deltaH, where deltaH is the difference of
    ! H_mus between the two nodes of a face:
    ! - faces in s: mu_j*v*dmu/B with the cell center mu_j. All protons in a
    !   cell in mu move at mu_j*v, while the exact f is sheared across the
    !   cell; the beam in the last cell moves at (1 - dmu/2)*v, 2.1% too
    !   slow with 48 cells;
    ! - faces in mu: (1 - mu**2)*v/2 times the increment of 1/B, the
    !   focusing. It is 0 in the uniform tube and at mu = -1 and 1, and goes
    !   toward larger mu on the spiral.
    ! implicit2 has s first and mu second. The bracket changes its sign when
    ! the coordinates are swapped, hence the minus sign.
    !
    ! Without focusing B = 1 in this step, on the spiral too: then f moves
    ! along s at mu_j*v and nothing moves in mu.

    real:: InvB_I(-1:nS+1)
    integer:: i, j
    !--------------------------------------------------------------------------
    if(allocated(Hamiltonian_NI)) deallocate(Hamiltonian_NI, VolumeLine_G)
    allocate(Hamiltonian_NI(-1:nS+1,-1:nMu+1,iFirst:iLast), &
         VolumeLine_G(0:nS+1,0:nMu+1))
    InvB_I = 1.0; VolumeLine_G = DeltaS*DeltaMu
    if(UseFocusing)then
       InvB_I = Tube_I; VolumeLine_G = Volume_G
    end if
    do i = iFirst, iLast
       do j = -1, nMu + 1
          Hamiltonian_NI(:,j,i) = -0.5*(1 - Mu_I(j)**2)*Speed_I(i)*InvB_I
       end do
    end do

  end subroutine set_streaming
  !============================================================================
  subroutine advance_streaming(Dt)

    ! One step Dt (h) of streaming and focusing with implicit2: the first
    ! order upwind fluxes are implicit, their limited third order corrections
    ! are explicit. The step need not keep mu*v*Dt/ds <= 1, but f stays >= 0
    ! only for a smaller value (here it is at most 0.36, see print_setup); it
    ! is first order in time and widens the pulse by the diffusion
    ! (mu*v)**2*Dt/2.
    !
    ! IsTetradiagNoUu: implicit2 solves the rows of constant mu directly, from
    ! mu = -1 up, and leaves out the inflow from the row above. This is exact
    ! here because focusing takes protons only to larger mu (B falls outward
    ! everywhere) and no diffusion in mu is passed. On a field line where B
    ! grows outward anywhere, call it without this argument; .false. would
    ! not switch it off, because implicit2 only tests if it is present.

    real, intent(in):: Dt

    ! implicit2 may change its time step
    real:: DtIn
    integer:: i
    !--------------------------------------------------------------------------
    call to_lines
    do i = iFirst, iLast
       ! Mirror images beyond mu = -1 and 1. Beyond the ends in s f stays 0:
       ! no inflow, free outflow
       Line_GI(:,0,i)     = Line_GI(:,1,i)
       Line_GI(:,-1,i)    = Line_GI(:,2,i)
       Line_GI(:,nMu+1,i) = Line_GI(:,nMu,i)
       Line_GI(:,nMu+2,i) = Line_GI(:,nMu-1,i)
       DtIn = Dt
       call implicit2(nS, nMu, Line_GI(:,:,i), VolumeLine_G, &
            Hamiltonian_NI(:,:,i), DtIn=DtIn, IsTetradiagNoUu=.true.)
       DistrMin = min(DistrMin, minval(Line_GI(1:nS,1:nMu,i)))
    end do
    IsNewBlock = .false.

  end subroutine advance_streaming
  !============================================================================
  subroutine set_wind

    ! The wind in (q = p**3/3, mu, s), where a cell has the volume
    ! dq*dmu*d(r**3/3). It makes two Poisson brackets with
    !
    !   H13 = -u*r**2*q*dmu:  advection and d ln p/dt = -2*u/(3*r),
    !   H12 = -u*q*mu*(1 - mu**2)*d(shear)/2:  how d ln p/dt depends on mu,
    !                                          and dmu/dt.
    !
    ! Here d is the difference between the faces of a cell and d(shear)/dr =
    ! r*(3*C - 1). Flux_F = u*r**2*dq*dmu is the flux in s of H13.
    !
    ! At the ends of its grid the routine explicit limits the fluxes in
    ! another way than inside. Each processor therefore solves one more cell
    ! in s at a boundary with another processor: both get the same flux
    ! through it.

    real:: Q_I(-1:nP+1), Shear_I(-1:nS+1), DlnP
    integer:: i, j, k
    !--------------------------------------------------------------------------
    iSLow = max(iSFirst - 1, 1); iSHigh = min(iSLast + 1, nS)
    if(allocated(Wind_G)) deallocate(Wind_G, VolumeWind_G, Source_C, &
         H12_N, H13_N, Flux_F)
    allocate(Wind_G(-1:nP+2,-1:nMu+2,iSLow-2:iSHigh+2), &
         VolumeWind_G(0:nP+1,0:nMu+1,iSLow-1:iSHigh+1), &
         Source_C(nP,nMu,iSLow:iSHigh), &
         H12_N(-1:nP+1,-1:nMu+1,iSLow-1:iSHigh+1), &
         H13_N(-1:nP+1,0:nMu+1,iSLow-2:iSHigh+1), &
         Flux_F(0:nP+1,0:nMu+1,iSLow-2:iSHigh+1))
    ! Nothing enters at the ends in p and in s
    Wind_G = 0.0
    DlnP = log(PMax/PMin)/nP
    do i = -1, nP + 1
       Q_I(i) = exp(3*(LnPFace_I(0) + i*DlnP))/3
    end do
    do k = iSLow - 2, iSHigh + 1
       Shear_I(k) = 1.5*RSpiral**2*log(1 + (RFace_I(k)/RSpiral)**2) &
            - 0.5*RFace_I(k)**2
       do j = 0, nMu + 1
          H13_N(:,j,k) = -Wind*RFace_I(k)**2*Q_I*DeltaMu
       end do
    end do
    Flux_F = H13_N(-1:nP,:,:) - H13_N(0:nP+1,:,:)
    do k = iSLow - 1, iSHigh + 1
       do j = 0, nMu + 1
          VolumeWind_G(:,j,k) = Volume_G(k,j)*(Q_I(0:nP+1) - Q_I(-1:nP))
       end do
       do j = -1, nMu + 1
          H12_N(:,j,k) = -0.5*Wind*(Shear_I(k) - Shear_I(k-1))*Q_I &
               *Mu_I(j)*(1 - Mu_I(j)**2)
       end do
       if(any(abs(VolumeWind_G(1:nP,1,k) - DeltaQ_I*Volume_G(k,1)) &
            > 1e-10*VolumeWind_G(1:nP,1,k))) call CON_stop( &
            'set_wind: the volumes differ from those of get_sums')
    end do

  end subroutine set_wind
  !============================================================================
  subroutine advance_wind(TypeWind, Dt)

    ! One step Dt (h) of the part TypeWind of the wind with the routine
    ! explicit of ModPoissonBracket

    character(len=*), intent(in):: TypeWind
    real, intent(in):: Dt

    ! Three planes of a neighbor; explicit may reduce its time step
    real:: Plane_III(-1:nP+2,-1:nMu+2,3), DtIn
    integer:: iLeft, iRight, nData, nCell, k
    !--------------------------------------------------------------------------
    call to_block
    Wind_G(1:nP,1:nMu,iSFirst:iSLast) = Distribution_CB(1:nP,:,2:nX,1)
    if(nProc > 1)then
       iLeft = merge(iProc - 1, MPI_PROC_NULL, iProc > 0)
       iRight = merge(iProc + 1, MPI_PROC_NULL, iProc < nProc - 1)
       nData = size(Plane_III)
       call MPI_sendrecv(Wind_G(:,:,iSLast-2:iSLast), nData, MPI_REAL, &
            iRight, 1, Plane_III, nData, MPI_REAL, iLeft, 1, &
            iComm, MPI_STATUS_IGNORE, iError)
       if(iProc > 0) Wind_G(:,:,iSFirst-3:iSFirst-1) = Plane_III
       call MPI_sendrecv(Wind_G(:,:,iSFirst:iSFirst+2), nData, MPI_REAL, &
            iLeft, 2, Plane_III, nData, MPI_REAL, iRight, 2, &
            iComm, MPI_STATUS_IGNORE, iError)
       if(iProc < nProc - 1) Wind_G(:,:,iSLast+1:iSLast+3) = Plane_III
    end if
    ! Mirror images beyond mu = -1 and 1, where H12 = 0 lets nothing through
    Wind_G(:,0,:)     = Wind_G(:,1,:)
    Wind_G(:,-1,:)    = Wind_G(:,2,:)
    Wind_G(:,nMu+1,:) = Wind_G(:,nMu,:)
    Wind_G(:,nMu+2,:) = Wind_G(:,nMu-1,:)
    DtIn = Dt
    nCell = iSHigh - iSLow + 1
    select case(TypeWind)
    case('advection')
       ! At fixed p and mu this phase flow has a divergence. The routine
       ! makes the advection of f; the dilution -f*div(u)*Dt is added here,
       ! so that the number of protons is conserved
       call explicit(nP, nMu, nCell, Wind_G, VolumeWind_G, Source_C, &
            dHamiltonian03_FZ=Flux_F, DtIn=DtIn)
       do k = iSFirst, iSLast
          Source_C(:,:,k) = Source_C(:,:,k) - Dt*Wind_G(1:nP,1:nMu,k) &
               *(Flux_F(1:nP,1:nMu,k) - Flux_F(1:nP,1:nMu,k-1)) &
               /VolumeWind_G(1:nP,1:nMu,k)
       end do
    case('isotropic')
       call explicit(nP, nMu, nCell, Wind_G, VolumeWind_G, Source_C, &
            Hamiltonian13_N=H13_N, DtIn=DtIn)
    case('full')
       call explicit(nP, nMu, nCell, Wind_G, VolumeWind_G, Source_C, &
            Hamiltonian12_N=H12_N, Hamiltonian13_N=H13_N, DtIn=DtIn)
    case default
       call CON_stop('advance_wind: unknown part of the wind '//TypeWind)
    end select
    if(DtIn < Dt) call CON_stop('advance_wind: explicit reduced Dt')
    Distribution_CB(1:nP,:,2:nX,1) = Distribution_CB(1:nP,:,2:nX,1) &
         + Source_C(:,:,iSFirst:iSLast)
    DistrMin = min(DistrMin, minval(Distribution_CB(1:nP,:,2:nX,1)))
    IsNewLine = .false.

  end subroutine advance_wind
  !============================================================================
  subroutine set_scattering

    ! Sets up M-FLAMPA for scatter_distribution on this processor:
    ! - the units and the momentum grid. Cell iP of M-FLAMPA has its center
    !   at p_inj*exp(iP*dLogP); the energies (keV) of the injection and of the
    !   maximum below give the cells of set_momentum_grid (checked to 1e-4
    !   in ln p, because the physical constants differ slightly);
    ! - the mean free path: M-FLAMPA reads #USEFIXEDMFPUPSTREAM from a file
    !   that is written here and deleted after reading;
    ! - one field line: first a node at r = 0.01 au, the "shock" of
    !   set_diffusion_coef, then the cells iSFirst to iSLast. Beyond 1.1*r of
    !   the shock, at all cells, the fixed mean free path replaces that of
    !   the turbulence (which needs waves > 0: 1 J/m**3 here);
    ! - the coefficient lambda_mumu of these nodes.

    use ModConst, ONLY: cAu, cMu, cAtomicMass, cProtonMass, cLightSpeed
    use ModIoUnit, ONLY: UnitTmp_
    use ModReadParam, ONLY: read_file, read_init, read_line, &
         read_command, n_line_read, lStringLine, read_echo_set
    use ModUtilities, ONLY: open_file, close_file
    use SP_ModSize, ONLY: nVertexMax
    use SP_ModGrid, ONLY: nLine, MhData_VIB, State_VIB, LagrID_, nMhData, &
         nVar, R_, Wave1_, Wave2_
    use SP_ModUnit, ONLY: init_unit => init, Io2Si_V, UnitX_
    use SP_ModDistribution, ONLY: init_dist => init, EnergyInjIo, &
         EnergyMaxIo, MomentumInjSi, SpeedSi_G, Momentum_G
    use SP_ModDiffusion, ONLY: read_param_diffusion => read_param, &
         set_diffusion_coef

    character(len=*), parameter:: NameParamFile = 'test_scatter_PARAM.in'
    character(len=*), parameter:: StringTab = char(9)//char(9)//char(9)
    character(len=lStringLine):: NameCommand
    real:: BSi_I(nX), dLogP, LnP
    integer:: iP, k
    character(len=*), parameter:: NameSub = 'set_scattering'
    !--------------------------------------------------------------------------
    dLogP = log(PMax/PMin)/nP
    EnergyInjIo = 1000*kinetic(PMin*exp(-0.5*dLogP))
    EnergyMaxIo = 1000*kinetic(PMax*exp(-0.5*dLogP))
    call init_unit
    ! init_dist allocates Distribution_CB, here for no lines
    if(allocated(Distribution_CB)) deallocate(Distribution_CB)
    nLine = 0
    call init_dist
    do iP = 1, nP
       LnP = log(MomentumInjSi*Momentum_G(iP) &
            /(cProtonMass*cLightSpeed*p10))
       if(abs(LnP - 0.5*(LnPFace_I(iP-1) + LnPFace_I(iP))) > 1e-4) &
            call CON_stop(NameSub// &
            ': the cells in p differ from set_momentum_grid')
    end do

    if(iProc == 0)then
       call open_file(File=NameParamFile, NameCaller=NameSub)
       write(UnitTmp_,'(a)') '#USEFIXEDMFPUPSTREAM'
       write(UnitTmp_,'(a)') 'T'//StringTab//'UseFixedMeanFreePathUpstream'
       write(UnitTmp_,'(es22.15,a)') Lambda0_I(iPath), &
            StringTab//'MeanFreePath0InAu'
       call close_file(NameCaller=NameSub)
    end if
    call read_file(NameParamFile, iComm, IsVerbose=.false.)
    call read_echo_set(.false.)
    if(iProc == 0)then
       call open_file(File=NameParamFile, Status='old', NameCaller=NameSub)
       call close_file(Status='delete', NameCaller=NameSub)
    end if
    call read_init(nLineIn=n_line_read())
    do
       if(.not.read_line()) EXIT
       if(read_command(NameCommand)) call read_param_diffusion(NameCommand)
    end do

    ! The floor of D_mumu acts on the faces with v*|mu| < 10*V_A
    if(minval(SpeedSi_G(1:nP))*DeltaMu &
         < 10*BPlasmaSi/sqrt(cMu*nPlasmaSi*cAtomicMass)) &
         call CON_stop(NameSub//': the floor of D_mumu would act beyond'// &
         ' mu = 0 (V_A too large)')
    if(nX > nVertexMax) call CON_stop(NameSub//': nVertexMax < nS + 1')
    allocate(MhData_VIB(LagrID_:nMhData,nX,1), &
         State_VIB(nMhData+1:nVar,nX,1))
    MhData_VIB = 0.0; State_VIB = 0.0
    MhData_VIB(Wave1_:Wave2_,:,1) = 1.0
    State_VIB(R_,1,1) = 0.01*cAu/Io2Si_V(UnitX_)
    do k = iSFirst, iSLast
       State_VIB(R_,k-iSFirst+2,1) = radius(SCell_I(k))*cAu/Io2Si_V(UnitX_)
    end do
    BSi_I = BPlasmaSi
    call set_diffusion_coef(1, nX, 1, BSi_I)
    deallocate(MhData_VIB, State_VIB)

  end subroutine set_scattering
  !============================================================================
  subroutine advance_scattering(Dt)

    ! One step Dt (h) of scattering: one implicit (backward Euler) step in
    ! mu for each cell in (s, p). Without flux at mu = -1 and 1 it keeps the
    ! sum of f over mu; f stays >= 0 for any Dt; first order in time.

    use SP_ModDiffusion, ONLY: scatter_distribution

    real, intent(in):: Dt

    ! Number density (m**-3) and B (T) at the nodes, for V_A
    real:: nSi_I(nX), BSi_I(nX)
    !--------------------------------------------------------------------------
    call to_block
    nSi_I = nPlasmaSi; BSi_I = BPlasmaSi
    call scatter_distribution(1, nX, nSi_I, BSi_I, 3600*Dt)
    DistrMin = min(DistrMin, minval(Distribution_CB(iPMin:iPMax,:,2:nX,1)))
    IsNewLine = .false.

  end subroutine advance_scattering
  !============================================================================
  subroutine set_reference(Run, iSample, nRef)

    ! The nRef reference solutions of the run at the sample iSample, in the
    ! block of s (Ref_CI):
    !   streaming  the exact f in the uniform tube
    !   focusing   the exact f on the Parker spiral
    !   modes      three solutions of scattering alone (set_modes)
    !   wind       the exact f of the wind
    !   paths      the exact f of streaming without focusing in the wind
    !   self       none; its f at the end is kept for finest
    !   finest     the f that was kept, at the end
    !   none       none
    ! At t = 0 an exact f is f itself (that of the modes too, to round-off).

    type(RunType), intent(in):: Run
    integer, intent(in):: iSample
    integer, intent(out):: nRef

    logical:: IsEnd
    !--------------------------------------------------------------------------
    IsEnd = iSample == Run%nSample
    nRef = 0
    select case(Run%TypeRef)
    case('none')
       ! Nothing to compare with
    case('self')
       if(IsEnd) Ref_CI(:,:,:,1) = Distribution_CB(iPMin:iPMax,:,2:nX,1)
    case('finest')
       if(IsEnd) nRef = 1
    case('modes')
       nRef = 3
       call set_exact_scattering(Run%Time_I(iSample))
    case default
       nRef = 1
       if(iSample == 0)then
          Ref_CI(:,:,:,1) = Distribution_CB(iPMin:iPMax,:,2:nX,1)
       elseif(Run%TypeRef == 'streaming')then
          call set_exact_streaming(Run%Time_I(iSample))
       elseif(Run%TypeRef == 'focusing')then
          Ref_CI(:,:,:,1) = ExactFocus_CI(:,:,:,iSample)
       elseif(Run%TypeRef == 'wind')then
          call set_exact_wind(Run%Time_I(iSample))
       elseif(Run%TypeRef == 'paths')then
          call set_exact_paths(Run%Time_I(iSample), Run%TypeWind)
       else
          call CON_stop('set_reference: unknown reference '//Run%TypeRef)
       end if
    end select

  end subroutine set_reference
  !============================================================================
  subroutine set_exact_streaming(Time)

    ! The exact f in the uniform tube at Time (h), f0(s - mu*v*Time, p, mu)
    ! with f0 = 0 below SMin, averaged over each cell: Gauss-Legendre rules
    ! in ln p and in mu, the error function in s

    real, intent(in):: Time

    real:: p_I(nGaussP), WeightP_I(nGaussP), x_I(nGaussMu), w_I(nGaussMu)
    real:: Erf_I(iSFirst-1:iSLast), Weight, v, Mu, Shift
    integer:: iP, j, k, l, m
    !--------------------------------------------------------------------------
    call gauss_legendre(nGaussMu, x_I, w_I)
    Ref_CI = 0.0
    do iP = iPMin, iPMax
       call get_p_nodes(iP, nGaussP, p_I, WeightP_I)
       do l = 1, nGaussP
          Weight = WeightP_I(l)*spectrum(p_I(l))
          if(Weight <= 0.0) CYCLE
          v = speed(p_I(l))
          do j = 1, nMu; do m = 1, nGaussMu
             Mu = MuCell_I(j) + 0.5*DeltaMu*x_I(m)
             Shift = v*Mu*Time
             do k = iSFirst - 1, iSLast
                Erf_I(k) = erf((max(SFace_I(k) - Shift, SMin) - sRelease) &
                     /(sqrt(2.0)*Sigma))
             end do
             Ref_CI(iP,j,:,1) = Ref_CI(iP,j,:,1) + Weight*0.5*w_I(m) &
                  *(1 + Tilt*Mu)*(Erf_I(iSFirst:iSLast) &
                  - Erf_I(iSFirst-1:iSLast-1))
          end do; end do
       end do
    end do
    Ref_CI = Ref_CI*sqrt(0.5*cPi)*Sigma/DeltaS

  end subroutine set_exact_streaming
  !============================================================================
  subroutine set_exact_focusing(Time_I)

    ! ExactFocus_CI: the exact f on the Parker spiral at the four times
    ! Time_I (h), averaged over the cells. It is found again only if the
    ! cells in mu or the times have changed.
    !
    ! f is constant on ds/dt = mu*v, dmu/dt = (1 - mu**2)*v/(2*L), and this
    ! flow keeps the phase volume dmu*ds/B (Liouville). So the number of
    ! protons in a cell is that of f0 in the part of phase space that the
    ! flow takes into the cell. The paths depend on v only through their
    ! length v*t: one set of paths serves all momenta. Parcels of f0 are
    ! followed forward:
    ! - the parcels are the points of a Fibonacci lattice, uniform in mu and
    !   distributed as the pulse in s (from SMin to s0 + 8*sigma). Each has
    !   the weight (1 + 0.6*mu)/B;
    ! - they move in steps of DeltaLength in v*t (advance_parcel), and leave
    !   when they reach an end of the line;
    ! - after each step their weights are added in the cells in (mu, s). Each
    !   Gauss node in ln p at each time takes these sums interpolated to its
    !   path length;
    ! - the result is scaled to the number of protons of the initial f.
    ! The weights are whole multiples of a quantum (this changes them by
    ! less than 1e-6), so their sums are exact in any order and do not
    ! depend on the number of processors, which share the parcels.
    !
    ! Ten times more parcels change L1 of the fast runs by up to 0.4% and
    ! L1_s by less than 0.1%, half the step DeltaLength L1 by less than 0.1%
    ! and L1_s by up to 0.43%. Paths followed backward from nodes in each
    ! cell would fail: at 1 h the beam is narrower than one cell in mu.

    real, intent(in):: Time_I(4)

    ! The least number of parcels, fast and full
    integer, parameter:: nParcelFast = 300000, nParcelFull = 2000000
    ! Nodes in ln p, their weights and speeds
    real:: p_I(nGaussP), Weight_II(nGaussP,iPMin:iPMax), &
         Speed_II(nGaussP,iPMin:iPMax)
    ! The parcels of this processor: r, mu, weight in quanta, and whether
    ! they are on the line
    real, allocatable:: RParcel_I(:), MuParcel_I(:), WeightParcel_I(:)
    logical, allocatable:: IsOn_I(:)
    ! Sums of the weights in the cells after this step and the one before
    real:: Sum_C(nMu,nS), SumOld_C(nMu,nS)
    real:: Low, High, Quantum, SumWeight, Frac, TimeStart
    integer:: nParcel, nBefore, nNext, nLevel, iLevel, n1, n2, n
    integer:: iTime, iP, j, k, l
    !--------------------------------------------------------------------------
    if(allocated(ExactFocus_CI))then
       if(size(ExactFocus_CI, 2) == nMu .and. &
            all(abs(TimeExact_I - Time_I) <= 1e-12*tFinal)) RETURN
       deallocate(ExactFocus_CI)
    end if
    TimeStart = MPI_wtime()
    TimeExact_I = Time_I
    allocate(ExactFocus_CI(iPMin:iPMax,nMu,iSFirst:iSLast,4))
    ExactFocus_CI = 0.0
    do iP = iPMin, iPMax
       call get_p_nodes(iP, nGaussP, p_I, Weight_II(:,iP))
       do l = 1, nGaussP
          Weight_II(l,iP) = Weight_II(l,iP)*spectrum(p_I(l))
          Speed_II(l,iP) = speed(p_I(l))
       end do
    end do
    nLevel = ceiling(Speed_II(nGaussP,iPMax)*maxval(Time_I)/DeltaLength)
    ! The number of parcels is a Fibonacci number, nBefore the one before it
    nParcel = 1; nBefore = 1
    do while(nParcel < merge(nParcelFull, nParcelFast, IsFull))
       nNext = nParcel + nBefore; nBefore = nParcel; nParcel = nNext
    end do
    ! The normal distribution function at the ends of the release
    Low = 0.5*erfc((sRelease - SMin)/(sqrt(2.0)*Sigma))
    High = 0.5*erfc(-8/sqrt(2.0))
    ! Each weight is below 2**50/nParcel quanta
    Quantum = nParcel*(1 + Tilt)*tube(radius(sRelease + 8*Sigma))/2.0**50
    n1 = (iProc*nParcel)/nProc
    n2 = ((iProc + 1)*nParcel)/nProc - 1
    allocate(RParcel_I(n1:n2), MuParcel_I(n1:n2), WeightParcel_I(n1:n2), &
         IsOn_I(n1:n2))
    do n = n1, n2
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
          SumOld_C = Sum_C
          do n = n1, n2
             if(.not.IsOn_I(n)) CYCLE
             call advance_parcel(RParcel_I(n), MuParcel_I(n))
             IsOn_I(n) = RParcel_I(n) > RFace_I(0) .and. &
                  RParcel_I(n) < RFace_I(nS)
          end do
       end if
       Sum_C = 0.0
       do n = n1, n2
          if(.not.IsOn_I(n)) CYCLE
          j = min(nMu, int((MuParcel_I(n) + 1)/DeltaMu) + 1)
          k = min(nS, max(1, int((arc(RParcel_I(n)) - SMin)/DeltaS) + 1))
          Sum_C(j,k) = Sum_C(j,k) + WeightParcel_I(n)
       end do
       call MPI_allreduce(MPI_IN_PLACE, Sum_C, nS*nMu, MPI_REAL, MPI_SUM, &
            iComm, iError)
       if(iLevel == 0) CYCLE
       ! The nodes with path lengths between this level and the one before
       do iP = iPMin, iPMax; do l = 1, nGaussP; do iTime = 1, 4
          Frac = Speed_II(l,iP)*Time_I(iTime)/DeltaLength - (iLevel - 1)
          if(Frac <= 0.0 .or. Frac > 1.0 .or. Weight_II(l,iP) <= 0.0) CYCLE
          ExactFocus_CI(iP,:,:,iTime) = ExactFocus_CI(iP,:,:,iTime) &
               + Weight_II(l,iP)*((1 - Frac)*SumOld_C(:,iSFirst:iSLast) &
               + Frac*Sum_C(:,iSFirst:iSLast))
       end do; end do; end do
    end do
    ! The initial f has 2*sum(int(ds/B)*Pulse) protons per S*d(p**3/3)*ds
    do k = iSFirst, iSLast
       ExactFocus_CI(:,:,k,:) = ExactFocus_CI(:,:,k,:) &
            *(2*sum(RelVolume_I(1:nS)*Pulse_I)/SumWeight) &
            /(DeltaMu*RelVolume_I(k))
    end do
    if(iProc == 0) write(*,'(a,i0,a,i0,a,f6.1,a)') ' exact f: ', nParcel, &
         ' parcels, ', nLevel, ' steps in v*t,', MPI_wtime() - TimeStart, ' s'

  end subroutine set_exact_focusing
  !============================================================================
  subroutine advance_parcel(r, Mu)

    ! One step DeltaLength in the path length l = v*t of a parcel at r with
    ! the pitch-angle cosine Mu, by the classical Runge-Kutta method, for
    !   dr/dl = mu*cos(psi),
    !   dmu/dl = (1 - mu**2)*cos(psi)*(1 + cos(psi)**2)/(2*r)

    real, intent(inout):: r, Mu

    real:: rStage, MuStage, CosPsi, DrDl, DMuDl, SumR, SumMu
    integer:: i
    !--------------------------------------------------------------------------
    DrDl = 0.0; DMuDl = 0.0; SumR = 0.0; SumMu = 0.0
    do i = 1, 4
       rStage = r + StepRk_I(i)*DeltaLength*DrDl
       MuStage = Mu + StepRk_I(i)*DeltaLength*DMuDl
       CosPsi = 1/secant(rStage)
       DrDl = MuStage*CosPsi
       DMuDl = 0.5*(1 - MuStage**2)*CosPsi*(1 + CosPsi**2)/rStage
       SumR = SumR + WeightRk_I(i)*DrDl
       SumMu = SumMu + WeightRk_I(i)*DMuDl
    end do
    r = r + DeltaLength*SumR/6
    Mu = max(-1.0, min(1.0, Mu + DeltaLength*SumMu/6))

  end subroutine advance_parcel
  !============================================================================
  subroutine set_modes

    ! Three solutions of scattering alone. In a cell in (s, p) let fIso be
    ! the average of f over mu, g = f/fIso - 1 and tau = Rate*t. Then
    !
    !   dg/dtau = d/dmu(Phi*dg/dmu),   Phi = (1 - z**2)*z**(2/3),
    !   z = max(|mu|, MuFloor),
    !
    ! without flux at mu = -1 and 1. g = 0.6*mu at t = 0 is odd and Phi is
    ! even, so g stays odd: n cells of the width dmu in mu > 0 are enough,
    ! with g = 0 at mu = 0. On them the operator is a symmetric tridiagonal
    ! matrix; with its eigenvalues Rate_k and eigenvectors V_k
    !
    !   g = sum_k Coef_k*exp(-Rate_k*tau)*V_k,   Coef_k = V_k.g(t=0).
    !
    ! Mode_I has these for
    ! 1. the exact f, on cells 25 times finer than those of the test and then
    !    averaged over them (its errors in L1 and A1 are below 4e-6);
    ! 2. fSemi, on the cells of the test: the scheme with an exact step in
    !    time. f - fSemi is the error of the time step, and fSemi minus the
    !    exact f that of the cells in mu;
    ! 3. the exact f with the D_mumu of the report: another floor, and the
    !    rate v/lambda_mumu averaged over the cell in p.

    use SP_ModDistribution, ONLY: SpeedSi_G, Momentum_G
    use SP_ModDiffusion, ONLY: CoefLambdaMuMu_II

    integer, parameter:: nFine_I(3) = [25, 1, 25]
    ! Phi at the faces, the diagonal of the matrix, g(t=0), the eigenvectors
    real, allocatable:: Phi_I(:), Diag_I(:), Init_I(:), Vector_II(:,:)
    real:: p_I(nGaussP0), Weight_I(nGaussP0), dMu, MuFloor, z, RateReport
    integer:: iRef, nHalf, nFine, n, i, iP, k, l
    !--------------------------------------------------------------------------
    nHalf = nMu/2
    do iRef = 1, 3
       nFine = nFine_I(iRef)
       MuFloor = merge(MuFloorReport, DeltaMu, iRef == 3)
       n = nHalf*nFine
       dMu = DeltaMu/nFine
       allocate(Phi_I(0:n), Diag_I(n), Init_I(n), Vector_II(n,n))
       do i = 0, n - 1
          z = max(i*dMu, MuFloor)
          Phi_I(i) = (1 - z**2)*z**(2.0/3.0)
       end do
       Phi_I(n) = 0.0
       do i = 1, n
          Diag_I(i) = (Phi_I(i-1) + Phi_I(i))/dMu**2
          Init_I(i) = Tilt*(i - 0.5)*dMu
       end do
       ! The cell beyond mu = 0 has -g: this face counts twice
       Diag_I(1) = (2*Phi_I(0) + Phi_I(1))/dMu**2
       associate(Mode => Mode_I(iRef))
         if(allocated(Mode%Rate_I)) &
              deallocate(Mode%Rate_I, Mode%Coef_I, Mode%Avg_II)
         allocate(Mode%Rate_I(n), Mode%Coef_I(n), Mode%Avg_II(nHalf,n))
         call eigen_tridiag(n, Diag_I, -Phi_I(1:n-1)/dMu**2, &
              Mode%Rate_I, Vector_II)
         Mode%Coef_I = matmul(Init_I, Vector_II)
         do i = 1, n
            Mode%Avg_II(:,i) = &
                 sum(reshape(Vector_II(:,i), [nFine, nHalf]), DIM=1)/nFine
         end do
       end associate
       deallocate(Phi_I, Diag_I, Init_I, Vector_II)
    end do
    ! The rates of D_mumu (1/s): that of scatter_distribution for 1 and 2
    if(allocated(RateScatter_III)) deallocate(RateScatter_III)
    allocate(RateScatter_III(3,iPMin:iPMax,iSFirst:iSLast))
    do iP = iPMin, iPMax
       call get_p_nodes(iP, nGaussP0, p_I, Weight_I)
       RateReport = 0.0
       do l = 1, nGaussP0
          RateReport = RateReport + Weight_I(l)*speed(p_I(l)) &
               *(cRestMeV*p10*p_I(l)/1000)**(-1.0/3)
       end do
       do k = iSFirst, iSLast
          RateScatter_III(1:2,iP,k) = SpeedSi_G(iP) &
               /(CoefLambdaMuMu_II(k-iSFirst+2,iP)*Momentum_G(iP))
          RateScatter_III(3,iP,k) = RateReport*27/(14*Lambda0_I(iPath)) &
               /(3600*radius(SCell_I(k)))
       end do
    end do

  end subroutine set_modes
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
  subroutine set_exact_scattering(Time)

    ! The three solutions of set_modes at Time (h): S*G + cFloor + S*G*g,
    ! with the averages S and G of the spectrum and of the pulse. Of the
    ! third only A1 is needed: it is S*G*g alone, so that a small A1 is not
    ! lost in the round-off of the isotropic part.

    real, intent(in):: Time

    ! Left out: modes that have decayed by more than exp(-200), and cells
    ! with S*G < 1e-100, far below cFloor, where products could underflow
    real, parameter:: ExpCutMode = 200.0, AmplitudeMin = 1e-100
    real:: Aniso_I(nMu/2), Amplitude, DistrIso, Tau
    integer:: nHalf, iRef, iMode, iP, k
    !--------------------------------------------------------------------------
    nHalf = nMu/2
    do k = iSFirst, iSLast; do iP = iPMin, iPMax
       Amplitude = 0.0
       if(min(Spectrum_I(iP), Pulse_I(k)) > AmplitudeMin) &
            Amplitude = Spectrum_I(iP)*Pulse_I(k)
       do iRef = 1, 3
          DistrIso = merge(0.0, Amplitude + cFloor, iRef == 3)
          Aniso_I = 0.0
          if(Amplitude > AmplitudeMin)then
             Tau = 3600*Time*RateScatter_III(iRef,iP,k)
             associate(Mode => Mode_I(iRef))
               do iMode = 1, size(Mode%Rate_I)
                  if(Mode%Rate_I(iMode)*Tau > ExpCutMode) EXIT
                  Aniso_I = Aniso_I + Mode%Coef_I(iMode) &
                       *exp(-Mode%Rate_I(iMode)*Tau)*Mode%Avg_II(:,iMode)
               end do
             end associate
          end if
          Ref_CI(iP,nHalf+1:nMu,k,iRef) = DistrIso + Amplitude*Aniso_I
          Ref_CI(iP,nHalf:1:-1,k,iRef)  = DistrIso - Amplitude*Aniso_I
       end do
    end do; end do

  end subroutine set_exact_scattering
  !============================================================================
  subroutine set_exact_wind(Time)

    ! The exact f of the wind at Time (h), averaged over the cells with six
    ! Gauss nodes in each of s, mu and ln p. Every node is traced back to
    ! the release at r0 = r - u*Time. A plasma element grows in length by
    ! aPar = sec(psi)/sec(psi0) and in width by aPerp = (r/r0)/sqrt(aPar);
    ! aPar*p_parallel and aPerp*p_perp are constant. So p0 = p*Scale, mu0 =
    ! aPar*mu/Scale and f = f0(s(r0),p0,mu0): f itself is constant, there is
    ! no Jacobian. Nothing enters at the inner end. The tails of the pulse
    ! below exp(-80) and of S below 1e-200 are left out (no underflow).

    real, intent(in):: Time

    integer, parameter:: n = 6
    real:: x_I(n), w_I(n), p_II(n,nP), WeightP_II(n,nP)
    real:: r, r0, aPar, aPerp2, Arg, Pulse, Mu, Scale, Weight, SpectrumP
    integer:: iP, j, k, h, l, m
    !--------------------------------------------------------------------------
    call gauss_legendre(n, x_I, w_I)
    do iP = 1, nP
       call get_p_nodes(iP, n, p_II(:,iP), WeightP_II(:,iP))
    end do
    Ref_CI = 0.0
    do k = iSFirst, iSLast; do h = 1, n
       r = radius(SCell_I(k) + 0.5*DeltaS*x_I(h))
       r0 = r - Wind*Time
       if(r0 <= RFace_I(0)) CYCLE
       Arg = 0.5*((arc(r0) - sRelease)/Sigma)**2
       if(Arg > 80.0) CYCLE
       Pulse = 0.5*w_I(h)*tube(r)/RelVolume_I(k)*exp(-Arg)
       aPar = secant(r)/secant(r0)
       aPerp2 = (r/r0)**2/aPar
       do j = 1, nMu; do m = 1, n
          Mu = MuCell_I(j) + 0.5*DeltaMu*x_I(m)
          Scale = sqrt((aPar*Mu)**2 + aPerp2*(1 - Mu**2))
          Weight = 0.5*w_I(m)*Pulse*(1 + Tilt*aPar*Mu/Scale)
          do iP = 1, nP
             if(p_II(n,iP)*Scale <= exp(-WidthLnP)) CYCLE
             if(p_II(1,iP)*Scale >= exp(WidthLnP)) EXIT
             do l = 1, n
                SpectrumP = spectrum(p_II(l,iP)*Scale)
                if(SpectrumP < 1e-200) CYCLE
                Ref_CI(iP,j,k,1) = Ref_CI(iP,j,k,1) &
                     + Weight*WeightP_II(l,iP)*SpectrumP
             end do
          end do
       end do; end do
    end do; end do

  end subroutine set_exact_wind
  !============================================================================
  subroutine set_exact_paths(Time, TypeWind)

    ! The exact f of streaming without focusing with the part TypeWind of
    ! the wind at Time (h), averaged over the cells: Gauss nodes in s, mu and
    ! ln p, each traced back to the release (f_on_path). In the full size
    ! the pulse is sheared by 3*sigma across a cell in mu, which takes more
    ! nodes. More nodes and shorter steps change N, E and A1 by less than
    ! 1e-6 of their values and L1 by less than 0.1%.

    real, intent(in):: Time
    character(len=*), intent(in):: TypeWind

    integer, parameter:: nNodeP = 3
    real:: p_II(nNodeP,nP), WeightP_II(nNodeP,nP)
    real, allocatable:: x_I(:), w_I(:)
    real:: s, r, Mu, WeightS, Weight, LnPMin, Reach
    integer:: nNode, iP, j, k, h, l, m
    !--------------------------------------------------------------------------
    nNode = merge(4, 2, IsFull)
    allocate(x_I(nNode), w_I(nNode))
    call gauss_legendre(nNode, x_I, w_I)
    do iP = 1, nP
       call get_p_nodes(iP, nNodeP, p_II(:,iP), WeightP_II(:,iP))
    end do
    ! Left out: cells in p that the wind cannot reach from the pulse, and
    ! nodes farther from it than 8*sigma and a margin for the wind
    LnPMin = -WidthLnP - Wind*Time/RFace_I(0)
    Reach = 8*Sigma + 5*Wind*Time
    Ref_CI = 0.0
    do k = iSFirst, iSLast; do h = 1, nNode
       s = SCell_I(k) + 0.5*DeltaS*x_I(h)
       r = radius(s)
       WeightS = 0.5*w_I(h)*tube(r)/RelVolume_I(k)
       do j = 1, nMu; do m = 1, nNode
          Mu = MuCell_I(j) + 0.5*DeltaMu*x_I(m)
          Weight = 0.5*w_I(m)*WeightS
          do iP = 1, nP
             if(LnPFace_I(iP) < LnPMin) CYCLE
             if(LnPFace_I(iP-1) > WidthLnP) EXIT
             do l = 1, nNodeP
                if(abs(s - Mu*speed(p_II(l,iP))*Time - sRelease) > Reach) &
                     CYCLE
                Ref_CI(iP,j,k,1) = Ref_CI(iP,j,k,1) + Weight*WeightP_II(l,iP) &
                     *f_on_path(r, p_II(l,iP), Mu, Time, TypeWind)
             end do
          end do
       end do; end do
    end do; end do

  end subroutine set_exact_paths
  !============================================================================
  real function f_on_path(r, p, Mu, Time, TypeWind)

    ! The exact f of streaming without focusing with the part TypeWind of
    ! the wind at (r,p,mu) and Time (h). The path of the proton,
    !
    !   dr/dt = mu*v*cos(psi) + u,   d ln p/dt and dmu/dt of the wind,
    !
    ! is followed back to the release by the classical Runge-Kutta method. f
    ! is constant on it; only the advection alone dilutes f, d ln f/dt =
    ! -div(u) = -2*u/r. A path from an end of the line has f = 0. As in
    ! set_exact_wind the far tails are left out (no underflow).

    real, intent(in):: r, p, Mu, Time
    character(len=*), intent(in):: TypeWind

    ! r, ln p, mu and ln f on the path, and their rates
    real:: State_V(4), Stage_V(4), Rate_V(4), Sum_V(4)
    real:: TimeLeft, Dt, rPath, MuPath, Cos2, Arg, SpectrumP
    integer:: i
    !--------------------------------------------------------------------------
    f_on_path = 0.0
    State_V = [r, log(p), Mu, 0.0]
    TimeLeft = Time
    do while(TimeLeft > 0.0)
       ! The rates change on the scale of r: steps of at most a fifth of it
       Dt = min(TimeLeft, 0.2*State_V(1)/(speed(p) + Wind))
       Rate_V = 0.0; Sum_V = 0.0
       do i = 1, 4
          Stage_V = State_V - StepRk_I(i)*Dt*Rate_V
          rPath = Stage_V(1); MuPath = Stage_V(3)
          Cos2 = 1/secant(rPath)**2
          Rate_V = 0.0
          Rate_V(1) = MuPath*speed(exp(Stage_V(2)))*sqrt(Cos2)
          if(TypeWind /= 'none') Rate_V(1) = Rate_V(1) + Wind
          select case(TypeWind)
          case('advection')
             Rate_V(4) = -2*Wind/rPath
          case('isotropic')
             Rate_V(2) = -2*Wind/(3*rPath)
          case('full')
             Rate_V(2) = -Wind/rPath*(0.5*(1 - MuPath**2)*(1 + Cos2) &
                  + MuPath**2*(1 - Cos2))
             Rate_V(3) = 0.5*Wind/rPath*MuPath*(1 - MuPath**2)*(3*Cos2 - 1)
          end select
          Sum_V = Sum_V + WeightRk_I(i)*Rate_V
       end do
       State_V = State_V - Dt*Sum_V/6
       TimeLeft = TimeLeft - Dt
       if(State_V(1) <= RFace_I(0) .or. State_V(1) >= RFace_I(nS)) RETURN
    end do
    SpectrumP = spectrum(exp(State_V(2)))
    Arg = 0.5*((arc(State_V(1)) - sRelease)/Sigma)**2
    if(SpectrumP < 1e-200 .or. Arg > 80.0) RETURN
    ! State_V(4) is ln f at the release minus ln f at Time
    f_on_path = SpectrumP*(1 + Tilt*State_V(3))*exp(-Arg - State_V(4))

  end function f_on_path
  !============================================================================
  real function exact_energy(Time)

    ! The mean energy of the protons of the release after the time Time (h)
    ! in the wind, relative to that at t = 0. Unlike a sum over the grid it
    ! has those that have cooled below PMin: the protons are followed
    ! forward from Gauss nodes (3 in s and in ln p, 4 in mu per cell).

    real, intent(in):: Time

    real:: x_I(3), w_I(3), xMu_I(4), wMu_I(4), p_II(3,nP), WeightP_II(3,nP)
    real:: s, r, r0, Mu, aPar, Scale, WeightS, Weight, Energy, Energy0
    integer:: iP, j, k, h, l, m
    !--------------------------------------------------------------------------
    call gauss_legendre(3, x_I, w_I)
    call gauss_legendre(4, xMu_I, wMu_I)
    do iP = 1, nP
       call get_p_nodes(iP, 3, p_II(:,iP), WeightP_II(:,iP))
       do l = 1, 3
          WeightP_II(l,iP) = &
               WeightP_II(l,iP)*DeltaQ_I(iP)*spectrum(p_II(l,iP))
       end do
    end do
    Energy = 0.0; Energy0 = 0.0
    do k = 1, nS
       if(SFace_I(k-1) > sRelease + 9*Sigma) EXIT
       do h = 1, 3
          s = SCell_I(k) + 0.5*DeltaS*x_I(h)
          r0 = radius(s); r = r0 + Wind*Time
          WeightS = w_I(h)*tube(r0)*exp(-0.5*((s - sRelease)/Sigma)**2)
          aPar = secant(r)/secant(r0)
          do j = 1, nMu; do m = 1, 4
             Mu = MuCell_I(j) + 0.5*DeltaMu*xMu_I(m)
             Scale = sqrt((Mu/aPar)**2 + (1 - Mu**2)*aPar*(r0/r)**2)
             Weight = WeightS*wMu_I(m)*(1 + Tilt*Mu)
             do iP = 1, nP
                if(Spectrum_I(iP) <= 0.0) CYCLE
                do l = 1, 3
                   Energy0 = Energy0 &
                        + Weight*WeightP_II(l,iP)*kinetic(p_II(l,iP))
                   Energy = Energy &
                        + Weight*WeightP_II(l,iP)*kinetic(p_II(l,iP)*Scale)
                end do
             end do
          end do; end do
       end do
    end do
    exact_energy = Energy/Energy0

  end function exact_energy
  !============================================================================
  subroutine get_sums(Run, iSample)

    ! The results of the run at the sample iSample (see N_ to L1t_) and
    ! its profiles in s, mu and p, on processor 0. With the volumes
    ! d(p**3/3)*dmu*int(ds/B) of the cells, each processor adds the protons
    ! of f and of the references over p and mu in its cells in s. Processor 0
    ! adds these sums in the order of s, for any number of processors.

    type(RunType), intent(inout):: Run
    integer, intent(in):: iSample

    ! Rows of Sum_VII: the protons, their energy and mu, the protons of
    ! |f - fRef|, and f of 10 MeV in the last cell in mu; after them the
    ! protons in each cell in mu, and in each cell in p
    integer, parameter:: Protons_ = 1, Energy_ = 2, Mu_ = 3, Abs_ = 4, &
         Band_ = 5
    integer:: iMu0, iP0
    ! Of f (0) and of the references (from 1 on): the sums of each cell in s
    ! and of all of them
    real, allocatable:: Sum_VII(:,:,:), Total_VI(:,:)
    ! Volumes, protons of f, and protons of f or fRef in the cells in p
    real:: Volume_I(iPMin:iPMax), Distr_I(iPMin:iPMax), Part_I(iPMin:iPMax)
    ! dN/N0 per cell in s, mu and p, of f (0) and of fRef (1)
    real:: DistS_VI(0:1,nS), DistMu_VI(0:1,nMu), DistP_VI(0:1,nP)
    real:: Protons
    integer:: nRef, iRef, iX, j, k
    !--------------------------------------------------------------------------
    call to_block
    call set_reference(Run, iSample, nRef)
    iMu0 = Band_; iP0 = iMu0 + nMu
    allocate(Sum_VII(iP0+nP,0:nRef,nS), Total_VI(iMu0,0:nRef))
    Sum_VII = 0.0
    do k = iSFirst, iSLast
       iX = k - iSFirst + 2
       Volume_I = DeltaQ_I(iPMin:iPMax)*DeltaMu*DeltaS*RelVolume_I(k)
       do j = 1, nMu
          Distr_I = Volume_I*Distribution_CB(iPMin:iPMax,j,iX,1)
          do iRef = 0, nRef
             if(iRef == 0)then
                Part_I = Distr_I
             else
                Part_I = Volume_I*Ref_CI(:,j,k,iRef)
                Sum_VII(Abs_,iRef,k) = Sum_VII(Abs_,iRef,k) &
                     + sum(abs(Distr_I - Part_I))
             end if
             Protons = sum(Part_I)
             Sum_VII(Protons_:Mu_,iRef,k) = Sum_VII(Protons_:Mu_,iRef,k) &
                  + [Protons, dot_product(Energy_I(iPMin:iPMax), Part_I), &
                  MuCell_I(j)*Protons]
             Sum_VII(iMu0+j,iRef,k) = Protons
             Sum_VII(iP0+iPMin:iP0+iPMax,iRef,k) = &
                  Sum_VII(iP0+iPMin:iP0+iPMax,iRef,k) + Part_I
          end do
       end do
       Sum_VII(Band_,0,k) = Distribution_CB(iBand,nMu,iX,1)
       if(nRef > 0) Sum_VII(Band_,1:nRef,k) = Ref_CI(iBand,nMu,k,1:nRef)
    end do
    call MPI_allreduce(MPI_IN_PLACE, Sum_VII, size(Sum_VII), MPI_REAL, &
         MPI_SUM, iComm, iError)
    call MPI_allreduce(MPI_IN_PLACE, DistrMin, 1, MPI_REAL, MPI_MIN, &
         iComm, iError)
    if(iProc /= 0) RETURN

    Total_VI = sum(Sum_VII(:iMu0,:,:), DIM=3)
    Protons = Total_VI(Protons_,0)
    ! A value that is not finite stays in its cell and shows up here
    if(.not.(Protons > 0.0 .and. Protons < huge(Protons))) &
         call CON_stop(trim(Run%NameTest)//': no protons left or f not finite')
    if(iSample == 0) Number0 = Protons
    DistS_VI = 0.0; DistMu_VI = 0.0; DistP_VI = 0.0
    do iRef = 0, min(nRef, 1)
       DistS_VI(iRef,:) = Sum_VII(Protons_,iRef,:)/Number0
       DistMu_VI(iRef,:) = sum(Sum_VII(iMu0+1:iP0,iRef,:), DIM=2)/Number0
       DistP_VI(iRef,:) = sum(Sum_VII(iP0+1:,iRef,:), DIM=2)/Number0
    end do
    Run%DistS_VII(:,:,iSample) = DistS_VI
    Run%DistMu_VII(:,:,iSample) = DistMu_VI
    Run%DistP_VII(:,:,iSample) = DistP_VI
    Run%Band_VI = 0.0
    Run%Band_VI(0:min(nRef,1),:) = Sum_VII(Band_,0:min(nRef,1),:)

    associate(Result_V => Run%Result_VI(:,iSample))
      ! Without a reference the results that need it stay at -1
      Result_V = -1.0
      Result_V(N_) = Protons/Number0
      Result_V(E_) = Total_VI(Energy_,0)/Protons
      Result_V(A1_) = 3*Total_VI(Mu_,0)/Protons
      Result_V(MinF_) = DistrMin
      if(nRef == 0) RETURN
      Protons = Total_VI(Protons_,1)
      Result_V(L1_) = Total_VI(Abs_,1)/Protons
      Result_V(L1s_) = l1_norm(DistS_VI)
      Result_V(L1mu_) = l1_norm(DistMu_VI)
      Result_V(L1p_) = l1_norm(DistP_VI)
      Result_V(DiffN_) = abs(Total_VI(Protons_,0) - Protons)/Number0
      Result_V(DiffLost_) = abs(Total_VI(Protons_,0) - Protons) &
           /max(abs(Number0 - Protons), 1e-30*Number0)
      Result_V(NRef_) = Protons/Number0
      Result_V(ERef_) = Total_VI(Energy_,1)/Protons
      if(Run%TypeRef == 'wind' .and. iSample > 0) Result_V(ERef_) = &
           Run%Result_VI(E_,0)*exact_energy(Run%Time_I(iSample))
      Result_V(DiffE_) = &
           abs(Result_V(E_) - Result_V(ERef_))/Run%Result_VI(E_,0)
      Result_V(A1Ref_) = 3*Total_VI(Mu_,1)/Protons
      Result_V(DiffA1_) = abs(Result_V(A1_) - Result_V(A1Ref_))
      if(nRef < 3) RETURN
      Result_V(A1Semi_) = 3*Total_VI(Mu_,2)/Total_VI(Protons_,2)
      Result_V(A1Report_) = 3*Total_VI(Mu_,3)/Number0
      Result_V(L1t_) = Total_VI(Abs_,2)/Total_VI(Protons_,2)
    end associate

  contains
    !==========================================================================
    real function l1_norm(Dist_VI)

      real, intent(in):: Dist_VI(0:,:)
      !------------------------------------------------------------------------
      l1_norm = sum(abs(Dist_VI(0,:) - Dist_VI(1,:)))/sum(Dist_VI(1,:))

    end function l1_norm
    !==========================================================================
  end subroutine get_sums
  !============================================================================
  subroutine print_setup

    ! Processor 0: the terms, the grid and the header of the table

    character(len=80):: String
    !--------------------------------------------------------------------------
    String = 'test_FocusedTransport: '//trim(NameModel)// &
         merge(' (full size)', ' (fast size)', IsFull)
    write(*,'(/,4x,a,/,4x,a)') trim(String), repeat('-', len_trim(String))
    String = ' field line: uniform tube (no focusing),'
    if(Run_I(1)%IsSpiral) &
         String = ' field line: Parker spiral of a wind of 400 km/s,'
    write(*,'(a,i0,a,f6.4,a,f6.4,a)') trim(String)//' ', nS, &
         ' cells in s (', SMin, ' to ', SMax, ' au)'
    write(*,'(a,i0,a,f7.3,a)') ' pulse at 0.1 au of protons of 5 to'// &
         ' 20 MeV, ', iPMax - iPMin + 1, ' of 80 cells in p; end at', &
         tFinal, ' h'
    ! The largest Courant number of all runs, in the last cells in p and mu
    if(UseStreaming) write(*,'(a,f5.3)') ' streaming: mu*v*Dt/ds is at'// &
         ' most ', Speed_I(iPMax)*nS/(SMax - SMin)*maxval( &
         (1 - 1.0/Run_I(1:nRun)%nMu)*tFinal/Run_I(1:nRun)%nStep)
    if(UseScattering) write(*,'(a,f3.1,a)') ' scattering: D_mumu of'// &
         ' M-FLAMPA, lambda0 = ', Lambda0_I(iPath), ' au at 1 au and 1 GeV/c'
    if(NameModel == 'scattering' .and. nMu /= 48) write(*,'(a,i0,a)') &
         ' L1 and |dA1| are not checked: their reference values are for 48'// &
         ' cells in mu, not ', nMu, ' (see the usage of the program)'
    if(all(Run_I(nRun)%Tol_V >= huge(1.0))) write(*,'(a)') &
         ' This choice has no reference: only the general checks apply'// &
         ' (printed only if one fails)'
    write(*,'(a)') '     t[h]       N/N0    E[MeV]        A1        L1'// &
         '      L1_s     L1_mu      L1_p     min f  wall[s]'

  end subroutine print_setup
  !============================================================================
  subroutine save_files(iRun)

    ! Processor 0, after the run iRun: its files, and after the last run
    ! those that compare the runs. <test> is the name of the test, with
    ! _full in the full size where <nStep> does not tell the size.
    !   Tests 1, 2, 4, 5: <test>_<nStep>.out and _mu.out, with _off if a term
    !     is off: the final profiles in s (with f of 10 MeV in the last cell
    !     in mu) and in mu, and those of the reference; none for the first
    !     run of Tests 4 and 5, which is the reference
    !   Tests 4, 5: <test>_<nStep>_hist.out: N/N0 and A1 of the three steps
    !   Test 3: <test>_<nStep>.out and _mu.out: the series of the samples and
    !     the profile in mu at 0.05 h
    !   Test 6: <test>.out and _hist.out: the spectra at 0, 6 and 12 h, and
    !     the results at these times
    !   Test 7 and the choices without a reference: <test>_hist.out and
    !     _mu.out: N/N0, E and A1 of the four runs, and their final profiles
    !     in mu
    !   Test 8: these two files, the first one also with N/N0, E and A1 of
    !     the exact f; and for each run the files of Test 1, with the part of
    !     the wind after <nStep>

    integer, intent(in):: iRun

    character(len=60):: NameFile
    character(len=12):: NameStep, NameRef
    character(len=5):: NameFull, TypeVar
    character(len=200):: NameVar
    ! All runs whose series are written have the samples of the first run
    real:: Plot_VI(24,0:Run_I(1)%nSample), PlotS_VI(4,nS), &
         PlotMu_VI(4,nMu), PlotP_VI(6,nP), EnergyCell_I(nP), DlnP
    integer:: nVar, i
    !--------------------------------------------------------------------------
    associate(Run => Run_I(iRun))
      write(NameStep,'(a,i0)') '_', Run%nStep
      NameFull = ''
      if(IsFull) NameFull = '_full'
      select case(Run%TypeRef)
      case('streaming', 'focusing', 'finest', 'paths')
         NameFile = trim(Run%NameTest)//NameStep
         if(Run%IsTermOff) NameFile = trim(NameFile)//'_off'
         if(Run%TypeRef == 'paths') &
              NameFile = trim(NameFile)//'_'//Run%TypeWind
         NameRef = 'exact f'; TypeVar = 'Exact'
         if(Run%TypeRef == 'finest')then
            write(NameRef,'(f5.3,a)') 3600*tFinal/Run_I(1)%nStep, ' s run'
            TypeVar = 'Ref'
         end if
         PlotS_VI(1:2,:) = Run%DistS_VII(:,:,Run%nSample)/DeltaS
         PlotS_VI(3:4,:) = Run%Band_VI
         call save_plot_file(NameFile=trim(NameFile)//'.out', &
              TypeFileIn='ascii', TimeIn=tFinal, nStepIn=Run%nStep, &
              StringHeaderIn=trim(NameFile)//': dN/(N0*ds) (f, '// &
              trim(NameRef)//'), f of 10 MeV in the last mu cell (f, '// &
              trim(NameRef)//'); s in au, t in h', &
              NameVarIn='s G G'//trim(TypeVar)//' fBand fBand'// &
              trim(TypeVar)//' EBand', ParamIn_I=[Energy_I(iBand)], &
              Coord1In_I=SCell_I, VarIn_VI=PlotS_VI)
         call save_plot_file(NameFile=trim(NameFile)//'_mu.out', &
              TypeFileIn='ascii', TimeIn=tFinal, nStepIn=Run%nStep, &
              StringHeaderIn=trim(NameFile)//': dN/(N0*dmu) (f, '// &
              trim(NameRef)//'); t in h', &
              NameVarIn='mu G G'//trim(TypeVar), Coord1In_I=MuCell_I, &
              VarIn_VI=Run%DistMu_VII(:,:,Run%nSample)/DeltaMu)
      case('modes')
         NameFile = trim(Run%NameTest)//trim(NameFull)//NameStep
         Plot_VI(1:7,:) = Run%Result_VI( &
              [A1_, A1Ref_, A1Semi_, A1Report_, N_, L1_, L1t_],:)
         Plot_VI(5,:) = Plot_VI(5,:) - 1
         call save_plot_file(NameFile=trim(NameFile)//'.out', &
              TypeFileIn='ascii', TimeIn=tFinal, nStepIn=Run%nStep, &
              StringHeaderIn=trim(NameFile)//': A1 (f, exact f,'// &
              ' f exact in time, report), N/N0 - 1, L1,'// &
              ' L1 of the time step; t in h', &
              NameVarIn='t A1 A1Exact A1Semi A1Report dN L1 L1t', &
              Coord1In_I=Run%Time_I, VarIn_VI=Plot_VI(1:7,:))
         call save_plot_file(NameFile=trim(NameFile)//'_mu.out', &
              TypeFileIn='ascii', TimeIn=Run%Time_I(iSampleMu), &
              nStepIn=iSampleMu*Run%nStep/Run%nSample, &
              StringHeaderIn=trim(NameFile)// &
              ': dN/(N0*dmu) (f, exact f) at 0.05 h', &
              NameVarIn='mu G GExact', Coord1In_I=MuCell_I, &
              VarIn_VI=Run%DistMu_VII(:,:,iSampleMu)/DeltaMu)
      case('wind')
         NameFile = trim(Run%NameTest)//NameFull
         DlnP = log(PMax/PMin)/nP
         do i = 1, nP
            EnergyCell_I(i) = &
                 kinetic(exp(0.5*(LnPFace_I(i-1) + LnPFace_I(i))))
         end do
         do i = 0, 2
            PlotP_VI(2*i+1:2*i+2,:) = Run%DistP_VII(:,:,i)/DlnP
         end do
         call save_plot_file(NameFile=trim(NameFile)//'.out', &
              TypeFileIn='ascii', TimeIn=tFinal, nStepIn=Run%nStep, &
              StringHeaderIn=trim(Run%NameTest)// &
              ': E in MeV, dN/(N0*dlnp) at 0, 6, 12 h', &
              NameVarIn='E G0 G0Exact G6 G6Exact G12 G12Exact DlnP', &
              ParamIn_I=[DlnP], Coord1In_I=EnergyCell_I, VarIn_VI=PlotP_VI)
         Plot_VI(1,:) = radius(sRelease) + Wind*Run%Time_I
         Plot_VI(2:9,:) = Run%Result_VI( &
              [N_, E_, ERef_, L1p_, L1s_, L1_, A1_, A1Ref_],:)
         Plot_VI(3:4,:) = Plot_VI(3:4,:)/Run%Result_VI(E_,0)
         call save_plot_file(NameFile=trim(NameFile)//'_hist.out', &
              TypeFileIn='ascii', TimeIn=tFinal, nStepIn=Run%nStep, &
              StringHeaderIn=trim(Run%NameTest)// &
              ': t in h, r in au, N/N0, mean E/E0', &
              NameVarIn='t r N E EExact L1p L1s L1f A1 A1Exact', &
              Coord1In_I=Run%Time_I, VarIn_VI=Plot_VI(1:9,:))
      end select

      ! The files that compare the runs
      if(iRun < nRun) RETURN
      select case(NameModel)
      case('streaming', 'streaming, focusing', 'scattering', 'cooling')
         ! None
      case('streaming, scattering', 'streaming, focusing, scattering')
         ! From the longest step to the shortest: the runs 3, 2 and 1
         do i = 1, 3
            Plot_VI(2*i-1:2*i,:) = Run_I(4-i)%Result_VI([N_, A1_],:)
         end do
         call save_plot_file( &
              NameFile=trim(Run%NameTest)//trim(NameStep)//'_hist.out', &
              TypeFileIn='ascii', TimeIn=tFinal, nStepIn=Run%nStep, &
              StringHeaderIn=trim(Run%NameTest)// &
              ': t in h, N/N0 and A1 at '//merge('0.9, 0.45 and 0.225 s', &
              '4.5, 2.25 and 1.125 s', Run%UseFocusing)//' steps', &
              NameVarIn='t N A1 NHalf A1Half NRef A1Ref', &
              Coord1In_I=Run_I(1)%Time_I, VarIn_VI=Plot_VI(1:6,:))
      case('streaming, focusing, scattering, cooling', &
           'streaming, focusing, cooling', 'streaming, scattering, cooling', &
           'scattering, cooling', 'streaming, cooling')
         do i = 1, 4
            Plot_VI(3*i-2:3*i,:) = Run_I(i)%Result_VI(N_:A1_,:)
            Plot_VI(3*i+10:3*i+12,:) = Run_I(i)%Result_VI(NRef_:A1Ref_,:)
            PlotMu_VI(i,:) = Run_I(i)%DistMu_VII(0,:,Run%nSample)/DeltaMu
         end do
         NameVar = 't N E A1 Nadv Eadv Aadv Niso Eiso Aiso Nwind Ewind Awind'
         nVar = 12
         if(Run%TypeRef == 'paths')then
            NameVar = trim(NameVar)//' NExact EExact A1Exact NadvExact'// &
                 ' EadvExact AadvExact NisoExact EisoExact AisoExact'// &
                 ' NwindExact EwindExact AwindExact'
            nVar = 24
         end if
         NameFile = trim(Run%NameTest)//NameFull
         call save_plot_file(NameFile=trim(NameFile)//'_hist.out', &
              TypeFileIn='ascii', TimeIn=tFinal, nStepIn=Run%nStep, &
              StringHeaderIn=trim(Run%NameTest)// &
              ': t [h], N/N0, mean E [MeV], global A1', &
              NameVarIn=trim(NameVar), Coord1In_I=Run%Time_I, &
              VarIn_VI=Plot_VI(1:nVar,:))
         call save_plot_file(NameFile=trim(NameFile)//'_mu.out', &
              TypeFileIn='ascii', TimeIn=tFinal, nStepIn=Run%nStep, &
              StringHeaderIn=trim(Run%NameTest)// &
              ': final dN/(N0*dmu) for each control', &
              NameVarIn='mu G Gadv Giso Gwind', Coord1In_I=MuCell_I, &
              VarIn_VI=PlotMu_VI)
      case default
         call CON_stop('save_files: no files for '//NameModel)
      end select
    end associate

  end subroutine save_files
  !============================================================================
  subroutine check_runs

    ! Processor 0: the checks of all runs, then PASS or FAIL for each test
    ! - General, for every run: f is finite and >= 0, N/N0 never grows and
    !   stays above NumberMin, and |A1| <= 3. With isotropic cooling or the
    !   full wind E falls, and it ends below that of the advection alone.
    !   But streaming without focusing on the spiral makes N grow, most for
    !   the fast protons, so that E can grow too.
    ! - The results agree with their reference values (expect).
    ! - Test 8: the wind changes N/N0, E and A1 at the end as it changes
    !   those of the exact f. In these differences, a run minus the one
    !   without wind, most of the errors of streaming cancel.
    ! - The errors are of first order in the time step: against the exact
    !   step in time (Test 3) they halve with Dt; against the run with Dt/4
    !   (Tests 4, 5) those of Dt and Dt/2 are as 3 to 1.
    ! - Scattering lowers A1 (Tests 4, 5).

    real:: Value, Change, ChangeRef
    logical:: IsPass, IsConserved
    integer:: iRun, n, i
    !--------------------------------------------------------------------------
    if(any(Run_I(nRun)%Tol_V < huge(1.0))) write(*,'(a)') &
         ' checks: run  result'//repeat(' ', 28)//'value'// &
         '      reference tolerance'
    IsPass = .true.
    do iRun = 1, nRun
       associate(Run => Run_I(iRun), Before => Run_I(max(iRun-1, 1)))
         n = Run%nSample
         call check('finite', all(abs(Run%Result_VI) < huge(1.0)))
         call check('f >= 0', Run%Result_VI(MinF_,n) >= 0.0)
         IsConserved = Run%UseFocusing .or. &
              .not.(Run%UseStreaming .and. Run%IsSpiral)
         if(IsConserved) call check('N/N0 does not grow', &
              all(Run%Result_VI(N_,1:n) <= Run%Result_VI(N_,0:n-1) + TolSum))
         call check('N/N0 above its least value', &
              all(Run%Result_VI(N_,:) > Run%NumberMin))
         call check('|A1| <= 3', all(abs(Run%Result_VI(A1_,:)) <= 3.0))
         if(Run%TypeWind == 'isotropic' .or. Run%TypeWind == 'full')then
            if(IsConserved) call check('E falls', &
                 all(Run%Result_VI(E_,1:n) < Run%Result_VI(E_,0:n-1)))
            ! The second run of four has the advection alone
            if(iRun > 2) call check('cooling lowers E', &
                 Run%Result_VI(E_,n) < Run_I(2)%Result_VI(E_,n))
         end if

         if(Run%TypeWind /= 'none') Run%Result_VI(ChangeA1_,:) = &
              Run%Result_VI(A1_,:) - Before%Result_VI(A1_,:)
         do i = 1, nResult
            if(Run%Tol_V(i) >= huge(1.0)) CYCLE
            Value = maxval( &
                 Run%Result_VI(i,Run%iCheck_I(1):Run%iCheck_I(2)))
            call compare(NameResult_V(i), Value, Run%Ref_V(i), Run%Tol_V(i))
         end do
         if(Run%TypeRef == 'paths' .and. iRun > 1)then
            do i = N_, A1_
               Change = Run%Result_VI(i,n) - Run_I(1)%Result_VI(i,n)
               ChangeRef = Run%Result_VI(i+NRef_-N_,n) &
                    - Run_I(1)%Result_VI(i+NRef_-N_,n)
               call compare(trim(NameResult_V(i))//' due to the wind', &
                    Change, ChangeRef, TolWind*abs(ChangeRef))
            end do
         end if

         if(iRun > 1 .and. Run%TypeRef == 'modes') &
              call compare('L1_t(2*Dt)/L1_t(Dt)/2', &
              maxval(Before%Result_VI(L1t_,:)) &
              /maxval(Run%Result_VI(L1t_,:))/2, 1.0, 0.05)
         if(Before%TypeRef == 'finest')then
            if(Run%TypeRef == 'finest')then
               do i = L1_, L1mu_
                  call compare('3*'//trim(NameResult_V(i))//'(Dt/2)/'// &
                       trim(NameResult_V(i))//'(Dt)', &
                       3*Before%Result_VI(i,n)/Run%Result_VI(i,n), 1.0, 0.1)
               end do
            else
               call check('scattering lowers A1', &
                    Before%Result_VI(A1_,Before%nSample) &
                    < Run%Result_VI(A1_,n))
            end if
         end if

         ! After the last run of a test
         if(iRun < nRun)then
            if(Run_I(iRun+1)%NameTest == Run%NameTest) CYCLE
         end if
         write(*,'(a)') trim(Run%NameTest)//merge(': PASS', ': FAIL', IsPass)
         IsPass = .true.
       end associate
    end do

  contains
    !==========================================================================
    subroutine check(StringCheck, IsOk)

      ! Only a check that fails is printed

      character(len=*), intent(in):: StringCheck
      logical, intent(in):: IsOk
      !------------------------------------------------------------------------
      if(IsOk) RETURN
      IsPass = .false.
      write(*,'(a,i12,2x,a)') ' NOT OK', iRun, StringCheck

    end subroutine check
    !==========================================================================
    subroutine compare(StringValue, Value, Ref, Tol)

      character(len=*), intent(in):: StringValue
      real, intent(in):: Value, Ref, Tol

      character(len=24):: String
      !------------------------------------------------------------------------
      String = StringValue
      write(*,'(i12,2x,a,2es15.7,es10.1)') iRun, String, Value, Ref, Tol
      call check(trim(StringValue), abs(Value - Ref) <= Tol)

    end subroutine compare
    !==========================================================================
  end subroutine check_runs
  !============================================================================
  real function spectrum(p)

    ! S(p) = exp(1 - 1/(1 - z**2)), z = ln(p)/WidthLnP. It is 0 for |z| >= 1,
    ! here also where the exponential would underflow

    real, intent(in):: p

    real:: x
    !--------------------------------------------------------------------------
    x = 1 - (log(p)/WidthLnP)**2
    spectrum = 0.0
    if(x > 1/ExpMax) spectrum = exp(1 - 1/x)

  end function spectrum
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
  use ModTestTransport, ONLY: test_FocusedTransport
  use ModUtilities, ONLY: CON_stop, lower_case
  use ModMpi
  use SP_ModProc, ONLY: iComm, iProc, nProc, iError

  implicit none

  character(len=80):: NameTest = ''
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
  case default
     if(NameTest(1:8) /= 'focused_') &
          call CON_stop('test_transport: unknown test '//trim(NameTest)// &
          '; use dperp, unisphere3d, r2sphere3d, line2sphere3d, drift, '// &
          'driftrotation, driftuniform, driftradial, driftline, '// &
          'focused_acce, focused_betatron, focused_fermi, '// &
          'focused_isocomp, or focused_ and the terms to switch on: '// &
          'stream, focus, scatter, cool, e.g. focused_stream_scatter')
     ! Not in the run without a test name: these tests take longer, and
     ! those with scattering need other compiled sizes (see the usage)
     call run_focused_transport
  end select

  call MPI_finalize(iError)

contains
  !============================================================================
  subroutine run_focused_transport

    ! The test of ModTestTransport with the terms in its name, NameTest =
    ! focused_ and words with _ between them, and with the mean free path
    ! lambda0 (au) of the second argument, if there is one

    logical:: UseStreaming, UseFocusing, UseScattering, UseCooling, IsFull
    character(len=4):: TypeRun
    character(len=len(NameTest)):: NameWord
    character(len=16):: StringLambda0
    real, allocatable:: Lambda0
    integer:: iFirst, nChar, iStatus
    !--------------------------------------------------------------------------
    UseStreaming = .false.; UseFocusing = .false.; UseScattering = .false.
    UseCooling = .false.; IsFull = .false.; TypeRun = ''
    iFirst = len('focused_') + 1
    do
       ! The next word ends before the next _ or at the end of the name
       nChar = index(NameTest(iFirst:), '_') - 1
       NameWord = NameTest(iFirst:)
       if(nChar >= 0) NameWord = NameTest(iFirst:iFirst+nChar-1)
       select case(NameWord)
       case('stream')
          UseStreaming = .true.
       case('focus')
          ! Focusing acts on streaming protons
          UseStreaming = .true.
          UseFocusing = .true.
       case('scatter')
          UseScattering = .true.
       case('cool')
          UseCooling = .true.
       case('step', 'mu96')
          if(TypeRun /= '') call CON_stop('test_transport: use step or'// &
               ' mu96, or none of them to run both parts')
          TypeRun = NameWord(1:4)
       case('full')
          IsFull = .true.
       case default
          call CON_stop('test_transport: unknown word "'//trim(NameWord)// &
               '" in the test name '//trim(NameTest)//'; after focused_'// &
               ' use stream, focus, scatter and cool for the terms, then'// &
               ' step, mu96 or full')
       end select
       if(nChar < 0) EXIT
       iFirst = iFirst + nChar + 1
    end do
    if(command_argument_count() > 1)then
       allocate(Lambda0)
       call get_command_argument(2, StringLambda0, status=iStatus)
       if(iStatus == 0) &
            read(StringLambda0, '(f16.0)', iostat=iStatus) Lambda0
       if(iStatus /= 0 .or. command_argument_count() > 2) call CON_stop( &
            'test_transport: after the test name use only one number, the'// &
            ' mean free path lambda0 in au')
    end if
    ! Without the second argument Lambda0 is not allocated, and an argument
    ! that is not allocated counts as absent
    call test_FocusedTransport(UseStreamingIn=UseStreaming, &
         UseFocusingIn=UseFocusing, UseScatteringIn=UseScattering, &
         UseCoolingIn=UseCooling, IsFullIn=IsFull, TypeRunIn=TypeRun, &
         Lambda0In=Lambda0)

  end subroutine run_focused_transport
  !============================================================================
end program test_transport
!==============================================================================
