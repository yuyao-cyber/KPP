MODULE KPP_ROOT_BatchIntegrator
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!  Batched Rosenbrock integrator (generated with #BATCH ON)
!
!  Integrates ONE independent cell (box) per call.  Unlike the standard
!  integrator (ROOT_Integrator), which keeps its state in THREADPRIVATE
!  module variables (C, VAR, FIX, RCONST, TIME), everything here is passed
!  as an argument, so a caller can integrate many cells at the same time:
!
!    !$OMP PARALLEL DO                       or     !$acc parallel loop
!    DO n = 1, nCells
!       CALL IntegrateCell( Y(:,n), FIX(:,n), RCONST(:,n), T0, T1,      &
!                           ATOL, RTOL, ICNTRL, RCNTRL,                 &
!                           ISTATUS(:,n), RSTATUS(:,n), IERR(n) )
!    ENDDO
!
!  The routines are marked "!$acc routine seq" so that they can be called
!  from an OpenACC compute region (e.g. nvfortran -acc); the directives are
!  comments to compilers without OpenACC.  The batched Fun/Jac_SP/KppDecomp/
!  KppSolve come from ROOT_BatchFunction, ROOT_BatchJacobian and
!  ROOT_BatchLinearAlgebra, which KPP generates with the same code as the
!  standard modules.
!
!  Numerics: the algorithm and the method coefficients are those of
!  int/rosenbrock.f90 (methods selected by ICNTRL(3), see below), with the
!  same operations in the same order.  Compiled with the same flags, a cell
!  integrated here gives bit-for-bit the same result as the standard
!  INTEGRATE when the rate constants are held fixed over [Tstart,Tend]
!  (ICNTRL(15) = -1 there).  Differences from the standard integrator:
!    * The rate constants RCONST and fixed species FIX are inputs and are
!      held constant over [Tstart,Tend]: there are no calls to Update_SUN,
!      Update_RCONST or Update_PHOTO (ICNTRL(15) is ignored).  Recompute
!      RCONST for each cell before calling, as with ICNTRL(15) = -1.
!    * Nothing is printed; errors are reported through IERR only (same
!      codes as the standard integrator).
!    * Auto-reduction (rosenbrock_autoreduce, ICNTRL(12)) is not
!      implemented; ICNTRL(12) is ignored.
!    * Only the sparse linear algebra (#JACOBIAN SPARSE_LU_ROW) is used.
!
!  Workspace: IntegrateCell uses automatic (stack) arrays of about
!  (13*NVAR + 2*LU_NONZERO + NFIX + NREACT) reals per call.  On a GPU these
!  are per-thread local memory, which is laid out so that neighbouring
!  threads access neighbouring addresses.  If that is too large for the
!  device stack, IntegrateCell_WS takes the workspace as arguments instead
!  (sizes BATCH_NWK, BATCH_NWJ, BATCH_NWV per cell).
!
!  Tested on NVIDIA V100 with nvfortran 24.7 (-O2 -acc).  The method
!  coefficients are deliberately set inside Batch_Rosenbrock (see the
!  note there) to avoid an nvfortran device-optimization problem.
!
!  The error norm skips "passive" species exactly as the standard
!  integrator does.  Call BatchIntegrator_Init once after Initialize (and
!  again if the passive-species list changes) to copy that list here and,
!  with OpenACC, to the device.  Without the call all NVAR species are
!  used, which is also the standard default.
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  USE KPP_ROOT_Precision
  USE KPP_ROOT_Parameters, ONLY : NVAR, NFIX, NREACT, LU_NONZERO

  IMPLICIT NONE
  PRIVATE
  PUBLIC :: BatchIntegrator_Init, IntegrateCell, IntegrateCell_WS
  PUBLIC :: BATCH_MAX_STAGES, BATCH_NWK, BATCH_NWJ, BATCH_NWV

!~~~> Workspace sizes for IntegrateCell_WS (per cell)
  INTEGER, PARAMETER :: BATCH_MAX_STAGES = 6           ! Rodas4 has 6 stages
  INTEGER, PARAMETER :: BATCH_NWK = NVAR*BATCH_MAX_STAGES  ! stage vectors K
  INTEGER, PARAMETER :: BATCH_NWJ = 2*LU_NONZERO           ! Jac0, Ghimj
  INTEGER, PARAMETER :: BATCH_NWV = 7*NVAR                 ! 7 NVAR vectors

!~~~> Statistics on the work performed (same layout as the standard
!~~~> integrator's ISTATUS/RSTATUS)
  INTEGER, PARAMETER :: Nfun=1, Njac=2, Nstp=3, Nacc=4, &
                        Nrej=5, Ndec=6, Nsol=7, Nsng=8, &
                        Ntexit=1, Nhexit=2, Nhnew = 3

!~~~> Non-passive species used in the error norm (copied from
!~~~> NonPassiveSpc_Count/Indices by BatchIntegrator_Init; default: all)
  INTEGER :: Batch_NPS_k
  INTEGER :: Batch_NPS_Count = NVAR
  INTEGER :: Batch_NPS_Indices(NVAR) = (/ (Batch_NPS_k, Batch_NPS_k=1,NVAR) /)
  !$acc declare copyin(Batch_NPS_Count, Batch_NPS_Indices)

CONTAINS

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
SUBROUTINE BatchIntegrator_Init()
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!  Copies the passive-species list built by Initialize (ROOT_Global) so
!  that the error norm matches the standard integrator.  Call on the host.
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  USE KPP_ROOT_Global, ONLY : NonPassiveSpc_Count, NonPassiveSpc_Indices

  IF ( NonPassiveSpc_Count > 0 ) THEN
     Batch_NPS_Count   = NonPassiveSpc_Count
     Batch_NPS_Indices = NonPassiveSpc_Indices
  ELSE
     ! Initialize has not been called: use all species
     Batch_NPS_Count   = NVAR
     DO Batch_NPS_k = 1, NVAR
        Batch_NPS_Indices(Batch_NPS_k) = Batch_NPS_k
     ENDDO
  ENDIF
  !$acc update device(Batch_NPS_Count, Batch_NPS_Indices)

END SUBROUTINE BatchIntegrator_Init

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
SUBROUTINE IntegrateCell( Y, FIX, RCONST, Tstart, Tend,      &
                          AbsTol, RelTol, ICNTRL, RCNTRL,    &
                          ISTATUS, RSTATUS, IERR )
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!  Integrates one cell from Tstart to Tend.
!
!  Y(NVAR)         : in: concentrations at Tstart; out: at Tend
!  FIX(NFIX)       : concentrations of the fixed species
!  RCONST(NREACT)  : rate constants (held fixed over the interval)
!  AbsTol, RelTol  : tolerances (NVAR values, or element 1 if ICNTRL(2)/=0)
!  ICNTRL, RCNTRL  : options, as for the standard Rosenbrock integrator;
!                    zero selects the default.  This routine reads them
!                    as given (it does not apply the defaults that the
!                    standard INTEGRATE wrapper sets, e.g. ICNTRL(15)).
!  ISTATUS, RSTATUS: work statistics (ISTATUS(1:8), RSTATUS(1:3) as in the
!                    standard integrator; the rest are zero)
!  IERR            : 1 = success; negative = error (codes as standard)
!
!  Copies the per-cell inputs into local arrays and uses local workspace
!  (see the module header).
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!$acc routine seq
  KPP_REAL, INTENT(INOUT) :: Y(NVAR)
  KPP_REAL, INTENT(IN)    :: FIX(NFIX), RCONST(NREACT)
  KPP_REAL, INTENT(IN)    :: Tstart, Tend
  KPP_REAL, INTENT(IN)    :: AbsTol(NVAR), RelTol(NVAR)
  INTEGER,  INTENT(IN)    :: ICNTRL(20)
  KPP_REAL, INTENT(IN)    :: RCNTRL(20)
  INTEGER,  INTENT(OUT)   :: ISTATUS(20)
  KPP_REAL, INTENT(OUT)   :: RSTATUS(20)
  INTEGER,  INTENT(OUT)   :: IERR

!~~~> Local copies of the per-cell inputs.  The integrator re-reads FIX
!~~~> and RCONST in every function and Jacobian evaluation; on a GPU, local
!~~~> copies make those reads contiguous across threads.
  KPP_REAL :: Yl(NVAR), FIXl(NFIX), RCONSTl(NREACT)
  KPP_REAL :: ATOLl(NVAR), RTOLl(NVAR)
!~~~> Local workspace
  KPP_REAL :: K(BATCH_NWK), Jac0(LU_NONZERO), Ghimj(LU_NONZERO)
  KPP_REAL :: Ynew(NVAR), Fcn0(NVAR), Fcn(NVAR), dFdT(NVAR), Yerr(NVAR)
  KPP_REAL :: P(NVAR), D(NVAR)
  INTEGER  :: i

  DO i = 1, NVAR
     Yl(i)    = Y(i)
     ATOLl(i) = AbsTol(i)
     RTOLl(i) = RelTol(i)
  ENDDO
  DO i = 1, NFIX
     FIXl(i) = FIX(i)
  ENDDO
  DO i = 1, NREACT
     RCONSTl(i) = RCONST(i)
  ENDDO

  CALL Batch_Rosenbrock( Yl, FIXl, RCONSTl, Tstart, Tend,         &
                         ATOLl, RTOLl, ICNTRL, RCNTRL,            &
                         ISTATUS, RSTATUS, IERR,                  &
                         K, Jac0, Ghimj, Ynew, Fcn0, Fcn, dFdT,   &
                         Yerr, P, D )

  DO i = 1, NVAR
     Y(i) = Yl(i)
  ENDDO

END SUBROUTINE IntegrateCell

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
SUBROUTINE IntegrateCell_WS( Y, FIX, RCONST, Tstart, Tend,      &
                             AbsTol, RelTol, ICNTRL, RCNTRL,    &
                             ISTATUS, RSTATUS, IERR, WK, WJ, WV )
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!  Same as IntegrateCell, but uses caller-provided workspace for this cell
!  (WK, WJ, WV) and works on the arguments directly.  Gives the same
!  results as IntegrateCell.
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!$acc routine seq
  KPP_REAL, INTENT(INOUT) :: Y(NVAR)
  KPP_REAL, INTENT(IN)    :: FIX(NFIX), RCONST(NREACT)
  KPP_REAL, INTENT(IN)    :: Tstart, Tend
  KPP_REAL, INTENT(IN)    :: AbsTol(NVAR), RelTol(NVAR)
  INTEGER,  INTENT(IN)    :: ICNTRL(20)
  KPP_REAL, INTENT(IN)    :: RCNTRL(20)
  INTEGER,  INTENT(OUT)   :: ISTATUS(20)
  KPP_REAL, INTENT(OUT)   :: RSTATUS(20)
  INTEGER,  INTENT(OUT)   :: IERR
  KPP_REAL, INTENT(INOUT) :: WK(BATCH_NWK), WJ(BATCH_NWJ), WV(BATCH_NWV)

  CALL Batch_Rosenbrock( Y, FIX, RCONST, Tstart, Tend,                  &
                         AbsTol, RelTol, ICNTRL, RCNTRL,                &
                         ISTATUS, RSTATUS, IERR,                        &
                         WK,                                            &
                         WJ(1:LU_NONZERO), WJ(LU_NONZERO+1:BATCH_NWJ),  &
                         WV(1:NVAR),        WV(NVAR+1:2*NVAR),          &
                         WV(2*NVAR+1:3*NVAR), WV(3*NVAR+1:4*NVAR),      &
                         WV(4*NVAR+1:5*NVAR), WV(5*NVAR+1:6*NVAR),      &
                         WV(6*NVAR+1:7*NVAR) )

END SUBROUTINE IntegrateCell_WS

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
SUBROUTINE Batch_Rosenbrock( Y, FIX, RCONST, Tstart, Tend,            &
                             AbsTol, RelTol, ICNTRL, RCNTRL,          &
                             ISTATUS, RSTATUS, IERR,                  &
                             K, Jac0, Ghimj, Ynew, Fcn0, Fcn, dFdT,   &
                             Yerr, P, D )
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!  Rosenbrock() and ros_Integrator() of int/rosenbrock.f90 for one cell,
!  with all state and workspace passed as arguments.  The statements
!  follow the standard integrator one for one (array expressions written
!  as loops), so the floating-point operations are the same.
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  USE KPP_ROOT_BatchLinearAlgebra, ONLY : KppDecomp, KppSolve
!$acc routine seq

!~~~> Arguments
  KPP_REAL, INTENT(INOUT) :: Y(NVAR)
  KPP_REAL, INTENT(IN)    :: FIX(NFIX), RCONST(NREACT)
  KPP_REAL, INTENT(IN)    :: Tstart, Tend
  KPP_REAL, INTENT(IN)    :: AbsTol(NVAR), RelTol(NVAR)
  INTEGER,  INTENT(IN)    :: ICNTRL(20)
  KPP_REAL, INTENT(IN)    :: RCNTRL(20)
  INTEGER,  INTENT(OUT)   :: ISTATUS(20)
  KPP_REAL, INTENT(OUT)   :: RSTATUS(20)
  INTEGER,  INTENT(OUT)   :: IERR
!~~~> Workspace
  KPP_REAL, INTENT(INOUT) :: K(BATCH_NWK)
  KPP_REAL, INTENT(INOUT) :: Jac0(LU_NONZERO), Ghimj(LU_NONZERO)
  KPP_REAL, INTENT(INOUT) :: Ynew(NVAR), Fcn0(NVAR), Fcn(NVAR)
  KPP_REAL, INTENT(INOUT) :: dFdT(NVAR), Yerr(NVAR), P(NVAR), D(NVAR)

!~~~> The method parameters
  INTEGER  :: ros_S
  KPP_REAL :: ros_A(15), ros_C(15), ros_M(6), ros_E(6)
  KPP_REAL :: ros_Alpha(6), ros_Gamma(6), ros_ELO
  LOGICAL  :: ros_NewF(6)
  DOUBLE PRECISION g        ! used by Ros2
!~~~> Integration parameters
  KPP_REAL :: Roundoff, FacMin, FacMax, FacRej, FacSafe
  KPP_REAL :: Hmin, Hmax, Hstart
  INTEGER  :: UplimTol, Max_no_steps
  LOGICAL  :: Autonomous, VectorTol
!~~~> Integration state
  KPP_REAL :: T, H, Hnew, HC, HG, Fac, Err, ghinv, Delta
  KPP_REAL :: Scale, Ymax, aa
  INTEGER  :: Direction, ioffset, i, j, istage, idx, ising, Nconsecutive
  LOGICAL  :: RejectLastH, RejectMoreH, Singular
!~~~> Parameters
  KPP_REAL, PARAMETER :: ZERO = 0.0_dp, ONE  = 1.0_dp, HALF = 0.5_dp
  KPP_REAL, PARAMETER :: DeltaMin = 1.0E-5_dp      ! Rosenbrock()
  KPP_REAL, PARAMETER :: DeltaMinT = 1.0E-6_dp     ! ros_FunTimeDerivative

!~~~>  Initialize statistics
  ISTATUS(1:20) = 0
  RSTATUS(1:20) = ZERO
  IERR = 0

!~~~>  Autonomous (1) or time dependent ODE (0). Default is time dependent.
  Autonomous = .NOT.(ICNTRL(1) == 0)

!~~~>  For Scalar tolerances (ICNTRL(2).NE.0), use AbsTol(1) and RelTol(1)
!~~~>  For Vector tolerances (ICNTRL(2) == 0), use AbsTol(1:N) and RelTol(1:N)
  IF (ICNTRL(2) == 0) THEN
     VectorTol = .TRUE.
     UplimTol  = NVAR
  ELSE
     VectorTol = .FALSE.
     UplimTol  = 1
  END IF

!~~~>   Initialize the particular Rosenbrock method selected.
!~~~>   The coefficients are copied from SUBROUTINEs Ros2 ... Rodas3_1 of
!~~~>   int/rosenbrock.f90 (keep them in sync):
!~~~>     ICNTRL(3) = 0, 4 : Rodas3 (default)   1 : Ros2    2 : Ros3
!~~~>                 3    : Ros4               5 : Rodas4  6 : Rang3
!~~~>                 7    : Rodas3.1
!~~~>   NOTE: they are set here, not in a separate routine: nvfortran 24.7
!~~~>   (-O2, OpenACC device code) mis-optimizes local arrays that a called
!~~~>   routine fills in, which silently gave wrong results on the GPU.
  ros_A     = 0.0_dp
  ros_C     = 0.0_dp
  ros_M     = 0.0_dp
  ros_E     = 0.0_dp
  ros_Alpha = 0.0_dp
  ros_Gamma = 0.0_dp
  ros_ELO   = 0.0_dp
  ros_NewF  = .FALSE.
  SELECT CASE ( ICNTRL(3) )
    CASE (0,4)   ! Rodas3
      ros_S = 4
      ros_A(1) = 0.0_dp
      ros_A(2) = 2.0_dp
      ros_A(3) = 0.0_dp
      ros_A(4) = 2.0_dp
      ros_A(5) = 0.0_dp
      ros_A(6) = 1.0_dp
      ros_C(1) = 4.0_dp
      ros_C(2) = 1.0_dp
      ros_C(3) =-1.0_dp
      ros_C(4) = 1.0_dp
      ros_C(5) =-1.0_dp
      ros_C(6) =-(8.0_dp/3.0_dp)
      ros_NewF(1)  = .TRUE.
      ros_NewF(2)  = .FALSE.
      ros_NewF(3)  = .TRUE.
      ros_NewF(4)  = .TRUE.
      ros_M(1) = 2.0_dp
      ros_M(2) = 0.0_dp
      ros_M(3) = 1.0_dp
      ros_M(4) = 1.0_dp
      ros_E(1) = 0.0_dp
      ros_E(2) = 0.0_dp
      ros_E(3) = 0.0_dp
      ros_E(4) = 1.0_dp
      ros_ELO  = 3.0_dp
      ros_Alpha(1) = 0.0_dp
      ros_Alpha(2) = 0.0_dp
      ros_Alpha(3) = 1.0_dp
      ros_Alpha(4) = 1.0_dp
      ros_Gamma(1) = 0.5_dp
      ros_Gamma(2) = 1.5_dp
      ros_Gamma(3) = 0.0_dp
      ros_Gamma(4) = 0.0_dp
    CASE (1)   ! Ros2
      g = 1.0_dp + 1.0_dp/SQRT(2.0_dp)
      ros_S = 2
      ros_A(1) = (1.0_dp)/g
      ros_C(1) = (-2.0_dp)/g
      ros_NewF(1) = .TRUE.
      ros_NewF(2) = .TRUE.
      ros_M(1)= (3.0_dp)/(2.0_dp*g)
      ros_M(2)= (1.0_dp)/(2.0_dp*g)
      ros_E(1) = 1.0_dp/(2.0_dp*g)
      ros_E(2) = 1.0_dp/(2.0_dp*g)
      ros_ELO = 2.0_dp
      ros_Alpha(1) = 0.0_dp
      ros_Alpha(2) = 1.0_dp
      ros_Gamma(1) = g
      ros_Gamma(2) =-g
    CASE (2)   ! Ros3
      ros_S = 3
      ros_A(1)= 1.0_dp
      ros_A(2)= 1.0_dp
      ros_A(3)= 0.0_dp
      ros_C(1) = -0.10156171083877702091975600115545E+01_dp
      ros_C(2) =  0.40759956452537699824805835358067E+01_dp
      ros_C(3) =  0.92076794298330791242156818474003E+01_dp
      ros_NewF(1) = .TRUE.
      ros_NewF(2) = .TRUE.
      ros_NewF(3) = .FALSE.
      ros_M(1) =  0.1E+01_dp
      ros_M(2) =  0.61697947043828245592553615689730E+01_dp
      ros_M(3) = -0.42772256543218573326238373806514_dp
      ros_E(1) =  0.5_dp
      ros_E(2) = -0.29079558716805469821718236208017E+01_dp
      ros_E(3) =  0.22354069897811569627360909276199_dp
      ros_ELO = 3.0_dp
      ros_Alpha(1)= 0.0_dp
      ros_Alpha(2)= 0.43586652150845899941601945119356_dp
      ros_Alpha(3)= 0.43586652150845899941601945119356_dp
      ros_Gamma(1)= 0.43586652150845899941601945119356_dp
      ros_Gamma(2)= 0.24291996454816804366592249683314_dp
      ros_Gamma(3)= 0.21851380027664058511513169485832E+01_dp
    CASE (3)   ! Ros4
      ros_S = 4
      ros_A(1) = 0.2000000000000000E+01_dp
      ros_A(2) = 0.1867943637803922E+01_dp
      ros_A(3) = 0.2344449711399156_dp
      ros_A(4) = ros_A(2)
      ros_A(5) = ros_A(3)
      ros_A(6) = 0.0_dp
      ros_C(1) =-0.7137615036412310E+01_dp
      ros_C(2) = 0.2580708087951457E+01_dp
      ros_C(3) = 0.6515950076447975_dp
      ros_C(4) =-0.2137148994382534E+01_dp
      ros_C(5) =-0.3214669691237626_dp
      ros_C(6) =-0.6949742501781779_dp
      ros_NewF(1)  = .TRUE.
      ros_NewF(2)  = .TRUE.
      ros_NewF(3)  = .TRUE.
      ros_NewF(4)  = .FALSE.
      ros_M(1) = 0.2255570073418735E+01_dp
      ros_M(2) = 0.2870493262186792_dp
      ros_M(3) = 0.4353179431840180_dp
      ros_M(4) = 0.1093502252409163E+01_dp
      ros_E(1) =-0.2815431932141155_dp
      ros_E(2) =-0.7276199124938920E-01_dp
      ros_E(3) =-0.1082196201495311_dp
      ros_E(4) =-0.1093502252409163E+01_dp
      ros_ELO  = 4.0_dp
      ros_Alpha(1) = 0.0_dp
      ros_Alpha(2) = 0.1145640000000000E+01_dp
      ros_Alpha(3) = 0.6552168638155900_dp
      ros_Alpha(4) = ros_Alpha(3)
      ros_Gamma(1) = 0.5728200000000000_dp
      ros_Gamma(2) =-0.1769193891319233E+01_dp
      ros_Gamma(3) = 0.7592633437920482_dp
      ros_Gamma(4) =-0.1049021087100450_dp
    CASE (5)   ! Rodas4
      ros_S = 6
      ros_Alpha(1) = 0.000_dp
      ros_Alpha(2) = 0.386_dp
      ros_Alpha(3) = 0.210_dp
      ros_Alpha(4) = 0.630_dp
      ros_Alpha(5) = 1.000_dp
      ros_Alpha(6) = 1.000_dp
      ros_Gamma(1) = 0.2500000000000000_dp
      ros_Gamma(2) =-0.1043000000000000_dp
      ros_Gamma(3) = 0.1035000000000000_dp
      ros_Gamma(4) =-0.3620000000000023E-01_dp
      ros_Gamma(5) = 0.0_dp
      ros_Gamma(6) = 0.0_dp
      ros_A(1) = 0.1544000000000000E+01_dp
      ros_A(2) = 0.9466785280815826_dp
      ros_A(3) = 0.2557011698983284_dp
      ros_A(4) = 0.3314825187068521E+01_dp
      ros_A(5) = 0.2896124015972201E+01_dp
      ros_A(6) = 0.9986419139977817_dp
      ros_A(7) = 0.1221224509226641E+01_dp
      ros_A(8) = 0.6019134481288629E+01_dp
      ros_A(9) = 0.1253708332932087E+02_dp
      ros_A(10) =-0.6878860361058950_dp
      ros_A(11) = ros_A(7)
      ros_A(12) = ros_A(8)
      ros_A(13) = ros_A(9)
      ros_A(14) = ros_A(10)
      ros_A(15) = 1.0_dp
      ros_C(1) =-0.5668800000000000E+01_dp
      ros_C(2) =-0.2430093356833875E+01_dp
      ros_C(3) =-0.2063599157091915_dp
      ros_C(4) =-0.1073529058151375_dp
      ros_C(5) =-0.9594562251023355E+01_dp
      ros_C(6) =-0.2047028614809616E+02_dp
      ros_C(7) = 0.7496443313967647E+01_dp
      ros_C(8) =-0.1024680431464352E+02_dp
      ros_C(9) =-0.3399990352819905E+02_dp
      ros_C(10) = 0.1170890893206160E+02_dp
      ros_C(11) = 0.8083246795921522E+01_dp
      ros_C(12) =-0.7981132988064893E+01_dp
      ros_C(13) =-0.3152159432874371E+02_dp
      ros_C(14) = 0.1631930543123136E+02_dp
      ros_C(15) =-0.6058818238834054E+01_dp
      ros_M(1) = ros_A(7)
      ros_M(2) = ros_A(8)
      ros_M(3) = ros_A(9)
      ros_M(4) = ros_A(10)
      ros_M(5) = 1.0_dp
      ros_M(6) = 1.0_dp
      ros_E(1) = 0.0_dp
      ros_E(2) = 0.0_dp
      ros_E(3) = 0.0_dp
      ros_E(4) = 0.0_dp
      ros_E(5) = 0.0_dp
      ros_E(6) = 1.0_dp
      ros_NewF(1) = .TRUE.
      ros_NewF(2) = .TRUE.
      ros_NewF(3) = .TRUE.
      ros_NewF(4) = .TRUE.
      ros_NewF(5) = .TRUE.
      ros_NewF(6) = .TRUE.
      ros_ELO = 4.0_dp
    CASE (6)   ! Rang3
      ros_S = 4
      ros_A(1) = 5.09052051067020d+00;
      ros_A(2) = 5.09052051067020d+00;
      ros_A(3) = 0.0d0;
      ros_A(4) = 4.97628111010787d+00;
      ros_A(5) = 2.77268164715849d-02;
      ros_A(6) = 2.29428036027904d-01;
      ros_C(1) = -1.16790812312283d+01;
      ros_C(2) = -1.64057326467367d+01;
      ros_C(3) = -2.77268164715850d-01;
      ros_C(4) = -8.38103960500476d+00;
      ros_C(5) = -8.48328409199343d-01;
      ros_C(6) =  2.87009860433106d-01;
      ros_M(1) =  5.22582761233094d+00;
      ros_M(2) = -5.56971148154165d-01;
      ros_M(3) =  3.57979469353645d-01;
      ros_M(4) =  1.72337398521064d+00;
      ros_E(1) = -5.16845212784040d+00;
      ros_E(2) = -1.26351942603842d+00;
      ros_E(3) = -1.11022302462516d-16;
      ros_E(4) =  2.22044604925031d-16;
      ros_Alpha(1) = 0.0d00;
      ros_Alpha(2) = 2.21878746765329d+00;
      ros_Alpha(3) = 2.21878746765329d+00;
      ros_Alpha(4) = 1.55392337535788d+00;
      ros_Gamma(1) =  4.35866521508459d-01;
      ros_Gamma(2) = -1.78292094614483d+00;
      ros_Gamma(3) = -2.46541900496934d+00;
      ros_Gamma(4) = -8.05529997906370d-01;
      ros_NewF(1) = .TRUE.
      ros_NewF(2) = .TRUE.
      ros_NewF(3) = .TRUE.
      ros_NewF(4) = .TRUE.
      ros_ELO = 3.0_dp
    CASE (7)   ! Rodas3_1
      ros_S = 4
      ros_A(1)     =  0.000000000000000_dp
      ros_A(2)     =  0.646601929740551_dp
      ros_A(3)     =  0.409567801987914_dp
      ros_A(4)     =  0.646601929740551_dp
      ros_A(5)     =  0.409567801987914_dp
      ros_A(6)     =  1.000000000000000_dp
      ros_C(1)     =  4.198495621784201_dp
      ros_C(2)     =  3.711590161613010_dp
      ros_C(3)     = -1.787771994729384_dp
      ros_C(4)     =  4.458898153216104_dp
      ros_C(5)     = -2.024095448516552_dp
      ros_C(6)     = -2.626700600119396_dp
      ros_NewF(1)  = .TRUE.
      ros_NewF(2)  = .FALSE.
      ros_NewF(3)  = .TRUE.
      ros_NewF(4)  = .TRUE.
      ros_M(1)     =  0.646601929740551_dp
      ros_M(2)     =  0.409567801987914_dp
      ros_M(3)     =  1.000000000000000_dp
      ros_M(4)     =  1.000000000000000_dp
      ros_E(1)     =  0.000000000000000_dp
      ros_E(2)     =  0.000000000000000_dp
      ros_E(3)     =  0.000000000000000_dp
      ros_E(4)     =  1.000000000000000_dp
      ros_ELO      =  3.000000000000000_dp
      ros_Alpha(1) =  0.000000000000000_dp
      ros_Alpha(2) =  0.000000000000000_dp
      ros_Alpha(3) =  1.000000000000000_dp
      ros_Alpha(4) =  1.000000000000000_dp
      ros_Gamma(1) =  0.515000000000000_dp
      ros_Gamma(2) =  1.628546001287715_dp
      ros_Gamma(3) =  0.000000000000000_dp
      ros_Gamma(4) =  0.000000000000000_dp
    CASE DEFAULT
      IERR = -2               ! Selected Rosenbrock method not implemented
      RETURN
  END SELECT

!~~~>  The maximum number of steps admitted
  IF (ICNTRL(4) == 0) THEN
     Max_no_steps = 200000
  ELSEIF (ICNTRL(4) > 0) THEN
     Max_no_steps=ICNTRL(4)
  ELSE
     IERR = -1                ! Improper value for maximal no of steps
     RETURN
  END IF

!~~~>  Unit roundoff (1+Roundoff>1)
  Roundoff = EPSILON( 0.0_dp )

!~~~>  Lower bound on the step size: (positive value)
  IF (RCNTRL(1) == ZERO) THEN
     Hmin = ZERO
  ELSEIF (RCNTRL(1) > ZERO) THEN
     Hmin = RCNTRL(1)
  ELSE
     IERR = -3                ! Hmin/Hmax/Hstart must be positive
     RETURN
  END IF
!~~~>  Upper bound on the step size: (positive value)
  IF (RCNTRL(2) == ZERO) THEN
     Hmax = ABS(Tend-Tstart)
  ELSEIF (RCNTRL(2) > ZERO) THEN
     Hmax = MIN(ABS(RCNTRL(2)),ABS(Tend-Tstart))
  ELSE
     IERR = -3
     RETURN
  END IF
!~~~>  Starting step size: (positive value)
  IF (RCNTRL(3) == ZERO) THEN
     Hstart = MAX(Hmin,DeltaMin)
  ELSEIF (RCNTRL(3) > ZERO) THEN
     Hstart = MIN(ABS(RCNTRL(3)),ABS(Tend-Tstart))
  ELSE
     IERR = -3
     RETURN
  END IF
!~~~>  Step size can be changed s.t.  FacMin < Hnew/Hold < FacMax
  IF (RCNTRL(4) == ZERO) THEN
     FacMin = 0.2_dp
  ELSEIF (RCNTRL(4) > ZERO) THEN
     FacMin = RCNTRL(4)
  ELSE
     IERR = -4                ! FacMin/FacMax/FacRej must be positive
     RETURN
  END IF
  IF (RCNTRL(5) == ZERO) THEN
     FacMax = 6.0_dp
  ELSEIF (RCNTRL(5) > ZERO) THEN
     FacMax = RCNTRL(5)
  ELSE
     IERR = -4
     RETURN
  END IF
!~~~>   FacRej: Factor to decrease step after 2 succesive rejections
  IF (RCNTRL(6) == ZERO) THEN
     FacRej = 0.1_dp
  ELSEIF (RCNTRL(6) > ZERO) THEN
     FacRej = RCNTRL(6)
  ELSE
     IERR = -4
     RETURN
  END IF
!~~~>   FacSafe: Safety Factor in the computation of new step size
  IF (RCNTRL(7) == ZERO) THEN
     FacSafe = 0.9_dp
  ELSEIF (RCNTRL(7) > ZERO) THEN
     FacSafe = RCNTRL(7)
  ELSE
     IERR = -4
     RETURN
  END IF
!~~~>  Check if tolerances are reasonable
  DO i=1,UplimTol
     IF ( (AbsTol(i) <= ZERO) .OR. (RelTol(i) <= 10.0_dp*Roundoff) &
          .OR. (RelTol(i) >= 1.0_dp) ) THEN
        IERR = -5             ! Improper tolerance values
        RETURN
     END IF
  END DO

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!~~~> ros_Integrator
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

!~~~>  Initial preparations
  T = Tstart
  RSTATUS(Nhexit) = ZERO
  H = MIN( MAX(ABS(Hmin),ABS(Hstart)) , ABS(Hmax) )
  IF (ABS(H) <= 10.0_dp*Roundoff) H = DeltaMin

  IF (Tend  >=  Tstart) THEN
     Direction = +1
  ELSE
     Direction = -1
  END IF
  H = Direction*H

  RejectLastH=.FALSE.
  RejectMoreH=.FALSE.

!~~~> Time loop begins below

TimeLoop: DO WHILE ( (Direction > 0).AND.((T-Tend)+Roundoff <= ZERO) &
       .OR. (Direction < 0).AND.((Tend-T)+Roundoff <= ZERO) )

  IF ( ISTATUS(Nstp) > Max_no_steps ) THEN  ! Too many steps
     IERR = -6
     RETURN
  END IF
  IF ( ((T+0.1_dp*H) == T).OR.(H <= Roundoff) ) THEN  ! Step size too small
     IERR = -7
     RETURN
  END IF

!~~~>  Limit H if necessary to avoid going beyond Tend
  H = MIN(H,ABS(Tend-T))

!~~~>   Compute the function at current time
  CALL Batch_FunTemplate( Y, FIX, RCONST, Fcn0, P, D )
  ISTATUS(Nfun) = ISTATUS(Nfun) + 1

!~~~>  Compute the function derivative with respect to T
!~~~>  (ros_FunTimeDerivative; RCONST is fixed, so the function is
!~~~>  evaluated with the same inputs, as the standard integrator does
!~~~>  when the Update_* calls are switched off)
  IF (.NOT.Autonomous) THEN
     Delta = SQRT(Roundoff)*MAX(DeltaMinT,ABS(T))
     CALL Batch_FunTemplate( Y, FIX, RCONST, dFdT, P, D )
     ISTATUS(Nfun) = ISTATUS(Nfun) + 1
     DO i = 1, NVAR
        dFdT(i) = dFdT(i) - Fcn0(i)
     ENDDO
     DO i = 1, NVAR
        dFdT(i) = dFdT(i) * (ONE/Delta)
     ENDDO
  END IF

!~~~>   Compute the Jacobian at current time
  CALL Batch_JacTemplate( Y, FIX, RCONST, Jac0 )
  ISTATUS(Njac) = ISTATUS(Njac) + 1

!~~~>  Repeat step calculation until current step accepted
UntilAccepted: DO

!~~~>  ros_PrepareMatrix: Ghimj = 1/(H*gamma(1)) - Jac0, LU-decomposed;
!~~~>  halve H and retry if singular, up to 5 consecutive times
  Nconsecutive = 0
  Singular = .TRUE.
  DO WHILE (Singular)
     DO i = 1, LU_NONZERO
        Ghimj(i) = -Jac0(i)
     ENDDO
     ghinv = ONE/(Direction*H*ros_Gamma(1))
     CALL Batch_AddDiag( Ghimj, ghinv )
     CALL KppDecomp( Ghimj, ising )
     ISTATUS(Ndec) = ISTATUS(Ndec) + 1
     IF (ising == 0) THEN
        Singular = .FALSE.
     ELSE
        ISTATUS(Nsng) = ISTATUS(Nsng) + 1
        Nconsecutive = Nconsecutive+1
        Singular = .TRUE.
        IF (Nconsecutive <= 5) THEN
           H = H*HALF
        ELSE
           EXIT
        END IF
     END IF
  END DO
  IF (Singular) THEN ! More than 5 consecutive failed decompositions
     IERR = -8
     RETURN
  END IF

!~~~>   Compute the stages
Stage: DO istage = 1, ros_S

     ! Current istage offset. Current istage vector is K(ioffset+1:ioffset+N)
     ioffset = NVAR*(istage-1)

     ! For the 1st istage the function has been computed previously
     IF ( istage == 1 ) THEN
        DO i = 1, NVAR
           Fcn(i) = Fcn0(i)
        ENDDO
     ! istage>1 and a new function evaluation is needed at the current istage
     ELSEIF ( ros_NewF(istage) ) THEN
        DO i = 1, NVAR
           Ynew(i) = Y(i)
        ENDDO
        DO j = 1, istage-1
           aa = ros_A((istage-1)*(istage-2)/2+j)
           DO i = 1, NVAR
              Ynew(i) = Ynew(i) + aa * K(NVAR*(j-1)+i)
           ENDDO
        END DO
        CALL Batch_FunTemplate( Ynew, FIX, RCONST, Fcn, P, D )
        ISTATUS(Nfun) = ISTATUS(Nfun) + 1
     END IF ! if istage == 1 elseif ros_NewF(istage)
     DO i = 1, NVAR
        K(ioffset+i) = Fcn(i)
     ENDDO
     DO j = 1, istage-1
        HC = ros_C((istage-1)*(istage-2)/2+j)/(Direction*H)
        DO i = 1, NVAR
           K(ioffset+i) = K(ioffset+i) + HC * K(NVAR*(j-1)+i)
        ENDDO
     END DO
     IF ((.NOT. Autonomous).AND.(ros_Gamma(istage).NE.ZERO)) THEN
        HG = Direction*H*ros_Gamma(istage)
        DO i = 1, NVAR
           K(ioffset+i) = K(ioffset+i) + HG * dFdT(i)
        ENDDO
     END IF
     CALL KppSolve( Ghimj, K(ioffset+1:ioffset+NVAR) )
     ISTATUS(Nsol) = ISTATUS(Nsol) + 1

  END DO Stage

!~~~>  Compute the new solution
  DO i = 1, NVAR
     Ynew(i) = Y(i)
  ENDDO
  DO j=1,ros_S
     DO i = 1, NVAR
        Ynew(i) = Ynew(i) + ros_M(j) * K(NVAR*(j-1)+i)
     ENDDO
  END DO

!~~~>  Compute the error estimation
  DO i = 1, NVAR
     Yerr(i) = ZERO
  ENDDO
  DO j=1,ros_S
     DO i = 1, NVAR
        Yerr(i) = Yerr(i) + ros_E(j) * K(NVAR*(j-1)+i)
     ENDDO
  END DO

!~~~>  ros_ErrorNorm: scaled norm of Yerr over the non-passive species
  Err = ZERO
  IF ( VectorTol ) THEN
     DO idx = 1, Batch_NPS_Count
        i     = Batch_NPS_Indices(idx)
        Ymax  = MAX( ABS( Y(i) ), ABS( Ynew(i) ) )
        Scale = AbsTol(i) + RelTol(i) * Ymax
        Err   = Err + ( Yerr(i) / Scale )**2
     ENDDO
  ELSE
     DO idx = 1, Batch_NPS_Count
        i     = Batch_NPS_Indices(idx)
        Ymax  = MAX( ABS( Y(i) ), ABS( Ynew(i) ) )
        Scale = AbsTol(1) + RelTol(1) * Ymax
        Err   = Err + ( Yerr(i) / Scale )**2
     ENDDO
  ENDIF
  Err = SQRT( Err / Batch_NPS_Count )
  Err = MAX( Err, 1.0d-10 )

!~~~> New step size is bounded by FacMin <= Hnew/H <= FacMax
  Fac  = MIN(FacMax,MAX(FacMin,FacSafe/Err**(ONE/ros_ELO)))
  Hnew = H*Fac

!~~~>  Check the error magnitude and adjust step size
  ISTATUS(Nstp) = ISTATUS(Nstp) + 1
  IF ( (Err <= ONE).OR.(H <= Hmin) ) THEN  !~~~> Accept step
     ISTATUS(Nacc) = ISTATUS(Nacc) + 1
     IF (ICNTRL(16) == 1) THEN
        ! new value is non-negative:
        DO i = 1, NVAR
           Y(i) = MAX(Ynew(i),ZERO)
        ENDDO
     ELSE
        DO i = 1, NVAR
           Y(i) = Ynew(i)
        ENDDO
     ENDIF
     T = T + Direction*H
     Hnew = MAX(Hmin,MIN(Hnew,Hmax))
     IF (RejectLastH) THEN  ! No step size increase after a rejected step
        Hnew = MIN(Hnew,H)
     END IF
     RSTATUS(Nhexit) = H
     RSTATUS(Nhnew)  = Hnew
     RSTATUS(Ntexit) = T
     RejectLastH = .FALSE.
     RejectMoreH = .FALSE.
     H = Hnew
     EXIT UntilAccepted ! EXIT THE LOOP: WHILE STEP NOT ACCEPTED
  ELSE           !~~~> Reject step
     IF (RejectMoreH) THEN
        Hnew = H*FacRej
     END IF
     RejectMoreH = RejectLastH
     RejectLastH = .TRUE.
     H = Hnew
     IF (ISTATUS(Nacc) >= 1)  ISTATUS(Nrej) = ISTATUS(Nrej) + 1
  END IF ! Err <= 1

  END DO UntilAccepted

  END DO TimeLoop

!~~~> Successful exit
  IERR = 1  !~~~> The integration was successful

END SUBROUTINE Batch_Rosenbrock

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
SUBROUTINE Batch_FunTemplate( Y, FIX, RCONST, Ydot, P, D )
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!  ODE function: the same call as FunTemplate in int/rosenbrock.f90
!  (Fun or Fun_SPLIT, per #FUNCTION), without the Update_* calls
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  USE KPP_ROOT_BatchFunction, ONLY : Fun, Fun_SPLIT
!$acc routine seq
  KPP_REAL, INTENT(IN)    :: Y(NVAR), FIX(NFIX), RCONST(NREACT)
  KPP_REAL, INTENT(OUT)   :: Ydot(NVAR)
  KPP_REAL, INTENT(INOUT) :: P(NVAR), D(NVAR)

  CALL KPP_FUN_OR_FUN_SPLIT

END SUBROUTINE Batch_FunTemplate

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
SUBROUTINE Batch_JacTemplate( Y, FIX, RCONST, Jcb )
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!  Sparse ODE Jacobian, without the Update_* calls
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  USE KPP_ROOT_BatchJacobian, ONLY : Jac_SP
!$acc routine seq
  KPP_REAL, INTENT(IN)  :: Y(NVAR), FIX(NFIX), RCONST(NREACT)
  KPP_REAL, INTENT(OUT) :: Jcb(LU_NONZERO)

  CALL Jac_SP( Y, FIX, RCONST, Jcb )

END SUBROUTINE Batch_JacTemplate

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
SUBROUTINE Batch_AddDiag( Ghimj, ghinv )
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!  Adds ghinv to the diagonal of the sparse matrix Ghimj
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  USE KPP_ROOT_JacobianSP, ONLY : LU_DIAG
!$acc routine seq
  KPP_REAL, INTENT(INOUT) :: Ghimj(LU_NONZERO)
  KPP_REAL, INTENT(IN)    :: ghinv
  INTEGER :: i

  DO i = 1, NVAR
     Ghimj(LU_DIAG(i)) = Ghimj(LU_DIAG(i))+ghinv
  END DO

END SUBROUTINE Batch_AddDiag

END MODULE KPP_ROOT_BatchIntegrator
