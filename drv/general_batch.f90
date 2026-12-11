PROGRAM KPP_ROOT_Driver

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! Driver for mechanisms generated with #BATCH ON.
!
! Integrates NCELL independent cells (copies of the mechanism with
! different initial concentrations) in two ways and checks that the
! results agree bit for bit:
!   (1) one cell at a time with the standard INTEGRATE (ICNTRL(15) = -1,
!       so the rate constants are held fixed over each step);
!   (2) all cells with the batched IntegrateCell, which takes the cell's
!       state as arguments (the loop over cells can be run in parallel).
! IntegrateCell_WS (caller-provided workspace) is checked as well.  This
! is repeated for every Rosenbrock method (ICNTRL(3) = 1..7) and for the
! autonomous and non-autonomous settings (ICNTRL(1)).  Values are compared
! as bit patterns (so NaNs and failed integrations are compared too); the
! program stops with an error code if anything differs.
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

      USE KPP_ROOT_Model
      USE KPP_ROOT_Initialize,      ONLY: Initialize
      USE KPP_ROOT_BatchIntegrator, ONLY: BatchIntegrator_Init,       &
                                          IntegrateCell,              &
                                          IntegrateCell_WS,           &
                                          BATCH_NWK, BATCH_NWJ, BATCH_NWV

      IMPLICIT NONE

      INTEGER, PARAMETER :: NCELL = 8

!~~~> Per-cell state
      KPP_REAL :: C0(NSPEC)                 ! initial concentrations
      KPP_REAL :: Cref(NSPEC,NCELL)         ! standard INTEGRATE
      KPP_REAL :: Ybat(NVAR,NCELL)          ! IntegrateCell
      KPP_REAL :: Yws(NVAR,NCELL)           ! IntegrateCell_WS
      KPP_REAL :: Fcell(NFIX,NCELL), Rcell(NREACT,NCELL)

!~~~> Integrator controls and statistics
      INTEGER  :: ICNTRL(20), ISref(20), ISbat(20), ISws(20)
      KPP_REAL :: RCNTRL(20), RSref(20), RSbat(20), RSws(20)
      INTEGER  :: IEref, IEbat, IEws

!~~~> Workspace for IntegrateCell_WS
      KPP_REAL :: WK(BATCH_NWK), WJ(BATCH_NWJ), WV(BATCH_NWV)

      KPP_REAL :: T
      INTEGER  :: n, method, auto, nStep, nSteps, nDiff, nTotal, nFail

!~~~> Initialization (species with ATOL > 1e25 are "passive")
      STEPMIN = 0.0d0
      STEPMAX = 0.0d0
      RTOL(1:NVAR) = 1.0d-4
      ATOL(1:NVAR) = 1.0d-3
      CALL Initialize( PassiveSpc_ATOL_Threshold = 1.0d25 )
      CALL BatchIntegrator_Init()
      C0 = C

      WRITE(6,'(a,i0,a,i0,a)') 'Batched integrator test: ', NCELL,   &
           ' cells, ', NonPassiveSpc_Count, ' non-passive species'

      nTotal = 0
      DO auto = 0, 1
      DO method = 1, 7

         ICNTRL     = 0
         RCNTRL     = 0.0d0
         ICNTRL(1)  = auto       ! 0 = time-dependent, 1 = autonomous
         ICNTRL(3)  = method     ! Rosenbrock method
         ICNTRL(15) = -1         ! rate constants are set by the caller

!~~~> Different initial concentrations in each cell
         DO n = 1, NCELL
            Cref(:,n)         = C0 * ( 1.0d0 + 0.25d0*(n-1) )
            Cref(NVAR+1:,n)   = C0(NVAR+1:)          ! same fixed species
            Ybat(:,n)         = Cref(1:NVAR,n)
            Yws(:,n)          = Cref(1:NVAR,n)
         ENDDO

         nDiff  = 0
         nFail  = 0
         nSteps = 0
         T      = TSTART
         DO nStep = 1, 12

!~~~> Rate constants for this step (same for both paths)
            DO n = 1, NCELL
               C    = Cref(:,n)
               TIME = T
               CALL Update_SUN()
               CALL Update_RCONST()
               Fcell(:,n) = C(NVAR+1:NSPEC)
               Rcell(:,n) = RCONST
            ENDDO

!~~~> (1) Standard integrator, one cell at a time
            DO n = 1, NCELL
               C      = Cref(:,n)
               RCONST = Rcell(:,n)
               TIME   = T
               CALL INTEGRATE( TIN = T, TOUT = T+DT,                     &
                               ICNTRL_U = ICNTRL, RCNTRL_U = RCNTRL,     &
                               ISTATUS_U = ISref, RSTATUS_U = RSref,     &
                               IERR_U = IEref )
               Cref(:,n) = C
               nSteps    = nSteps + ISref(3)

!~~~> (2) Batched integrator (local and caller-provided workspace)
               CALL IntegrateCell( Ybat(:,n), Fcell(:,n), Rcell(:,n),    &
                                   T, T+DT, ATOL, RTOL, ICNTRL, RCNTRL,  &
                                   ISbat, RSbat, IEbat )
               CALL IntegrateCell_WS( Yws(:,n), Fcell(:,n), Rcell(:,n),  &
                                   T, T+DT, ATOL, RTOL, ICNTRL, RCNTRL,  &
                                   ISws, RSws, IEws, WK, WJ, WV )

!~~~> Compare bit for bit (also when the integration failed)
               IF ( .NOT. SameBits( Ybat(:,n), Cref(1:NVAR,n) ) ) nDiff = nDiff + 1
               IF ( .NOT. SameBits( Yws(:,n),  Cref(1:NVAR,n) ) ) nDiff = nDiff + 1
               IF ( .NOT. SameBits( RSbat(1:3), RSref(1:3) ) .OR.        &
                    .NOT. SameBits( RSws(1:3),  RSref(1:3) ) ) nDiff = nDiff + 1
               IF ( ANY( ISbat(1:8) /= ISref(1:8) ) .OR.                 &
                    ANY( ISws(1:8)  /= ISref(1:8) ) ) nDiff = nDiff + 1
               IF ( IEbat /= IEref .OR. IEws /= IEref ) nDiff = nDiff + 1
               IF ( IEref /= 1 ) nFail = nFail + 1
            ENDDO
            T = T + DT
         ENDDO

         WRITE(6,'(a,i1,a,i1,a,i6,a,i0,a,i0)') ' ICNTRL(3)=', method,  &
              '  ICNTRL(1)=', auto, ':  steps=', nSteps,               &
              '  failed integrations=', nFail, '  mismatches=', nDiff
         nTotal = nTotal + nDiff
      ENDDO
      ENDDO

      IF ( nTotal /= 0 ) THEN
         WRITE(6,'(a,i0,a)') 'FAILED: ', nTotal,                        &
              ' mismatches between batched and standard integrator'
         STOP 1
      ENDIF
      WRITE(6,'(a)') 'PASSED: batched integrator is bit-for-bit '//    &
                     'identical to the standard integrator'

CONTAINS

      LOGICAL FUNCTION SameBits( A, B )
!~~~> .TRUE. if the two arrays have identical bit patterns
        KPP_REAL, INTENT(IN) :: A(:), B(:)
        SameBits = ALL( TRANSFER( A, 1_8, SIZE(A) ) ==                 &
                        TRANSFER( B, 1_8, SIZE(B) ) )
      END FUNCTION SameBits

END PROGRAM KPP_ROOT_Driver
