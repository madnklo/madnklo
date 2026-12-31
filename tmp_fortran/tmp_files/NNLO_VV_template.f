      DOUBLE PRECISION FUNCTION INT_DOUBLE_VIRTUAL(X,WGT)
C     n-body NNLO integrand for vegas
      IMPLICIT NONE
      INCLUDE 'nexternal.inc'
      INCLUDE 'coupl.inc'
      INCLUDE 'math.inc'
      INCLUDE 'input.inc'
      INCLUDE 'run.inc'
      INCLUDE 'cuts.inc'
      INCLUDE 'ngraphs.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'nsquaredSO.inc'
      INCLUDE 'leg_PDGs.inc'
      INCLUDE 'qcd_power.inc'
      INTEGER NDIM,IERR,IEVT,NTHRES,I
      SAVE IEVT,NTHRES
      INTEGER NITVV
      COMMON/NITERATIONSV/NITVV
      DOUBLE PRECISION INT_VV,VVNNLO(-4:0)
      DOUBLE PRECISION I2NNLO(-4:0),IRVNNLO(-4:0)
C     NLO virtual and its integrated counterterm (scale variations)
      DOUBLE PRECISION VNLO(-2:0),INLO(-2:0),BLOI,DIRV,A2PI,DVSV,DDVSV,FSV
      DOUBLE PRECISION SLO(NEXTERNAL,NEXTERNAL)
C     TODO: understand x(mxdim) definition by Vegas
      INTEGER, PARAMETER :: MXDIM = 30
      DOUBLE PRECISION X(MXDIM)
      DOUBLE PRECISION WGT,WGTS(SV_MAXWGT),WGTPL
      LOGICAL DOPLOT, DOCUT
      COMMON/CDOPLOT/DOPLOT
      DOUBLE PRECISION P(0:3,NEXTERNAL)
      DOUBLE PRECISION XJAC
      INTEGER FL_FACTOR
      COMMON/FLAVOUR_FACTOR/FL_FACTOR
      DOUBLE PRECISION ANS(0:1)  !TODO SET CORRECTLY RANGE OF ANS 
      DOUBLE PRECISION ALPHAS, ALPHA_QCD
      INTEGER, PARAMETER :: HEL=-1
      LOGICAL INIT
      DATA INIT/.TRUE./
      COMMON/INITCHECKSA/INIT
      INTEGER MATELEM_ARRAY_DIM
      REAL*8 , ALLOCATABLE :: MATELEM(:,:)
      REAL*8 SQRTS,AO2PI,TOTMASS
C     sqrt(s)= center of mass energy 
      REAL*8 PIN(0:3), POUT(0:3)
      CHARACTER*120 BUFF(NEXTERNAL)
      INTEGER RETURNCODE, UNITS, TENS, HUNDREDS
      INTEGER NSQUAREDSO_LOOP
      REAL*8 , ALLOCATABLE :: PREC_FOUND(:)
      REAL*8 BLO, pref, mu2, lmu
      integer ntested,ntest
      parameter(ntest=20)
c     number of pole tests done (test_poles_VV.log), also read by the
c     driver (--test_only)
      common/c_test_poles_VV/ntested
C     
C     GLOBAL VARIABLES
C     
C     This is from ML code for the list of split orders selected by
C     the process definition
C     
      INTEGER NLOOPCHOSEN
      CHARACTER*20 CHOSEN_LOOP_SO_INDICES(NSQUAREDSO)
      LOGICAL CHOSEN_LOOP_SO_CONFIGS(NSQUAREDSO)
      COMMON/%(long_proc_prefix)sCHOSEN_LOOP_SQSO/CHOSEN_LOOP_SO_CONFIGS
      INTEGER NBORNCHOSEN
      CHARACTER*20 CHOSEN_BORN_SO_INDICES(NSQSO_BORN)
      LOGICAL CHOSEN_BORN_SO_CONFIGS(NSQSO_BORN)
      COMMON/%(long_proc_prefix)sCHOSEN_BORN_SQSO/CHOSEN_BORN_SO_CONFIGS
      integer iconfig,mincfig,maxcfig,invar


      integer NGRAPHS2
      double precision amp2(N_MAX_CG)
      COMMON/TO_AMP2/AMP2,NGRAPHS2
      INTEGER ICH
      COMMON/COMICH/ICH
      DOUBLE PRECISION BORN_CHAN_WEIGHT,CHWGT
      EXTERNAL BORN_CHAN_WEIGHT
      integer nfail
      character*8 failure_stage
      common/cfailure_count/nfail
      common/cfailure_stage/failure_stage
      DOUBLE PRECISION PMASS(NEXTERNAL)
      INTEGER NCOLORCORRELATORS
      PARAMETER (NCOLORCORRELATORS=4)
C     
C     Index 0 is the number of correlators to consider and the next
C     indices are which one to consider
      INTEGER COLOR_CORRELATORS_TO_CONSIDER(0:NCOLORCORRELATORS)
      REAL*8 COLOR_CORRELATED_EVALS(NCOLORCORRELATORS, 0:3,0:NSQUAREDSO)
      COMMON/%(long_proc_prefix)sCOLOR_CORRELATIONS/COLOR_CORRELATORS_TO_CONSIDER,COLOR_CORRELATED_EVALS

      INCLUDE 'pmass.inc'
C     
C     EXTERNAL
C
C     
C     initialise
      XJAC = GEVTOPB
      INT_VV = 0D0
      INT_DOUBLE_VIRTUAL = 0D0
      CHWGT = 0D0
      SLO = 0D0
      VVNNLO = 0D0
      I2NNLO = 0D0
      IRVNNLO = 0D0
C     
C     BEGIN CODE
C     
      IF (INIT) THEN
        INIT=.FALSE.
c        CALL %(long_proc_prefix)sGET_ANSWER_DIMENSION(MATELEM_ARRAY_DIM)
c        ALLOCATE(MATELEM(0:3,0:MATELEM_ARRAY_DIM))
c        CALL %(long_proc_prefix)sGET_NSQSO_LOOP(NSQUAREDSO_LOOP)
c        ALLOCATE(PREC_FOUND(0:NSQUAREDSO_LOOP))
      ENDIF
C     
C     Hard coded settings for gen_mom
      iconfig = ich
      mincfig = 1
      maxcfig = 1
      invar = 2
      call configs_born
      call props_born
      call decaybw_born
      call getleshouche_born
      call gen_mom(iconfig,mincfig,maxcfig,invar,xjac,x,p,nexternal)
      IF(XJAC.EQ.0D0) THEN
        WRITE(77,*)'Wrong jacobian in NNLO_VV'
        GOTO 999
      ENDIF

      CALL INVARIANTS_FROM_P(P,NEXTERNAL,SLO,IERR)
      if(ierr.ne.0) then
         nfail=nfail+1
         write(77,*)'ierr failure: VV',ierr,ich,failure_stage
        WRITE(77,*)'Wrong invariants in NNLO_VV', SLO
        GOTO 999
      ENDIF
C     
C     possible cuts
      IF(DOCUT(P,NEXTERNAL,LEG_PDGS,0))GOTO 999
C     
C     renormalisation scale for the n-body kinematics
      CALL SET_MUR_FROM_MOMENTA(P,NEXTERNAL,LEG_PDGS)
      ALPHAS=ALPHAS_CURRENT
      MU2=MUR_CURRENT**2
      PREF=(ALPHAS/(2D0*PI))**2

      
C     
C     call virtual
c      COLOR_CORRELATED_EVALS = 0D0
c      CALL V_ML5_1_1_SLOOPMATRIX_THRES(P,MATELEM,-1.0D0,PREC_FOUND
c     $ ,RETURNCODE)
c     VVNNLO(-4:0) = [(MATELEM(I,0), I=5,1,-1)]

c     Check poles


      VVNNLO(-4) = 2d0*CF**2
      VVNNLO(-3) = CF*(23d0/4d0*3d0-nf/2d0-1d0)
      VVNNLO(-2) = 2d0*CF*((401d0/24d0-13d0*pi**2/8d0)+(-41d0/8d0+7d0/12d0*pi**2)/3d0-nf/9d0-(11d0*3d0-2d0*nf)/6d0*dlog(mu2/SLO(3,4)))
c     Log factors multiplied times the higher-order poles already included for the single pole
      VVNNLO(-1) = CF**2*(2d0*dlog(mu2/SLO(3,4))**3+9d0*dlog(mu2/SLO(3,4))**2+(25d0-7d0*pi**2/3d0)*dlog(mu2/SLO(3,4))+189d0/8d0-3d0*pi**2-6d0*zeta3)+CF*CA*(-(67d0/18d0-pi**2/6d0)*dlog(mu2/SLO(3,4))-961d0/216d0-11d0*pi**2/24d0+13d0/2d0*zeta3)+CF*nf*(5d0/9d0*dlog(mu2/SLO(3,4))+65d0/108d0+pi**2/12d0)
      VVNNLO(-2) = VVNNLO(-2) + VVNNLO(-4)*2d0*dlog(mu2/SLO(3,4))**2+VVNNLO(-3)*2d0*dlog(mu2/SLO(3,4))
      VVNNLO(-3) = VVNNLO(-3)+VVNNLO(-4)*2d0*dlog(mu2/SLO(3,4))
c
c     Finite part, from the two-loop quark form factor. Valid only
c     for a massless q qbar pair (3,4) from a colourless source.
c
c     CONVENTION: the products of poles with the positive powers of
c     epsilon of the one-loop virtual V, that is
c       V(-2)*V(2) + V(-1)*V(1) ,
c     are kept = 0 here, as in IRV (which only has V(-2:0)).
c     They cancel exactly in the sum VV + IRV, since the poles that
c     multiply V are opposite in the two: they have to be dropped
c     in both VV and IRV, never in only one of them.
c     The complete two-loop finite part (e.g. from an external
c     provider) contains them: subtract them before using it here.
c     See the footnote in Sec. 7.2 of 2212.11190.
      lmu = dlog(mu2/SLO(3,4))
      VVNNLO(0) = CF**2*(lmu**4/2d0+3d0*lmu**3+(25d0/2d0-7d0*pi**2/6d0)*lmu**2+(93d0/4d0-5d0*pi**2/2d0-12d0*zeta3)*lmu+511d0/16d0-83d0*pi**2/12d0-15d0*zeta3+67d0*pi**4/120d0)
      VVNNLO(0) = VVNNLO(0) + CF*CA*(-11d0/18d0*lmu**3+(pi**2/6d0-233d0/36d0)*lmu**2+(11d0*pi**2/9d0-2545d0/108d0+13d0*zeta3)*lmu-51157d0/1296d0+1061d0*pi**2/216d0-2d0*pi**4/45d0+313d0*zeta3/18d0)
      VVNNLO(0) = VVNNLO(0) + CF*nf*(lmu**3/9d0+19d0/18d0*lmu**2+(209d0/54d0-2d0*pi**2/9d0)*lmu+4085d0/648d0-91d0*pi**2/108d0+zeta3/9d0)


c     Call Born
      call ME_ACCESSOR_HOOK(P,HEL,ALPHAS,ANS)
      BLO = ANS(0)
c     multi-channel weight of channel ich (born_channels.f), from the
c     AMP2 of this Born call
      CHWGT = BORN_CHAN_WEIGHT(ICH)
      VVNNLO(-4) = VVNNLO(-4)*BLO*pref
      VVNNLO(-3) = VVNNLO(-3)*BLO*pref
      VVNNLO(-2) = VVNNLO(-2)*BLO*pref
      VVNNLO(-1) = VVNNLO(-1)*BLO*pref
      VVNNLO( 0) = VVNNLO( 0)*BLO*pref

      DO I=-4,0
         IF(ABS(VVNNLO(I)).GE.HUGE(1D0).OR.ISNAN(VVNNLO(I)))THEN
            WRITE(77,*) 'int_VV: '
            WRITE(77,*) 'Wrong VVNNLO at eps^',I,' : ', VVNNLO(I)
            GOTO 999
         ENDIF
      ENDDO
C     
C     call counterterm
      CALL INT_COUNTER_I2_NNLO(P,SLO,I2NNLO,IERR)
      if(ierr.ne.0)then
         nfail=nfail+1
         write(77,*)'ierr failure: VV',ierr,ich,failure_stage
         goto 999
      endif
      CALL INT_COUNTER_IRV_NNLO(P,SLO,IRVNNLO,VNLO,DIRV,IERR)
      if(ierr.ne.0)then
         nfail=nfail+1
         write(77,*)'ierr failure: VV',ierr,ich,failure_stage
         goto 999
      endif
C     
C     integrated counterterm of the NLO virtual (NLO_I_*.f, linked from
C     the NLO_V directory), for the scale variations below
      CALL INT_COUNTER_NLO(P,SLO,INLO,BLOI,IERR)
      if(ierr.ne.0)then
         nfail=nfail+1
         write(77,*)'ierr failure: VV',ierr,ich,failure_stage
         goto 999
      endif
C     
C     test coefficients of epsilon poles
      IF(NTESTED.LT.NTEST)THEN
        NTESTED=NTESTED+1
        WRITE(50,*)
        WRITE(50,*)'Testing point # ', NTESTED
        WRITE(50,*)'Quadruple pole VV, I2, IRV, sum', VVNNLO(-4), I2NNLO(-4), IRVNNLO(-4), VVNNLO(-4) + I2NNLO(-4) + IRVNNLO(-4)
        WRITE(50,*)'Triple    pole VV, I2, IRV, sum', VVNNLO(-3), I2NNLO(-3), IRVNNLO(-3), VVNNLO(-3) + I2NNLO(-3) + IRVNNLO(-3)
        WRITE(50,*)'Double    pole VV, I2, IRV, sum', VVNNLO(-2), I2NNLO(-2), IRVNNLO(-2), VVNNLO(-2) + I2NNLO(-2) + IRVNNLO(-2)
        WRITE(50,*)'Single    pole VV, I2, IRV, sum', VVNNLO(-1), I2NNLO(-1), IRVNNLO(-1), VVNNLO(-1) + I2NNLO(-1) + IRVNNLO(-1)
        WRITE(50,*)
      ENDIF
C     
C     subtracted VV
      INT_VV=(VVNNLO(0)+I2NNLO(0)+IRVNNLO(0))*XJAC
C     
C     apply flavour multiplicity factor
      INT_VV=INT_VV*FL_FACTOR
C     Multi channeling
      INT_VV = INT_VV * CHWGT
      INT_DOUBLE_VIRTUAL = INT_VV
C
C     renormalisation-scale variations, with b = born_qcd_power,
C     a = alphas/(2 pi), L = log(k^2):
C     (VV+I2+IRV)(k muR) = r_k^(b+2) [ (VV+I2+IRV)(muR)
C       + (b+1) beta0/2 a (V+I) L - DIRV L
C       + a^2 B ( b (b+1)/2 (beta0/2)^2 L^2 + b beta1/4 L ) ]
C     (V and I contain one power of a). As for V+I, the infrared
C     logarithms cancel, since the poles of VV, I2 and IRV do; the logs
C     left are those of the renormalisation, and DIRV, a term that
C     cancels with RV (see NNLO_IRV_*.f).
      A2PI = ALPHAS/(2D0*PI)
      FSV = XJAC*FL_FACTOR*CHWGT
      DVSV = (BORN_QCD_POWER+1)*BETA0/2D0*A2PI*(VNLO(0)+INLO(0))*FSV
      DVSV = DVSV + (BORN_QCD_POWER*BETA1/4D0*A2PI**2*BLO-DIRV)*FSV
      DDVSV = BORN_QCD_POWER*(BORN_QCD_POWER+1)/2D0*(BETA0/2D0)**2*A2PI**2*BLO*FSV
      CALL SV_ADD_LOG2(INT_DOUBLE_VIRTUAL,DVSV,DDVSV,BORN_QCD_POWER+2)
C     
C     plot
      WGTPL=INT_VV*WGT
      CALL SV_WGTS_LOG2(WGTPL,DVSV*WGT,DDVSV*WGT,BORN_QCD_POWER+2,WGTS)
      IF(DOPLOT)CALL ANALYSIS_FILL(P,SLO,NEXTERNAL,LEG_PDGS,WGTS)
C     
C     print out current run progress
C     999  ievt=ievt+1
C     if(ievt.gt.nthres)then
C     write(*,111)char(13),int(1d2*nthres/(nprodVV*1d0)),' done'
C     nthres=nthres+int(nprodVV/rfactVV)
C     endif
C     111  format(a1,i3,a6,$)
C     
 999  RETURN
      END
