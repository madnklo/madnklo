      FUNCTION ALPHA_QCD(asmz,nloop,Q)
c
c     Evaluation of strong coupling constant alpha_QCD
c     Author: R.K. Ellis
c
c     q -- scale at which alpha_QCD is to be evaluated
c
c-- common block alfas.inc
c     asmz -- value of alpha_QCD at the mass of the Z-boson
c     nloop -- the number of loops (1,2, or 3) at which beta 
c
c     function is evaluated to determine running.
c     the values of the cmass and the bmass should be set
c     in common block qmass.
c
c     Number of flavours (nfrun, common alphas_flavours, set by setrun.f
c     from the run_card parameter alphas_nf): asmz is always the value
c     with 5 flavours at MZ. With nfrun = 5, 5 flavours run above bmass,
c     4 between cmass and bmass, 3 below. With nfrun = 4 (3), the
c     coupling with 4 (3) flavours is returned also above bmass (cmass),
c     matched to the one with 5 flavours at bmass (and cmass): it is the
c     one that goes with matrix elements in which the heavier quarks
c     are massive and decoupled (loop_sm: massive b, nfrun = 4).
c     Matching at the pole masses: continuous with nloop < 3, with the
c     two-loop constant a(nf-1) = a(nf)*(1-7/24*(a(nf)/pi)**2) with
c     nloop = 3.
c
c     Below QMIN = 1 GeV alpha_QCD is frozen at its value at QMIN (the
c     running reaches the Landau pole at a few hundred MeV). With a
c     dynamical scale such values are reached only by kinematics that
c     are then rejected by the cuts (e.g. a cut mapped Born, HT -> 0) or
c     by the tests of the limits, which have no cuts.
C-----------------------------------------------------------------------------

      IMPLICIT NONE
c
      DOUBLE PRECISION Q,Q1,QMIN,T,AMZ0,AMB,AMC,ALPHA_QCD
      PARAMETER(QMIN=1D0)
      DOUBLE PRECISION ASMZ,AS_OUT
      INTEGER NLOOP,NLOOP0,NF3,NF4,NF5
      PARAMETER(NF5=5,NF4=4,NF3=3)
C
      DOUBLE PRECISION       CMASS,BMASS
      COMMON/QMASS/CMASS,BMASS
      DATA CMASS,BMASS/1.42D0,4.7D0/  ! HEAVY QUARK MASSES FOR THRESHOLDS
C
      DOUBLE PRECISION ZMASS
      DATA ZMASS/91.188D0/
C
      INTEGER NFRUN
      COMMON/ALPHAS_FLAVOURS/NFRUN
      DATA NFRUN/5/
      DOUBLE PRECISION PI,CDEC
      PARAMETER(PI=3.141592653589793D0,CDEC=7D0/24D0)
C
      SAVE AMZ0,NLOOP0,AMB,AMC
      DATA AMZ0,NLOOP0/0D0,0/
      IF (Q .LE. 0D0) THEN 
         WRITE(6,*) 'q .le. 0 in alpha_QCD'
         WRITE(6,*) 'q= ',Q
         STOP
      ENDIF
      IF (asmz .LE. 0D0) THEN 
         WRITE(6,*) 'asmz .le. 0 in alpha_QCD',asmz
c         WRITE(6,*) 'continue with asmz=0.1185'
         STOP
         asmz=0.1185D0
      ENDIF
      IF (CMASS .LE. 0.3D0) THEN 
         WRITE(6,*) 'cmass .le. 0.3GeV in alpha_QCD',CMASS
c         WRITE(6,*) 'continue with cmass=1.5GeV?'
         STOP
         CMASS=1.42D0
      ENDIF
      IF (BMASS .LE. 0D0) THEN 
         WRITE(6,*) 'bmass .le. 0 in alpha_QCD',BMASS
         WRITE(6,*) 'COMMON/QMASS/CMASS,BMASS'
         STOP
         BMASS=4.7D0
      ENDIF
c--- establish value of coupling at b- and c-mass and save
      IF ((asmz .NE. AMZ0) .OR. (NLOOP .NE. NLOOP0)) THEN
         AMZ0=asmz
         NLOOP0=NLOOP
         T=2D0*LOG(BMASS/ZMASS)
         CALL NEWTON1(T,asmz,AMB,NLOOP,NF5)
         IF(NLOOP.EQ.3)AMB=AMB*(1D0-CDEC*(AMB/PI)**2)
         T=2D0*LOG(CMASS/BMASS)
         CALL NEWTON1(T,AMB,AMC,NLOOP,NF4)
         IF(NLOOP.EQ.3)AMC=AMC*(1D0-CDEC*(AMC/PI)**2)
      ENDIF

c--- evaluate strong coupling at scale q
      Q1=MAX(Q,QMIN)
      IF (Q1 .LT. BMASS .OR. NFRUN .LT. NF5) THEN
           IF (Q1 .LT. CMASS .OR. NFRUN .LT. NF4) THEN
             T=2D0*LOG(Q1/CMASS)
             CALL NEWTON1(T,AMC,AS_OUT,NLOOP,NF3)
           ELSE
             T=2D0*LOG(Q1/BMASS)
             CALL NEWTON1(T,AMB,AS_OUT,NLOOP,NF4)
           ENDIF
      ELSE
      T=2D0*LOG(Q1/ZMASS)
      CALL NEWTON1(T,asmz,AS_OUT,NLOOP,NF5)
      ENDIF
      ALPHA_QCD=AS_OUT
      RETURN
      END


      SUBROUTINE NEWTON1(T,A_IN,A_OUT,NLOOP,NF)
C     Author: R.K. Ellis

c---  calculate a_out using nloop beta-function evolution 
c---  with nf flavours, given starting value as-in
c---  given as_in and logarithmic separation between 
c---  input scale and output scale t.
c---  Evolution is performed using Newton's method,
c---  with a precision given by tol.

      IMPLICIT NONE

      INTEGER NLOOP,NF
      DOUBLE PRECISION T,A_IN,A_OUT,AS,TOL,F2,F3,F,FP,DELTA
      DOUBLE PRECISION B0(3:5),C1(3:5),C2(3:5),DEL(3:5)
      PARAMETER(TOL=5.D-4)
C---     B0=(11.-2.*NF/3.)/4./PI
      DATA B0/0.716197243913527D0,0.66314559621623D0,0.61009394851893D0/
C---     C1=(102.D0-38.D0/3.D0*NF)/4.D0/PI/(11.D0-2.D0/3.D0*NF)
      DATA C1/.565884242104515D0,0.49019722472304D0,0.40134724779695D0/
C---     C2=(2857.D0/2.D0-5033*NF/18.D0+325*NF**2/54)
C---     /16.D0/PI**2/(11.D0-2.D0/3.D0*NF)
      DATA C2/0.453013579178645D0,0.30879037953664D0,0.14942733137107D0/
C---     DEL=SQRT(4*C2-C1**2)
      DATA DEL/1.22140465909230D0,0.99743079911360D0,0.66077962451190D0/
      F2(AS)=1D0/AS+C1(NF)*LOG((C1(NF)*AS)/(1D0+C1(NF)*AS))
      F3(AS)=1D0/AS+0.5D0*C1(NF)
     & *LOG((C2(NF)*AS**2)/(1D0+C1(NF)*AS+C2(NF)*AS**2))
     & -(C1(NF)**2-2D0*C2(NF))/DEL(NF)
     & *ATAN((2D0*C2(NF)*AS+C1(NF))/DEL(NF))

           
      A_OUT=A_IN/(1D0+A_IN*B0(NF)*T)
      IF (NLOOP .EQ. 1) RETURN
      A_OUT=A_IN/(1D0+B0(NF)*A_IN*T+C1(NF)*A_IN*LOG(1D0+A_IN*B0(NF)*T))
      IF (A_OUT .LT. 0D0) AS=0.3D0
 30   AS=A_OUT

      IF (NLOOP .EQ. 2) THEN
      F=B0(NF)*T+F2(A_IN)-F2(AS)
      FP=1D0/(AS**2*(1D0+C1(NF)*AS))
      ENDIF
      IF (NLOOP .EQ. 3) THEN
      F=B0(NF)*T+F3(A_IN)-F3(AS)
      FP=1D0/(AS**2*(1D0+C1(NF)*AS+C2(NF)*AS**2))
      ENDIF
      A_OUT=AS-F/FP
      DELTA=ABS(F/FP/AS)
      IF (DELTA .GT. TOL) GO TO 30
      RETURN
      END


C-----------------------------------------------------------------------------
C
