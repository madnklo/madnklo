      double precision function int_real_virtual_%(isec)d_%(jsec)d(x,wgt)
c     (n+1)-body NNLO integrand for vegas
      use sectors2_module
      implicit none
      INCLUDE 'coupl.inc'
      include 'math.inc'
      include 'nexternal.inc'
      INCLUDE 'input.inc'
      INCLUDE 'run.inc'
      INCLUDE 'cuts.inc'
      INCLUDE 'leg_PDGs.inc'
      INCLUDE 'ngraphs_%(UBgraphs)s.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'qcd_power.inc'
      INCLUDE 'nsquaredSO.inc'
      INCLUDE 'rv_mapped_labels_common.inc'
      integer i,ierr
      integer ntest
      parameter(ntest=20)
      integer ntested
c     number of tests done (testRV, testI1_I12 and poles_RV logs), also
c     read by the driver (--test_only)
      common/c_tests_RV/ntested
      double precision sNLO(nexternal,nexternal)
      double precision sLO(nexternal-1,nexternal-1)
      double precision RVNNLO(-2:0),KRVNNLO(-2:0)
      double precision I1NNLO(-2:0),I12NNLO(-2:0)
      double precision int_rv_i1, int_krv_i12
c     TODO: understand x(mxdim) definition by Vegas
      integer, parameter :: mxdim = 30
      double precision x(mxdim)
      double precision wgt,wgt_chan,fpl,dv,dI1
      common/c_dI1/dI1
      logical dotechcut
      logical doplot
      common/cdoplot/doplot
      integer ich,nfail
      character*8 failure_stage
      common/comich/ich
      common/cfailure_count/nfail
      common/cfailure_stage/failure_stage
      logical docut,real_cut
      integer iU,iS,iB,iA
      common/cNLOmaplabels/iU,iS,iB,iA
      integer isec,jsec,ksec,lsec,iref
      common/csecindices/isec,jsec,ksec,lsec,iref
      double precision p(0:3,nexternal)
      double precision pb(0:3,nexternal-1)
      double precision xjac,xjacB
      double precision sCM
      common/cscm/sCM
      integer nitRV
      common/iterations/nitRV
      integer %(NNLO_RV_proc_str)sfl_factor
      common/%(NNLO_RV_proc_str)sflavour_factor/%(NNLO_RV_proc_str)sfl_factor
      double precision dummy_ans(0:1),ans(0:1) !TODO SET CORRECTLY RANGE OF ANS
      double precision alphas, alpha_qcd
      integer, parameter :: hel=-1
      logical firsttime
      data firsttime/.true./
      save firsttime
      logical init
      data init/.true./
      integer matelem_array_dim
      real*8 , allocatable :: matelem(:,:)
      integer returncode
      integer nsquaredso_loop
      real*8 , allocatable :: prec_found(:)
      double precision pmass(nexternal)
      include 'pmass.inc'
c
c     call initialisation function
      if(firsttime)then
         call initialise_sector()
c        there are no momenta yet (p is not set): this call initialises
c        the matrix element, with the fixed reference scale
         call set_mur(muR_over_ref*muR_ref_fixed)
         call %(NNLO_RV_proc_str)sme_accessor_hook(p,hel,alphas_current,ans)
         firsttime=.false.
      endif
c
c     initialise
      int_real_virtual_%(isec)d_%(jsec)d=0d0
      WGT_CHAN=1d0
      int_rv_i1=0d0
c
c     phase-space tests (for double pole, single pole, finite part)
      if(ntested.lt.ntest)then
         ntested=ntested+1
         call test_RV_%(isec)d_%(jsec)d(ntested)
c        (the tests call the counterterms: drop their contributions)
         call sv_point_reset()
      endif
c
c     phase space and invariants
      call phase_space_npo(x,iU,iS,iB,iA,p,pb,xjac,xjacB)
      if(xjac.eq.0d0.or.xjacB.eq.0d0) then
         write(77,*) 'int_real_virtual: '
         write(77,*) 'Jacobians = 0 in phase space ', xjac, xjacB
         goto 999
      endif
      call invariants_from_p(p,nexternal,sNLO,ierr)
      if(ierr.ne.0) then
         nfail=nfail+1
         write(77,*)'ierr failure: RV',ierr,ich,failure_stage
         write(77,*) 'int_real_virtual: '
         write(77,*) 'Wrong (n+1)-body invariants ', sNLO
         goto 999
      endif
      call invariants_from_p(pb,nexternal-1,sLO,ierr)
      if(ierr.ne.0) then
         nfail=nfail+1
         write(77,*)'ierr failure: RV',ierr,ich,failure_stage
         write(77,*) 'int_real_virtual: '
         write(77,*) 'Wrong n-body invariants ', sLO
         goto 999
      endif
      sCM=sNLO(1,2)
      if(sCM.le.0d0.or.abs(sCM-sLO(1,2))/sCM.gt.1d-8)then
         write(77,*) 'int_real_virtual: '
         write(77,*) 'Wrong sCM ', sLO(1,2),sCM
         goto 999
      endif
c
c     tiny technical phase-space cut to avoid fluctuations
      if(dotechcut(snlo,nexternal,tiny1)) goto 999
c
c     real sector function
      call get_sig2(snlo,nexternal)
      call get_W_NLO(isec,jsec)
c
c     possible cuts
      real_cut=docut(p,nexternal,leg_pdgs,1)
      if(real_cut)goto 555
c
c     real virtual
      if (init) then
         init=.false.
         call %(long_proc_prefix)sget_answer_dimension(matelem_array_dim)
         allocate(matelem(0:3,0:matelem_array_dim))
         call %(long_proc_prefix)sget_nsqso_loop(nsquaredso_loop)
         allocate(prec_found(0:nsquaredso_loop))
      endif
c
c     renormalisation scale for the (n+1)-body kinematics
c     (set_mur also updates MU_R and the couplings used by MadLoop)
      call set_mur_from_momenta(p,nexternal,leg_pdgs)
      alphas=alphas_current
      CALL %(long_proc_prefix)sSLOOPMATRIX_THRES(P,MATELEM,-1.0D0,PREC_FOUND,RETURNCODE)
      RVNNLO(-2:0) = [(MATELEM(i,0), i=3,1,-1)]
      do i=-2,0
         if(abs(RVNNLO(i)).ge.huge(1d0).or.isnan(RVNNLO(i)))then
            write(77,*) 'int_real_virtual: '
            write(77,*) 'Wrong RVNNLO at eps^',i,' : ', RVNNLO(i)
            goto 999
         endif
      enddo
c
c     1-unresolved integrated counterterm
      call int_counter_I1_NNLO_%(isec)d_%(jsec)d(p,sNLO,sLO,I1NNLO,ierr)
      if(ierr.ne.0)then
         nfail=nfail+1
         write(77,*)'ierr failure: RV',ierr,ich,failure_stage
         goto 999
      endif
c
c     pole-free combination RV+I1
      int_rv_i1 = (RVNNLO(0)+I1NNLO(0))*w_nlo*xjac
      int_rv_i1 = int_rv_i1 * %(NNLO_RV_proc_str)sfl_factor
c
c     scale variations and histograms of the real virtual: the logs of
c     muR are given by the poles of RV and I1 and by the coupling
c     renormalisation of RV, which multiplies the real matrix element
c     (and by dI1, see I1)
      call %(NNLO_RV_proc_str)sme_accessor_hook(p,hel,alphas,ans)
      fpl = w_nlo*xjac*%(NNLO_RV_proc_str)sfl_factor*wgt_chan
      dv = RVNNLO(-1)+I1NNLO(-1)+dI1+(born_qcd_power+1)*beta0/2d0*alphas/2d0/pi*ans(0)
      call nnlo_fill(int_rv_i1*wgt_chan,fpl*dv,fpl*(RVNNLO(-2)+I1NNLO(-2))/2d0,born_qcd_power+2,wgt,p,sNLO,nexternal,leg_pdgs)
 555  continue
c
c     real-virtual counterterm
      call local_RV_counter_NNLO_%(isec)d_%(jsec)d(sNLO,p,sLO,pb,wgt,xjac,xjacB,x,KRVNNLO,wgt_chan,ierr)
      if(ierr.ne.0) then
         nfail=nfail+1
         write(77,*)'ierr failure: RV',ierr,ich,failure_stage
         write(77,*) 'int_real_virtual: '
         write(77,*) 'Something wrong in the RV counterterm', KRVNNLO
c        the point gives zero: drop the histogram fills already made for it
         if(doplot)call HwU_discard_point
         goto 999
      endif
c
c     12-unresolved integrated counterterm
      call int_counter_I12_NNLO_%(isec)d_%(jsec)d(p,sNLO,sLO,I12NNLO,ierr)
      if(ierr.ne.0)then
         nfail=nfail+1
         write(77,*)'ierr failure: RV',ierr,ich,failure_stage
c        the point gives zero: drop the histogram fills already made for it
         if(doplot)call HwU_discard_point
         goto 999
      endif

      I12NNLO = I12NNLO * xjac * %(NNLO_RV_proc_str)sfl_factor
c
c     scale variations and histograms of I12: its terms, at the kinematics
c     of their mappings, with the weight they have in the integrand
      call i12_fill_%(isec)d_%(jsec)d(-xjac*%(NNLO_RV_proc_str)sfl_factor*wgt_chan,wgt)

c
c     test coefficients of epsilon poles
      if(ntested.lt.ntest)then
         ntested=ntested+1
         write(50,*)
         write(50,*)'Testing point # ', ntested
         if(.not.real_cut)then
         write(50,*)'Double pole RV, I1, sum', RVNNLO(-2), I1NNLO(-2), RVNNLO(-2)+I1NNLO(-2)
         write(50,*)'Single pole RV, I1, sum', RVNNLO(-1), I1NNLO(-1), RVNNLO(-1)+I1NNLO(-1)
         write(50,*)
         endif
         write(50,*)'Double pole KRV, I12, sum', KRVNNLO(-2), I12NNLO(-2), KRVNNLO(-2)+I12NNLO(-2)
         write(50,*)'Single pole KRV, I12, sum', KRVNNLO(-1), I12NNLO(-1), KRVNNLO(-1)+I12NNLO(-1)
         write(50,*)
         write(50,*)
      endif
c
c     subtraction (phase-space jacobian included in counterterm definition)
      int_krv_i12 = KRVNNLO(0)+I12NNLO(0)
      int_real_virtual_%(isec)d_%(jsec)d = int_rv_i1 - int_krv_i12
      int_real_virtual_%(isec)d_%(jsec)d = int_real_virtual_%(isec)d_%(jsec)d*wgt_chan
 999  return
      end

      subroutine initialise_sector()
      implicit none
      include 'nexternal.inc'
      include 'rv_mapped_labels_common.inc'
      include 'leg_PDGs.inc'
      integer iU,iS,iB,iA
      common/cNLOmaplabels/iU,iS,iB,iA
      integer isec,jsec,ksec,lsec,iref
      common/csecindices/isec,jsec,ksec,lsec,iref
      integer underlying_leg_pdgs(nexternal-1)
      common/c_U_PDGs/UNDERLYING_LEG_PDGS
c
      isec = %(isec)d
      jsec = %(jsec)d
      ksec = 0
      lsec = 0
      iref = %(iref)d
c
c     check we are not in the ISR case
      if(isec.le.2.or.jsec.le.2)then
         write(*,*)'ISR indices in RV initialise sectot',isec,jsec
         stop
      endif
c
c     specify phase-space mapping
      %(mapping_str)s
c
c     configuration files
      call configs_%(strUB)s
      call props_%(strUB)s
      call decaybw_%(strUB)s
      call getleshouche_%(strUB)s
c
c     fill underlying pdgs, labels and flavours
      call get_underlying_pdgs(isec,jsec,ksec,lsec,nexternal-1,underlying_leg_pdgs)
c     initialisation for mapping-label common block
c     initialise labels for R mapping (iU,iS,iB)
      mapped_pair_done=.false.
      call fill_mapped_labels(iU,iS,leg_pdgs,underlying_leg_pdgs)

      return
      end
