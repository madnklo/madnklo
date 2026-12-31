      double precision function int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d(x,wgt)
c     (n+2)-body NNLO integrand for vegas
      USE SECTORS4_MODULE
      implicit none
      include 'coupl.inc'
      include 'math.inc'
      include 'nexternal.inc'
      include 'qcd_power.inc'
      include 'input.inc'
      include 'run.inc'
      include 'cuts.inc'
      include 'leg_PDGs.inc'
      include 'ngraphs_%(UBgraphs)s.inc'
      integer i
      integer ierr
      integer ievt,nthres,ntest
      integer iunit
      common/ciunitNLO/iunit
      integer ntested
      parameter(ntest=20)
c     number of IR-limit tests done (testRR log), also read by the
c     driver (--test_only)
      common/c_tests_RR/ntested
      save ievt,nthres
      double precision int_double_real_no_cnt
      double precision sNNLO(nexternal,nexternal)
      double precision sNLO(nexternal-1,nexternal-1),sminNLO
      double precision sLO(nexternal-2,nexternal-2)
c      double precision W_NNLO
      double precision RNNLO,KNNLO
c     TODO: understand x(mxdim) definition by Vegas
      integer, parameter :: mxdim = 30
      double precision x(mxdim)
      double precision wgt,wgtpl,wgt_chan
      logical dotechcut
      double precision CSpow(2)
      common/cCSpow/CSpow
      logical doplot
      common/cdoplot/doplot
      logical docut
      integer iU1,iS1,iB1,iA1,iU2,iS2,iB2,iA2
      common/cNNLOmaplabels/iU1,iS1,iB1,iA1,iU2,iS2,iB2,iA2
      integer isec,jsec,ksec,lsec,iref
      common/cpartindices/isec,jsec,ksec,lsec,iref
      integer asec,bsec,csec,dsec
      common/csecindices/asec,bsec,csec,dsec
      double precision p(0:3,nexternal)
      double precision pb(0:3,nexternal-1)
      double precision ptilde(0:3,nexternal-2)
      double precision xjac,xjacB,xjacCS1
      double precision xsave(3)
      common/cxsave/xsave
      integer nitr
      common/iterations/nitr
      integer %(proc_prefix_rr)sfl_factor
      common/%(proc_prefix_rr)sflavour_factor/%(proc_prefix_rr)sfl_factor
      double precision dummy_ans(0:1),ans(0:1) !TODO SET CORRECTLY RANGE OF ANS
      double precision alphas, alpha_qcd
      integer, parameter :: hel=-1
      integer ich
      common/comich/ich
      integer nfail
      character*8 failure_stage
      common/cfailure_count/nfail
      common/cfailure_stage/failure_stage
      double precision  amp2(n_max_cg)
      common/to_amp2/amp2
      logical firsttime
      data firsttime/.true./
      save firsttime
c     true after the first call to the RR matrix element
      logical rr_initialised
      data rr_initialised/.false./
      save rr_initialised
      integer real_mapped_labels(nexternal),Born_mapped_labels(nexternal-1)
      common/c_NNLO_mapped_labels/real_mapped_labels,Born_mapped_labels
      logical test_sector_function
      common/ctestsecfun/test_sector_function
      logical consistency_check
      common/cconscheck/consistency_check
c
C     call initialisation function
      if(firsttime)then
        call initialise_sector()
        firsttime=.false.
      endif
c
c     initialise
      xjac = 0d0
      xjacB = 0d0
      int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d=0d0
      int_double_real_no_cnt=0d0
      RNNLO=0d0
      xsave(1:3)=x(1:3)
      WGT_CHAN=1D0
c
c     phase space and invariants
      call phase_space_npt(x,iU1,iS1,iB1,iA1,iU2,iS2,iB2,iA2,p,pb,ptilde,xjac,xjacB,xjacCS1)
      if(xjac*xjacB*xjacCS1.eq.0d0) then
         write(77,*) 'int_double_real: '
         write(77,*) 'Jacobians = 0 in phase space ', xjac, xjacB, xjacCS1
         goto 999
      endif
      call invariants_from_p(p,nexternal,sNNLO,ierr)
      if(ierr.ne.0) then
         nfail=nfail+1
         write(77,*)'ierr failure: RR',ierr,ich,failure_stage
         write(77,*) 'int_double_real: '
         write(77,*) 'Wrong NNLO invariants ', sNNLO
         goto 999
      endif
      call invariants_from_p(pb,nexternal-1,sNLO,ierr)
      if(ierr.ne.0) then
         nfail=nfail+1
         write(77,*)'ierr failure: RR',ierr,ich,failure_stage
         write(77,*) 'int_double_real: '
         write(77,*) 'Wrong NLO invariants ', sNLO
         goto 999
      endif
      call invariants_from_p(ptilde,nexternal-2,sLO,ierr)
      if(ierr.ne.0) then
         nfail=nfail+1
         write(77,*)'ierr failure: RR',ierr,ich,failure_stage
         write(77,*) 'int_double_real: '
         write(77,*) 'Wrong LO invariants ', sLO
         goto 999
      endif
c
c     tiny technical phase-space cut to avoid fluctuations
      if(dotechcut(snnlo,nexternal,tiny1)) goto 999
c     same cut on the mapped (n+1)-body kinematics: there K1 and K12 are
c     singular while RR is regular, and below y ~ 1d-10 their
c     cancellation is spoiled by rounding (rare huge weights)
      if(dotechcut(snlo,nexternal-1,tiny1)) goto 999
c
c     possible cuts. If RR is cut, the counterterm still needs
c     sigma_ijkl of this point (sector functions) and the quantities
c     set by the first call to the RR matrix element
      IF(DOCUT(P,NEXTERNAL,leg_pdgs,2))then
         call get_sigNNLO(snnlo,nexternal)
         if(.not.rr_initialised)then
            call set_mur_from_momenta(p,nexternal,leg_pdgs)
            alphas=alphas_current
            call %(proc_prefix_rr)sME_ACCESSOR_HOOK(P,HEL,ALPHAS,ANS)
            rr_initialised=.true.
         endif
         GOTO 555
      endif
c
c     test phase-space singularities of matrix elements
      test_sector_function = .false.
      consistency_check = .false.
c     (starting from points that are not already close to a limit)
      if(ntested.lt.ntest.and.min(x(2)**CSpow(2),x(5)**CSpow(2)).gt.1d-2)then
         ntested=ntested+1
         call test_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d(iunit,x)
c        (the tests call the counterterms: drop their contributions)
         call sv_point_reset()
      endif
c
c     renormalisation scale for the (n+2)-body kinematics
      call set_mur_from_momenta(p,nexternal,leg_pdgs)
      alphas=alphas_current
c
c     double real
      call %(proc_prefix_rr)sME_ACCESSOR_HOOK(P,HEL,ALPHAS,ANS)
      rr_initialised=.true.
      RNNLO = ANS(0) * %(proc_prefix_rr)sfl_factor
      if(RNNLO.lt.0d0.or.abs(RNNLO).ge.huge(1d0).or.isnan(RNNLO))then
         write(77,*) 'int_double_real: '
         write(77,*) 'Wrong RNNLO', RNNLO
         goto 999
      endif
c
c     double real sector function
      call get_sigNNLO(snnlo,nexternal)
      call get_W_NNLO(asec,bsec,csec,dsec)
c
c     full double real in sector Wijkl
      int_double_real_no_cnt=RNNLO*W_NNLO*xjac
c
c     scale variations (RR and each term of the counterterm, at the
c     scale of its own kinematics, are proportional to alpha_s^(b+2) and
c     contain no logs of muR) and histograms of the double real
      wgtpl=int_double_real_no_cnt*wgt_chan
      call nnlo_fill(wgtpl,0d0,0d0,born_qcd_power+2,wgt,p,sNNLO,nexternal,leg_pdgs)
 555  continue
c
c     counterterm
      call local_counter_NNLO_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d(sNNLO,p,sNLO,pb,sLO,ptilde,wgt,xjac,xjacB,x,KNNLO,wgt_chan,ierr)
      if(ierr.ne.0) then
         nfail=nfail+1
         write(77,*)'ierr failure: RR',ierr,ich,failure_stage
         write(77,*) 'int_double_real: '
         write(77,*) 'Something wrong in the counterterm', KNNLO
c        the point gives zero: drop the histogram fills already made for it
         if(doplot)call HwU_discard_point
         goto 999
      endif
c
c     subtraction (phase-space jacobian included in counterterm definition)
      int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d = int_double_real_no_cnt-KNNLO
      int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d = int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d*wgt_chan
c
c     print out current run progress
c     TODO: adapt progress bar
c 999  ievt=ievt+1
c      if(ievt.gt.nthres)then
c         write(*,111)char(13),int(1d2*nthres/(nprodR*1d0)),' done'
c         nthres=nthres+int(nprodR/rfactR)
c      endif
c 111  format(a1,i3,a6,$)
c
 999  return
      end



      subroutine initialise_sector()
      implicit none
      include 'nexternal.inc'
      include 'mapped_labels_common.inc'
      include 'leg_PDGs.inc'
      !include 'all_sector_list.inc'
      integer iU1,iS1,iB1,iA1,iU2,iS2,iB2,iA2
      integer i,j,i1,i2,ib3,ib4
      common/cNNLOmaplabels/iU1,iS1,iB1,iA1,iU2,iS2,iB2,iA2
      integer isec,jsec,ksec,lsec,iref
      common/cpartindices/isec,jsec,ksec,lsec,iref
      integer asec,bsec,csec,dsec
      common/csecindices/asec,bsec,csec,dsec
      integer real_leg_pdgs(nexternal-1),born_leg_pdgs(nexternal-2)
      common/C_NNLO_U_PDGS/real_leg_pdgs,born_leg_pdgs
      double precision C_i(nexternal)
      common/ccasimirs/C_i
      include 'all_sector_list.inc'

C
c     cpartindices:
c     each sector-relevant particle -> one index
      isec = %(isec)d
      jsec = %(jsec)d
      ksec = %(ksec)d
      lsec = %(lsec)d
      iref = %(iref)d

c     csecindices:
c     ordered list of particle indices identifying the sector
      asec = %(isec)d
      bsec = %(jsec)d
      csec = %(c3p)d
      dsec = %(d3p)d
c
c     check we are not in the ISR case
      if(asec.le.2.or.bsec.le.2.or.csec.le.2.or.dsec.le.2)then
         write(*,*)'ISR indices',asec,bsec,csec,dsec
      endif
c
c     specify phase-space mapping
      %(mapping_str)s
c     special case: 2 jets, 4p sector --> [ij(bk),kl(bj)]
      if(nexternal.le.6.and.lsec.ne.0) iB2 = iS1
c
c     configuration files
      call configs_%(str_UBorn)s
      call props_%(str_UBorn)s
      call decaybw_%(str_UBorn)s
      call getleshouche_%(str_UBorn)s
      call get_casimirs
c
c     fill underlying pdgs, labels, flavours
      call get_underlying_pdgs(asec,bsec,csec,dsec,nexternal-1,real_leg_pdgs)
      call get_underlying_pdgs(asec,bsec,csec,dsec,nexternal-2,Born_leg_pdgs)
c
c     initialisation for mapping-label common block
c     initialise labels for RR mapping (iU1,iS1,iB1; iU2,iS2,iB2)
      real_pair_done=.false.
      born_pair_done=.false.
      call fill_real_mapped_labels(iU1,iS1,leg_pdgs,real_leg_pdgs)
      call fill_born_mapped_labels(real_labels(iU2,iU1,iS1),real_labels(iS2,iU1,iS1),real_leg_pdgs,born_leg_pdgs)
c
c     fill bar_indices for barred sector functions
      j=1
      do i=1,lensectors
         i1=all_sector_list(1,i)
         i2=all_sector_list(2,i)
         if(i1.eq.asec.and.i2.eq.bsec) then
            ib3=real_labels(all_sector_list(3,i),iU1,iS1)
            ib4=real_labels(all_sector_list(4,i),iU1,iS1)
            bar_indices(j) = ib3
            bar_indices(j+1) = ib4
         endif
         j=j+2
      enddo

      return
      end
