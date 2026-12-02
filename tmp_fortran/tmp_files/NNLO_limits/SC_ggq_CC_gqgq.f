
      double precision function M2_SC_ggq_CC_gqgq(i,j,k,l,r,xs,xp,xsb,xpb,xsbb,xpbb,wgt,xj,xjb,nit,extra,wgt_chan,ierr)
c     S(i,k,l) C(i,j,k,l) kernel times WSCC: i, k is a g-g pair
c     while j, l is a q (or qb)
      use sectors4_module
      implicit none
      include 'nexternal.inc'
      include 'coupl.inc'
      include 'math.inc'
      include 'nsqso_born.inc'
      include 'leg_PDGs.inc'
      include 'input.inc'
      include 'run.inc'
      integer i,j,k,l,r,ierr,nit,parent_leg
      double precision pref,M2tmp,wgt,wgts(1),wgtpl,wgt_chan,xj,xjb,extra
      double precision xs(nexternal,nexternal),xsb(nexternal-1,nexternal-1)
      double precision xsbb(nexternal-2,nexternal-2)
      double precision xp(0:3,nexternal),xpb(0:3,nexternal-1)
      double precision xpbb(0:3,nexternal-2)
      double precision ans(0:NSQSO_BORN)
      double precision sij,skl,slr,sik,sjk,sir,sjr,skr,zi,zj,zk,zl
      double precision BLO,Ei_jr,P_kl
      integer, parameter :: hel = - 1
      logical flavourmatch
      double precision alphas,alpha_qcd
c     set logical doplot
      logical doplot
      common/cdoplot/doplot
      double precision sCM
      common/cscm/sCM
      logical docut
      integer %(proc_prefix_rr)s_fl_factor
      common/%(proc_prefix_rr)s_flavour_factor/%(proc_prefix_rr)s_fl_factor
      integer %(proc_prefix_rr)s_den
      common/%(proc_prefix_rr)s_iden/%(proc_prefix_rr)s_den
      integer %(proc_prefix_Born)s_den
      common/%(proc_prefix_Born)s_iden/%(proc_prefix_Born)s_den
      integer isec,jsec,ksec,lsec,iref
      common/cpartindices/isec,jsec,ksec,lsec,iref
      integer asec,bsec,csec,dsec
      common/csecindices/asec,bsec,csec,dsec
      integer real_leg_pdgs(nexternal-1),Born_leg_pdgs(nexternal-2)
      common/c_NNLO_U_PDGs/real_leg_pdgs,Born_leg_pdgs
      logical test_sector_function
      common/ctestsecfun/test_sector_function
      logical consistency_check
      common/cconscheck/consistency_check
c
c     initialise
      M2_Sc_ggq_CC_gqgq=0d0
      M2tmp=0d0
      ierr=0
c
c     check sector topology
      if(asec.eq.bsec.and.asec.eq.csec.and.asec.eq.dsec) then
        write (*,*) 'Wrong topology in M2_SC_ggq_CC_gqgq',asec,bsec,csec,dsec
        stop 1
      endif
c
c     check flavour match
      flavourmatch = leg_PDGs(i).eq.leg_PDGs(k).and.leg_PDGs(j).eq.leg_PDGs(l).and.abs(leg_PDGs(j)).le.5.and.leg_pdgs(i).ne.21
      if(.not.(flavourmatch))then
        write(*,*) 'Flavour mismatch in M2_SC_ggq_CC_gqgq',leg_PDGs(i),leg_PDGs(j),leg_PDGs(k),leg_PDGs(l)
        stop 1
      endif
c
c     overall kernel prefix
c     renormalisation scale for the (mapped) kinematics of the matrix element
      call set_mur_from_momenta(xpbb,nexternal-2,Born_leg_pdgs)
      alphas=alphas_current
      pref=(8d0*pi*alphas)**2
c
c     possible cuts
      if(docut(xpbb,nexternal-2,Born_leg_pdgs,0))return
c
c     invariant quantities
      sij  = xs(i,j)
      sjk  = xs(j,k)
      sik  = xs(i,k)
      sir  = xs(i,r)
      sjr  = xs(j,r)
      skr  = xs(k,r)
      skl  = xs(k,l)
      slr  = xs(l,r)
      zj   = sjr/(sir+sjr+skr+slr)
      zk   = skr/(sir+sjr+skr+slr)
      zl   = slr/(sir+sjr+skr+slr)
      zi   = sir/(sir+sjr+skr+slr)
c
c     safety check
      if(sij.lt.0d0.or.sik.lt.0d0.or.sjk.lt.0d0.or.zj.lt.0d0.or.zk.lt.0d0)then
        write(77,*)'Inaccuracy 1 in M2_SC_ggq_CC_gqgq',sij,sik,sjk,zj,zk
        goto 999
      endif

c     soft-collinear double-collinear sector function, eq. (C.70) of 2212.11190
      call get_hatsignnlo(r,xs,nexternal)
      call get_wss_cc_nnlo(asec,bsec,csec,dsec) !TODO: sector function
c
c     call Born matrix element
      call %(proc_prefix_Born)s_ME_ACCESSOR_HOOK(xpbb,hel,alphas,ans)
      BLO = ANS(0)
c
c     soft-collinear double-collinear kernel, eq. (C.24)
c     Note: Qij is zero for gq
      Ei_jr = sjr/sij/sir
      P_kl  = CF*(2d0*zl/zk+zk)
      M2tmp = 2d0*CF*Ei_jr*P_kl/skl*BLO
      M2tmp = M2tmp*pref*wss_cc_nnlo*extra*%(proc_prefix_rr)s_fl_factor*xj
      M2tmp = M2tmp*dble(%(proc_prefix_Born)s_den)/dble(%(proc_prefix_rr)s_den)
      M2_SC_ggq_CC_gqgq = M2tmp
c
      if(test_sector_function) M2_SC_ggq_CC_gqgq = wss_cc_nnlo
c
      call ct_log('KSC_CC                 ',M2_SC_ggq_CC_gqgq,i)
c
c     plot
      wgtpl=+M2_SC_ggq_CC_gqgq*wgt/nit*wgt_chan
      wgts=wgtpl
c      if(doplot)call histo_fill(xpbb,xsbb,nexternal-2,Born_leg_pdgs,wgtpl)
      if(doplot)call analysis_fill(xpbb,xsbb,nexternal-2,Born_leg_pdgs,wgts)
c
c     sanity check
      if(abs(M2_SC_ggq_CC_gqgq).ge.huge(1d0).or.isnan(M2_SC_ggq_CC_gqgq))then
         write(77,*)'Exception caught in M2_SC_ggq_CC_gqgq',M2_SC_ggq_CC_gqgq
         goto 999
      endif
c
      return
 999  ierr=1
      return
      end
