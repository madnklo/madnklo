      double precision function M2_SC_ggq_CC_gqgq(i,j,k,l,xs,p,wgt,xj,xjb,nit,extra,wgt_chan,ierr)
c     2-jet version (4p sectors only), mutual-recoiler mappings
c     SC(i,k,l) C(i,j,k,l) kernel times WSC_CC
      use sectors4_module
      implicit none
      include 'nexternal.inc'
      include 'mapped_labels_common.inc'
      include 'coupl.inc'
      include 'math.inc'
      include 'nsqso_born.inc'
      include 'leg_PDGs.inc'
      include 'input.inc'
      include 'run.inc'
      integer i,j,k,l,ierr,nit
      integer jh,kh,lh,jb,kb,kq
      double precision pref,M2tmp,wgt,wgts(1),wgtpl,wgt_chan,xj,xjb,extra
      double precision p(0:3,nexternal),xs(nexternal,nexternal)
      double precision pb(0:3,nexternal-1)
      double precision pbb(0:3,nexternal-2),xsbb(nexternal-2,nexternal-2)
      double precision sij,sir,sjr,skl,skr,slr,xkl,xjcs1,xjcs2
      double precision blo(0:nsqso_born),Ei_jr,Pklr,dot,wsc_cc_nnlo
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
c
c     initialise
      M2_SC_ggq_CC_gqgq=0d0
      M2tmp=0d0
      ierr=0
c
c     check sector topology (4p sectors only)
      if(lsec.eq.0) then
        write (*,*) 'Wrong topology in M2_SC_ggq_CC_gqgq',asec,bsec,csec,dsec
        stop 1
      endif
c
c     this kernel is specialised to 2 jets in a 4p sector (mutual recoilers)
      if(nexternal.ne.6.or.lsec.eq.0) then
        write (*,*) 'M2_SC_ggq_CC_gqgq (2j) called outside 2j 4p sectors',nexternal,lsec
        stop 1
      endif
c
c     check flavour match
      if(leg_pdgs(k).eq.21)then
         kq=l
      else
         kq=k
      endif
      flavourmatch = leg_pdgs(i).eq.21.and.abs(leg_pdgs(j)).le.5.and.leg_pdgs(j).ne.0.and.(leg_pdgs(k).eq.21.neqv.leg_pdgs(l).eq.21).and.abs(leg_pdgs(kq)).le.5
      if(.not.(flavourmatch))then
        write(*,*) 'Flavour mismatch in M2_SC_ggq_CC_gqgq',leg_PDGs(i),leg_PDGs(j),leg_PDGs(k),leg_PDGs(l)
        stop 1
      endif
c
c     fill mapped labels
      call fill_real_mapped_labels(i,j,leg_pdgs,real_leg_pdgs)
      jh = real_labels(j,i,j)
      kh = real_labels(k,i,j)
      lh = real_labels(l,i,j)
      call fill_born_mapped_labels(kh,lh,real_leg_pdgs,born_leg_pdgs)
      jb = born_labels(jh,kh,lh)
      kb = born_labels(lh,kh,lh)
c
c     mutual-recoil mapping
      call phase_space_K1_inv(i,j,k,l,p,pb,nexternal,leg_PDGs,xjCS1,real_labels(:,i,j))
      call phase_space_CS_inv(kh,lh,jh,pb,pbb,nexternal-1,real_leg_PDGs,xjCS2,born_labels(:,kh,lh))
      if(xjCS1.eq.0d0.or.xjCS2.eq.0d0)goto 999
c     possible cuts
c     a cut on the mapped Born only drops this kernel
      if(docut(pbb,nexternal-2,Born_leg_pdgs,0))return
      call invariants_from_p(pbb,nexternal-2,xsbb,ierr)
      if(ierr.eq.1)goto 999
c
c     overall kernel prefix
c     renormalisation scale for the (mapped) kinematics of the matrix element
      call set_mur_from_momenta(pbb,nexternal-2,Born_leg_pdgs)
      alphas=alphas_current
      pref=(8d0*pi*alphas)**2
c
c     invariant quantities -> recoiler is kb for (ij), jb for (kl)
      sij  = xs(i,j)
      sir  = 2d0*dot(p(:,i),pbb(:,kb))
      sjr  = 2d0*dot(p(:,j),pbb(:,kb))
      skl  = xs(k,l)
      skr  = 2d0*dot(p(:,k),pbb(:,jb))
      slr  = 2d0*dot(p(:,l),pbb(:,jb))
      if(kq.eq.l)then
         xkl = slr/(skr+slr)
      else
         xkl = skr/(skr+slr)
      endif
c
c     safety check
      if(sij.le.0d0.or.sir.le.0d0.or.sjr.le.0d0.or.skl.le.0d0.or.xkl.le.0d0.or.xkl.ge.1d0)then
        write(77,*)'Inaccuracy 1 in M2_SC_ggq_CC_gqgq',sij,sir,sjr,skl,xkl
        goto 999
      endif
c
c     TODO: assume 2 jets
c     soft-collinear double-collinear kernel, eq. (C.24) of 2212.11190
c     Note: Q_kl is zero for gq
      call %(proc_prefix_Born)s_ME_ACCESSOR_HOOK(pbb,hel,alphas,blo)
      Ei_jr = sjr/sij/sir
      Pklr  = cf*((1d0-xkl)+2d0*xkl/(1d0-xkl))
      M2tmp = 2d0*CF*Ei_jr*Pklr/skl*blo(0)
c
c     include soft-collinear double-collinear sector function
      call get_sig2(xs,1d0,nexternal)
      if(i.eq.asec)then
c        ikl
         call get_w_mutual(p,nexternal,pbb(:,jb),pbb(:,kb))
         call get_wsc_ikl_cc_ijkl_nnlo(i,j,k,l)
         wsc_cc_nnlo = wsc_ikl_cc_ijkl_nnlo
      elseif(i.eq.csec)then
c        kij
         call get_w_mutual(p,nexternal,pbb(:,kb),pbb(:,jb))
         call get_wsc_kij_cc_ijkl_nnlo(k,l,i,j)
         wsc_cc_nnlo = wsc_kij_cc_ijkl_nnlo
      else
         write(*,*) 'Wrong indices in M2_SC_ggq_CC_gqgq',i,j,k,l,asec,bsec,csec,dsec
         stop 1
      endif
      M2tmp = M2tmp*wsc_cc_nnlo
c
c     include correct multiplicity and flavour factors
      M2tmp = M2tmp*dble(%(proc_prefix_Born)s_den)/dble(%(proc_prefix_rr)s_den)
      M2tmp = M2tmp*%(proc_prefix_rr)s_fl_factor
      M2_SC_ggq_CC_gqgq = M2tmp*pref*xj*extra
c
      if(test_sector_function) M2_SC_ggq_CC_gqgq = wsc_cc_nnlo
c
      call ct_log('KSC_CC                 ',M2_SC_ggq_CC_gqgq)
c
c     plot
      wgtpl=+M2_SC_ggq_CC_gqgq*wgt*wgt_chan
      wgts=wgtpl
c      if(doplot)call histo_fill(pbb,xsbb,nexternal-2,Born_leg_pdgs,wgtpl)
      if(doplot)call analysis_fill(pbb,xsbb,nexternal-2,Born_leg_pdgs,wgts)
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
