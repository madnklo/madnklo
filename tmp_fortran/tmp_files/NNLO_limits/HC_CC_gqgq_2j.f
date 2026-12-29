
      double precision function M2_HC_CC_gqgq(i,j,k,l,xs,p,wgt,xj,xjb,nit,extra,wgt_chan,ierr)
c     2-jet version (4p sectors only), mutual-recoiler mappings
c     C(i,j) C(i,j,k,l) kernel times WC_CC - S(i) C(i,j) C(i,j,k,l) kernel times WS_C_CC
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
      double precision pref,M2_C_CC_gqgq,M2_SC_CC_gqgq,wgt,wgts(1),wgtpl,wgt_chan,xj,xjb,extra
      double precision p(0:3,nexternal),xs(nexternal,nexternal)
      double precision pb(0:3,nexternal-1),xsb(nexternal-1,nexternal-1)
      double precision pbb(0:3,nexternal-2),xsbb(nexternal-2,nexternal-2)
      double precision sij,sir,sjr,zi,zj,skl,skr,slr,zk,zl,xkl,xjcs1,xjcs2
      double precision blo(0:nsqso_born),Pijr,Pklr,Ei_jr,dot
      double precision wc_ij,wc_kl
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
      M2_HC_CC_gqgq=0d0
      M2_C_CC_gqgq=0d0
      M2_SC_CC_gqgq=0d0
      ierr=0
c
c     check sector topology (4p sectors only)
      if(lsec.eq.0) then
        write (*,*) 'Wrong topology in M2_HC_CC_gqgq',asec,bsec,csec,dsec
        stop 1
      endif
      if(i.ne.asec.or.j.ne.bsec.or.k.ne.csec.or.l.ne.dsec) then
        write (*,*) 'Wrong indices in M2_HC_CC_gqgq',i,j,k,l,asec,bsec,csec,dsec
        stop 1
      endif
c
c     this kernel is specialised to 2 jets in a 4p sector (mutual recoilers)
      if(nexternal.ne.6.or.lsec.eq.0) then
        write (*,*) 'M2_HC_CC_gqgq (2j) called outside 2j 4p sectors',nexternal,lsec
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
        write(*,*) 'Flavour mismatch in M2_HC_CC_gqgq',leg_PDGs(i),leg_PDGs(j),leg_PDGs(k),leg_PDGs(l)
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
c     mutual recoiler mapping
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
c     invariant quantities -> kb for (ij), jb for (kl)
      sij  = xs(i,j)
      sir  = 2d0*dot(p(:,i),pbb(:,kb))
      sjr  = 2d0*dot(p(:,j),pbb(:,kb))
      skl  = xs(k,l)
      skr  = 2d0*dot(p(:,k),pbb(:,jb))
      slr  = 2d0*dot(p(:,l),pbb(:,jb))
c
c     safety check
      if(sij.le.0d0.or.sir.le.0d0.or.sjr.le.0d0.or.skl.le.0d0.or.skr.le.0d0.or.slr.le.0d0)then
        write(77,*)'Inaccuracy 1 in M2_HC_CC_gqgq',sij,sir,sjr,skl,skr,slr
        goto 999
      endif
c
      zi = sir/(sir+sjr)
      zj = 1d0-zi
      zk = skr/(skr+slr)
      zl = 1d0-zk
      if(kq.eq.l)then
         xkl = zl
      else
         xkl = zk
      endif
      Pijr = cf*((1d0-zj)+2d0*zj/(1d0-zj))
      Pklr = cf*((1d0-xkl)+2d0*xkl/(1d0-xkl))
      Ei_jr = sjr/sij/sir
c
c     TODO: assume 2 jets
c     collinear double-collinear and soft-collinear double-collinear kernels
      call %(proc_prefix_Born)s_ME_ACCESSOR_HOOK(pbb,hel,alphas,blo)
      M2_C_CC_gqgq  = Pijr/sij*Pklr/skl*blo(0)
      M2_SC_CC_gqgq = 2d0*CF*Ei_jr*Pklr/skl*blo(0)
c
c     include sector function
c     (wc_nlo = 1 for 4p sectors, as in M2_HC_gq, due to filtering)
      call invariants_from_p(pb,nexternal-1,xsb,ierr)
      if(ierr.eq.1)goto 999
      call get_sig2(xsb,alpha_mod_bar,nexternal-1)
      call get_wcbar_nlo(kh,lh,jh)
      wc_nlo = 1d0
      M2_C_CC_gqgq  = M2_C_CC_gqgq*wc_nlo*wcbar_nlo
      M2_SC_CC_gqgq = M2_SC_CC_gqgq*wcbar_nlo
c
c     include correct multiplicity and flavour factors
      M2_C_CC_gqgq = M2_C_CC_gqgq*dble(%(proc_prefix_Born)s_den)/dble(%(proc_prefix_rr)s_den)
      M2_C_CC_gqgq = M2_C_CC_gqgq*%(proc_prefix_rr)s_fl_factor
      M2_C_CC_gqgq = M2_C_CC_gqgq*pref*xj*extra
      M2_SC_CC_gqgq = M2_SC_CC_gqgq*dble(%(proc_prefix_Born)s_den)/dble(%(proc_prefix_rr)s_den)
      M2_SC_CC_gqgq = M2_SC_CC_gqgq*%(proc_prefix_rr)s_fl_factor
      M2_SC_CC_gqgq = M2_SC_CC_gqgq*pref*xj*extra
      M2_HC_CC_gqgq = M2_C_CC_gqgq - M2_SC_CC_gqgq
c
      if(test_sector_function)then
        M2_HC_CC_gqgq = wc_nlo*wcbar_nlo - wcbar_nlo
        M2_C_CC_gqgq = wc_nlo*wcbar_nlo
        M2_SC_CC_gqgq = wcbar_nlo
      endif
c
      call ct_log('KC_CC                  ',M2_C_CC_gqgq)
      call ct_log('KS_C_CC                ',M2_SC_CC_gqgq)
c
c     plot
c     plot sign: a two-factor K12 term, which enters the counterterm with a minus sign
      wgtpl=+M2_HC_CC_gqgq*wgt*wgt_chan
      wgts=wgtpl
c      if(doplot)call histo_fill(pbb,xsbb,nexternal-2,Born_leg_pdgs,wgtpl)
      if(doplot)call analysis_fill(pbb,xsbb,nexternal-2,Born_leg_pdgs,wgts)
c
c     sanity check
      if(abs(M2_HC_CC_gqgq).ge.huge(1d0).or.isnan(M2_HC_CC_gqgq))then
         write(77,*)'Exception caught in M2_HC_CC_gqgq',M2_HC_CC_gqgq
         goto 999
      endif
c
      return
 999  ierr=1
      return
      end
