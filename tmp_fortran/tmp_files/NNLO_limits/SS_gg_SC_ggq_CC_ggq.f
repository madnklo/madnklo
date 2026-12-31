
      double precision function M2_SS_GG_SC_GGQ_CC_GGQ(itmp,jtmp,ktmp,r,xs,xp,wgt,xj,xjb,nit,extra,wgt_chan,ierr)
c     S(i,j)C(i,j,k)SC(i,j,k) kernel times WSS_CC_SC: i, j is a g-g pair
c     while k is a q (or qb)
      use sectors4_module
      implicit none
      include 'nexternal.inc'
      include 'coupl.inc'
      include 'math.inc'
      include 'mapped_labels_common.inc'
      include 'nsqso_born.inc'
      include 'qcd_power.inc'
      include 'leg_PDGs.inc'
      include 'input.inc'
      include 'run.inc'
      integer i,j,k,r,ierr,nit,parent_leg
      integer ib,jb,kb,rb,itmp,jtmp,ktmp
      integer jbb,kbb,rbb
      double precision pref,M2tmp,wgt,wgtpl,wgt_chan,xj,xjb,extra,xjCS1,xjCS2
      double precision xs(nexternal,nexternal),xsb(nexternal-1,nexternal-1)
      double precision xsbb(nexternal-2,nexternal-2)
      double precision BLO_krj_irj,BLO_jrk_irk,wss_sc_cc_nnlo
      double precision xp(0:3,nexternal),xpb(0:3,nexternal-1)
      double precision xpbb(0:3,nexternal-2)
c     kinematics and weight of each mapping, for the histograms
      double precision xpbb_pl(0:3,nexternal-2,2)
      double precision xsbb_pl(nexternal-2,nexternal-2,2)
      double precision wpl(2),fpl
      integer pdg_pl(nexternal-2,2),npl
      double precision ans(0:NSQSO_BORN)
      double precision sij,sik,sjk,sir,sjr,skr,Ei_jr,Ei_kr,Ej_kr
      integer, parameter :: hel = - 1
      logical flavourmatch_ijjk,flavourmatch_ijkj
      double precision alphas,alpha_qcd
      double precision sCM
      common/cscm/sCM
      logical docut,cut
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
      M2_SS_gg_SC_ggq_CC_ggq=0d0
      M2tmp=0d0
      ierr=0
c
c     check sector topology
      if(bsec.ne.csec.and.bsec.ne.dsec) then
        write (*,*) 'Wrong topology in M2_SS_gg_SC_ggq_CC_ggq',asec,bsec,csec,dsec
        stop 1
      endif
c
c     check flavour match
      flavourmatch_ijjk = leg_PDGs(itmp).eq.leg_PDGs(jtmp).and.abs(leg_PDGs(ktmp)).le.5.and.leg_PDGs(itmp).ne.leg_PDGs(ktmp)
      flavourmatch_ijkj = leg_PDGs(itmp).eq.leg_PDGs(ktmp).and.abs(leg_PDGs(jtmp)).le.5.and.leg_PDGs(itmp).ne.leg_PDGs(jtmp)
      if(leg_pdgs(itmp).eq.0 .or. .not.(flavourmatch_ijjk.or.flavourmatch_ijkj)) then
        write(*,*) 'Flavour mismatch in  M2_SS_gg_SC_ggq_CC_ggq',leg_PDGs(itmp),leg_PDGs(jtmp),leg_pdgs(ktmp)
        stop 1
      endif
c
c     rearrange the flavours to always land at ggq
      if(abs(leg_PDGs(itmp)).le.5)then
              i = ktmp
              j = jtmp
              k = itmp
      elseif(abs(leg_PDGs(jtmp)).le.5)then
              i = itmp
              j = ktmp
              k = jtmp
      else
              i = itmp
              j = jtmp
              k = ktmp
      endif
c
c     overall kernel prefix
c     renormalisation scale and prefactor: set right before each matrix
c     element below, on the remapped kinematics passed to it
c
c     invariant quantities
      sij  = xs(i,j)
      sjk  = xs(j,k)
      sik  = xs(i,k)
      sir  = xs(i,r)
      sjr  = xs(j,r)
      skr  = xs(k,r)
c
c     safety check
      if(sij.lt.0d0.or.sik.lt.0d0.or.sjk.lt.0d0)then
        write(77,*)'Inaccuracy 1 in M2_SS_gg_SC_ggq_CC_ggq',sij,sik,sjk
        goto 999
      endif
c
      Ei_jr = sjr/sij/sir
      Ei_kr = skr/sik/sir
      Ej_kr = skr/sjk/sjr
c
c     double-soft soft-collinear double-collinear sector function, (C.65-C.67) of 2212.11190
      call get_w(xs,nexternal)
      call get_sig2(xs,1d0,nexternal)
      if(i.eq.asec)then
        call get_wss_sc_cc_ijk_nnlo(asec,bsec,csec,dsec,iref)
        wss_sc_cc_nnlo = wss_sc_cc_ijk_nnlo
      elseif(i.eq.csec)then
        call get_wss_sc_cc_kij_nnlo(asec,bsec,csec,dsec,iref)
        wss_sc_cc_nnlo = wss_sc_cc_kij_nnlo
      endif
c
c     mapping 1: [krj,irj]
      call fill_real_mapped_labels(k,j,leg_pdgs,real_leg_pdgs)
      ib = real_labels(i,k,j)
      jb = real_labels(j,k,j)
      kb = real_labels(k,k,j)
      rb = real_labels(r,k,j)
      call fill_born_mapped_labels(ib,jb,real_leg_pdgs,born_leg_pdgs)
      call phase_space_CS_inv(k,r,j,xp,xpb,nexternal,leg_PDGs,xjCS1,real_labels(:,k,j))
c
      call phase_space_CS_inv(ib,rb,jb,xpb,xpbb,nexternal-1,real_leg_PDGs,xjCS2,born_labels(:,ib,jb))
      if(xjCS1.eq.0d0.or.xjCS2.eq.0d0)goto 999
c     possible cuts: a cut mapped Born only drops its own term
      cut=docut(xpbb,nexternal-2,Born_leg_pdgs,0)
      call invariants_from_p(xpbb,nexternal-2,xsbb,ierr)
      if(ierr.eq.1)goto 999
c
c     call Born matrix element
c     renormalisation scale for the remapped kinematics xpbb
      call set_mur_from_momenta(xpbb,nexternal-2,Born_leg_pdgs)
      alphas=alphas_current
      pref=(8d0*pi*alphas)**2
      call %(proc_prefix_Born)s_ME_ACCESSOR_HOOK(xpbb,hel,alphas,ans)
      BLO_krj_irj = pref*ans(0)
      if(cut)BLO_krj_irj = 0d0
c     store the kinematics of this mapping, for the histograms
      xpbb_pl(:,:,1) = xpbb
      xsbb_pl(:,:,1) = xsbb
      pdg_pl(:,1) = Born_leg_pdgs
c
c     mapping 2: [jrk,irk]
      call fill_born_mapped_labels(ib,kb,real_leg_pdgs,born_leg_pdgs)
      call phase_space_CS_inv(j,r,k,xp,xpb,nexternal,leg_PDGs,xjCS1,real_labels(:,k,j))
      call phase_space_CS_inv(ib,rb,kb,xpb,xpbb,nexternal-1,real_leg_PDGs,xjCS2,born_labels(:,ib,kb))
      if(xjCS1.eq.0d0.or.xjCS2.eq.0d0)goto 999
c     possible cuts: a cut mapped Born only drops its own term
      cut=docut(xpbb,nexternal-2,Born_leg_pdgs,0)
      call invariants_from_p(xpbb,nexternal-2,xsbb,ierr)
      if(ierr.eq.1)goto 999
c
c     call Born matrix element
c     renormalisation scale for the remapped kinematics xpbb
      call set_mur_from_momenta(xpbb,nexternal-2,Born_leg_pdgs)
      alphas=alphas_current
      pref=(8d0*pi*alphas)**2
      call %(proc_prefix_Born)s_ME_ACCESSOR_HOOK(xpbb,hel,alphas,ans)
      BLO_jrk_irk = pref*ans(0)
      if(cut)BLO_jrk_irk = 0d0
c     store the kinematics of this mapping, for the histograms
      xpbb_pl(:,:,2) = xpbb
      xsbb_pl(:,:,2) = xsbb
      pdg_pl(:,2) = Born_leg_pdgs
c
c     double-soft soft-collinear double-colinear kernel, (C.19)
      M2tmp = 2d0*CF*Ej_kr*(CA*Ei_jr*BLO_krj_irj+(2*CF-CA)*Ei_kr*BLO_jrk_irk)
      wpl(1) = 2d0*CF*Ej_kr*CA*Ei_jr*BLO_krj_irj
      wpl(2) = 2d0*CF*Ej_kr*(2*CF-CA)*Ei_kr*BLO_jrk_irk
      M2tmp = M2tmp*wss_sc_cc_nnlo*extra*%(proc_prefix_rr)s_fl_factor*xj
      M2tmp = M2tmp*dble(%(proc_prefix_Born)s_den)/dble(%(proc_prefix_rr)s_den)
      M2_SS_gg_SC_ggq_CC_ggq = M2tmp
c
      if(test_sector_function) M2_SS_gg_SC_ggq_CC_ggq = wss_sc_cc_nnlo
c
      call ct_log('KSS_SC_CC              ',M2_SS_GG_SC_ggq_CC_ggq)
c     scale variations and histograms
c     plot each term at the kinematics of its own mapping
      fpl = wss_sc_cc_nnlo*extra*%(proc_prefix_rr)s_fl_factor*xj*dble(%(proc_prefix_Born)s_den)/dble(%(proc_prefix_rr)s_den)
      do npl=1,2
         if(wpl(npl).eq.0d0)cycle
c        (scale of this mapping)
         call set_mur_from_momenta(xpbb_pl(:,:,npl),nexternal-2,pdg_pl(:,npl))
         wgtpl = -wpl(npl)*fpl*wgt_chan
         call nnlo_fill(wgtpl,0d0,0d0,born_qcd_power+2,wgt,xpbb_pl(:,:,npl),xsbb_pl(:,:,npl),nexternal-2,pdg_pl(:,npl))
      enddo
c
c     sanity check
      if(abs(M2_SS_gg_SC_ggq_CC_ggq).ge.huge(1d0).or.isnan(M2_SS_gg_SC_ggq_CC_ggq))then
         write(77,*)'Exception caught in M2_SS_gg_SC_ggq_CC_ggq',M2_SS_gg_SC_ggq_CC_ggq
         goto 999
      endif
c
      return
 999  ierr=1
      return
      end
