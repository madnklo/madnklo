
      double precision function M2_S_HCC_gqqx(i,j,k,r,xs,xp,wgt,xj,xjb,nit,extra,wgt_chan,ierr)
c     S(i) C(i,j,k) * (1 - SC(i,j,k)) * WS_HCC
c     where  j, k is a q-qb pair while i is a g
      use sectors4_module
      implicit none
      include 'nexternal.inc'
      include 'coupl.inc'
      include 'math.inc'
      include 'nsqso_born.inc'
      include 'qcd_power.inc'
      include 'mapped_labels_common.inc'
      include 'leg_PDGs.inc'
      include 'input.inc'
      include 'run.inc'
      integer i,j,k,r,a,b,ierr,nit,parent_leg,map1,map2
      integer ib,jb,kb,ab,bb,rb,parent
      double precision pref,M2tmp,M2_S_CC_gqqx,M2_S_SC_CC_gqqx
      double precision wgt,wgtpl,wgt_chan,xj,xjb,extra,xjCS1,xjCS2
      double precision xs(nexternal,nexternal),xsb(nexternal-1,nexternal-1)
      double precision xsbb(nexternal-2,nexternal-2)
      double precision BLO_ira_jkr,BLO_irb_jkr,BLO_iba_jkr,BLO_ira_bra,BLO_irb_arb
      double precision sia,sab,sib,sir,sbr,sar,sij,sik,sjk,sjr,skr
      double precision sbjk,sbjr,sbkr,zq,zg
      double precision Ei_ar,Ei_br,Ei_jk,Ei_ab,rho_ab,rho_ba
      double precision Pjk_ira,Pjk_irb,Pjk_iba
      double precision xp(0:3,nexternal),xpb(0:3,nexternal-1)
      double precision xpbb(0:3,nexternal-2)
c     kinematics and weight of each mapping, for the histograms
      double precision xpbb_pl(0:3,nexternal-2,5)
      double precision xsbb_pl(nexternal-2,nexternal-2,5)
      double precision wpl(5),fpl
      integer pdg_pl(nexternal-2,5),npl
      double precision ans(0:NSQSO_BORN)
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
      integer real_mapped_labels(nexternal),Born_mapped_labels(nexternal-1)
      common/c_NNLO_mapped_labels/real_mapped_labels,Born_mapped_labels
      logical test_sector_function
      common/ctestsecfun/test_sector_function
      logical consistency_check
      common/cconscheck/consistency_check
c
c     initialise
      M2_S_HCC_gqqx=0d0
      M2_S_CC_gqqx=0d0
      M2_S_SC_CC_gqqx=0d0
      M2tmp=0d0
      ierr=0
c
c     check sector topology
      if(bsec.ne.csec.and.bsec.ne.dsec) then
        write (*,*) 'Wrong topology in M2_S_HCC_gqqx',asec,bsec,csec,dsec
        stop 1
      endif
c
c     check flavour match
      flavourmatch_ijjk = leg_PDGs(i).eq.leg_PDGs(j).and.abs(leg_PDGs(k)).le.5.and.leg_PDGs(i).ne.leg_PDGs(k)
      flavourmatch_ijkj = leg_PDGs(i).eq.leg_PDGs(k).and.abs(leg_PDGs(j)).le.5.and.leg_PDGs(i).ne.leg_PDGs(j)
      if(leg_pdgs(i).eq.0 .or. .not.(flavourmatch_ijjk.or.flavourmatch_ijkj)) then
        write(*,*) 'Flavour mismatch in M2_S_HCC_gqqx',leg_PDGs(i),leg_PDGs(j),leg_PDGs(k)
        stop 1
      endif
c
c     overall kernel prefix
c     renormalisation scale and prefactor: set right before each matrix
c     element below, on the remapped kinematics passed to it
c
      a = csec
      b = dsec
c
c     invariant quantities
      sia  = xs(i,a)
      sab  = xs(a,b)
      sib  = xs(i,b)
      sir  = xs(i,r)
      sbr  = xs(b,r)
      sar  = xs(a,r)
c
      if(leg_PDGs(a).eq.21.and.abs(leg_PDGs(b)).le.6)then
        rho_ab = rho_gq
        rho_ba = rho_qg
      elseif(leg_PDGs(b).eq.21.and.abs(leg_PDGs(a)).le.6)then
        rho_ab = rho_qg
        rho_ba = rho_gq
      endif
c
c     Global Eikonals
      Ei_ar = sar/sia/sir
      Ei_br = sbr/sib/sir
      Ei_jk = sab/sib/sia
c
c     safety check
      if(sij.lt.0d0.or.sik.lt.0d0.or.sjk.lt.0d0)then
        write(77,*)'Inaccuracy 1 in M2_S_HCC_gqqx',sij,sik,sjk
        goto 999
      endif
c
c     compute soft double-hardcollinear sector function, (C.75) of 2212.11190
      call get_sig2(xs,1d0,nexternal)
      call get_ws12_nlo(isec,jsec,ksec)
c
c     building S(i)C(i,j,k) according to eq.(15) on dropbox
c
c     mapping 1: [ira,jkr]
c
c     fill mapped labels
      call fill_real_mapped_labels(i,a,leg_pdgs,real_leg_pdgs)
      ab = real_labels(a,i,a)
      bb = real_labels(b,i,a)
      jb = real_labels(j,i,a)
      kb = real_labels(k,i,a)
      rb = real_labels(r,i,a)
      call fill_born_mapped_labels(jb,kb,real_leg_pdgs,born_leg_pdgs)
c
      call phase_space_CS_inv(i,r,a,xp,xpb,nexternal,leg_PDGs,xjCS1,real_labels(:,i,a))
      call invariants_from_p(xpb,nexternal-1,xsb,ierr)
      if(ierr.eq.1)goto 999
      sbjr = xsb(jb,rb)
      sbkr = xsb(kb,rb)
      sbjk = xsb(jb,kb)
      if(sbjk.le.0d0.or.sbjr.le.0d0.or.sbkr.le.0d0) then
        write(77,*)'Inaccuracy 2 in M2_S_HCC_gqqx',sbjk,sbjr,sbkr
        goto 999
      endif
      if(leg_PDGs(j).eq.21.and.abs(leg_PDGs(k)).le.6)then
        zq = sbkr/(sbjr+sbkr)
        zg = sbjr/(sbjr+sbkr)
      elseif(leg_PDGs(k).eq.21.and.abs(leg_PDGs(j)).le.6)then
        zq = sbjr/(sbjr+sbkr)
        zg = sbkr/(sbjr+sbkr)
      endif
      if(zq.le.0d0.or.zq.ge.1d0)then
        write(77,*)'Inaccuracy 3 in M2_S_HCC_gqqx',zq
        goto 999
      endif
      Pjk_ira = CF*(2d0*zq/zg+zg)/sbjk
c
      call get_sig2(xsb,alpha_mod_bar,nexternal-1)
      call get_wcbar_nlo(ab,bb,rb)
c
      call phase_space_CS_inv(jb,kb,rb,xpb,xpbb,nexternal-1,real_leg_PDGs,xjCS2,born_labels(:,bb,ab))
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
      BLO_ira_jkr = pref*ans(0)*wcbar_nlo
      if(cut)BLO_ira_jkr = 0d0
c     store the kinematics of this mapping, for the histograms
      xpbb_pl(:,:,1) = xpbb
      xsbb_pl(:,:,1) = xsbb
      pdg_pl(:,1) = Born_leg_pdgs
c
c     mapping 2: [irb,jkr]
c
c     fill mapped labels
      call fill_real_mapped_labels(i,b,leg_pdgs,real_leg_pdgs)
      ab = real_labels(a,i,b)
      bb = real_labels(b,i,b)
      jb = real_labels(j,i,b)
      kb = real_labels(k,i,b)
      rb = real_labels(r,i,b)
      call fill_born_mapped_labels(jb,kb,real_leg_pdgs,born_leg_pdgs)
c
      call phase_space_CS_inv(i,r,b,xp,xpb,nexternal,leg_PDGs,xjCS1,real_labels(:,i,b))
      call invariants_from_p(xpb,nexternal-1,xsb,ierr)
      if(ierr.eq.1)goto 999
      sbjr = xsb(jb,rb)
      sbkr = xsb(kb,rb)
      sbjk = xsb(jb,kb)
      if(sbjk.le.0d0.or.sbjr.le.0d0.or.sbkr.le.0d0) then
        write(77,*)'Inaccuracy 2 in M2_S_HCC_gqqx',sbjk,sbjr,sbkr
        goto 999
      endif
      if(leg_PDGs(j).eq.21.and.abs(leg_PDGs(k)).le.6)then
        zq = sbkr/(sbjr+sbkr)
        zg = sbjr/(sbjr+sbkr)
      elseif(leg_PDGs(k).eq.21.and.abs(leg_PDGs(j)).le.6)then
        zq = sbjr/(sbjr+sbkr)
        zg = sbkr/(sbjr+sbkr)
      endif
      if(zq.le.0d0.or.zq.ge.1d0)then
        write(77,*)'Inaccuracy 3 in M2_S_HCC_gqqx',zq
        goto 999
      endif
      Pjk_irb = CF*(2d0*zq/zg+zg)/sbjk
c
      call get_sig2(xsb,alpha_mod_bar,nexternal-1)
      call get_wcbar_nlo(ab,bb,rb)
c
      call phase_space_CS_inv(jb,kb,rb,xpb,xpbb,nexternal-1,real_leg_PDGs,xjCS2,born_labels(:,ab,bb))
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
      BLO_irb_jkr = pref*ans(0)*wcbar_nlo
      if(cut)BLO_irb_jkr = 0d0
c     store the kinematics of this mapping, for the histograms
      xpbb_pl(:,:,2) = xpbb
      xsbb_pl(:,:,2) = xsbb
      pdg_pl(:,2) = Born_leg_pdgs
c
c     mapping 3: [iba,jkr]
      ab = real_labels(a,i,a)
      bb = real_labels(b,i,a)
      jb = real_labels(j,i,a)
      kb = real_labels(k,i,a)
      rb = real_labels(r,i,a)
c
      call phase_space_CS_inv(i,b,a,xp,xpb,nexternal,leg_PDGs,xjCS1,real_labels(:,i,a))
      call invariants_from_p(xpb,nexternal-1,xsb,ierr)
      if(ierr.eq.1)goto 999
      sbjr = xsb(jb,rb)
      sbkr = xsb(kb,rb)
      sbjk = xsb(jb,kb)
      if(sbjk.le.0d0.or.sbjr.le.0d0.or.sbkr.le.0d0) then
        write(77,*)'Inaccuracy 2 in M2_S_HCC_gqqx',sbjk,sbjr,sbkr
        goto 999
      endif
      if(leg_PDGs(j).eq.21.and.abs(leg_PDGs(k)).le.6)then
        zq = sbkr/(sbjr+sbkr)
        zg = sbjr/(sbjr+sbkr)
      elseif(leg_PDGs(k).eq.21.and.abs(leg_PDGs(j)).le.6)then
        zq = sbjr/(sbjr+sbkr)
        zg = sbkr/(sbjr+sbkr)
      endif
      if(zq.le.0d0.or.zq.ge.1d0)then
        write(77,*)'Inaccuracy 3 in M2_S_HCC_gqqx',zq
        goto 999
      endif
      Pjk_iba = CF*(2d0*zq/zg+zg)/sbjk
c
      call get_sig2(xsb,alpha_mod_bar,nexternal-1)
      call get_wcbar_nlo(ab,bb,rb)
c
      call phase_space_CS_inv(jb,kb,rb,xpb,xpbb,nexternal-1,real_leg_PDGs,xjCS2,born_labels(:,bb,ab))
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
      BLO_iba_jkr = pref*ans(0)*wcbar_nlo
      if(cut)BLO_iba_jkr = 0d0
c     store the kinematics of this mapping, for the histograms
      xpbb_pl(:,:,3) = xpbb
      xsbb_pl(:,:,3) = xsbb
      pdg_pl(:,3) = Born_leg_pdgs
c
      M2_S_CC_gqqx = CF*(rho_ab*Ei_ar*Pjk_ira*BLO_ira_jkr+rho_ba*Ei_br*Pjk_irb*BLO_irb_jkr-rhob_gq*Ei_jk*Pjk_iba*BLO_iba_jkr)
      wpl(1) = CF*rho_ab*Ei_ar*Pjk_ira*BLO_ira_jkr
      wpl(2) = CF*rho_ba*Ei_br*Pjk_irb*BLO_irb_jkr
      wpl(3) = -CF*rhob_gq*Ei_jk*Pjk_iba*BLO_iba_jkr
c
c     building S(i)SC(i,a,b)C(i,j,k) according to eq.(18) on dropbox
c
c     mapping 1: [ira,bra]
      ab = real_labels(a,i,a)
      bb = real_labels(b,i,a)
      jb = real_labels(j,i,a)
      kb = real_labels(k,i,a)
      rb = real_labels(r,i,a)
c
      call phase_space_CS_inv(i,r,a,xp,xpb,nexternal,leg_PDGs,xjCS1,real_labels(:,i,a))
      call invariants_from_p(xpb,nexternal-1,xsb,ierr)
      if(ierr.eq.1)goto 999
      sbjr = xsb(jb,rb)
      sbkr = xsb(kb,rb)
      sbjk = xsb(jb,kb)
      if(sbjk.le.0d0.or.sbjr.le.0d0.or.sbkr.le.0d0) then
        write(77,*)'Inaccuracy 2 in M2_S_HCC_gqqx',sbjk,sbjr,sbkr
        goto 999
      endif
      if(leg_PDGs(j).eq.21.and.abs(leg_PDGs(k)).le.6)then
        zq = sbkr/(sbjr+sbkr)
        zg = sbjr/(sbjr+sbkr)
      elseif(leg_PDGs(k).eq.21.and.abs(leg_PDGs(j)).le.6)then
        zq = sbjr/(sbjr+sbkr)
        zg = sbkr/(sbjr+sbkr)
      endif
      if(zq.le.0d0.or.zq.ge.1d0)then
        write(77,*)'Inaccuracy 3 in M2_S_HCC_gqqx',zq
        goto 999
      endif
      Pjk_ira = CF*(2d0*zq/zg+zg)/sbjk
c
      call phase_space_CS_inv(bb,rb,ab,xpb,xpbb,nexternal-1,real_leg_PDGs,xjCS2,born_labels(:,bb,ab))
      if(xjCS1.eq.0d0.or.xjCS2.eq.0d0)goto 999
c     possible cuts: a cut mapped Born only drops its own term
      cut=docut(xpbb,nexternal-2,Born_leg_pdgs,0)
      call invariants_from_p(xpbb,nexternal-2,xsbb,ierr)
      if(ierr.eq.1)goto 999
c
      call get_sig2(xsb,alpha_mod_bar,nexternal-1)
      call get_wcbar_nlo(ab,bb,rb)
c
c     call Born matrix element
c     renormalisation scale for the remapped kinematics xpbb
      call set_mur_from_momenta(xpbb,nexternal-2,Born_leg_pdgs)
      alphas=alphas_current
      pref=(8d0*pi*alphas)**2
      call %(proc_prefix_Born)s_ME_ACCESSOR_HOOK(xpbb,hel,alphas,ans)
      BLO_ira_bra = pref*ans(0)*wcbar_nlo
      if(cut)BLO_ira_bra = 0d0
c     store the kinematics of this mapping, for the histograms
      xpbb_pl(:,:,4) = xpbb
      xsbb_pl(:,:,4) = xsbb
      pdg_pl(:,4) = Born_leg_pdgs
c
c     mapping 2: [irb,arb]
      ab = real_labels(a,i,b)
      bb = real_labels(b,i,b)
      jb = real_labels(j,i,b)
      kb = real_labels(k,i,b)
      rb = real_labels(r,i,b)
c
      call phase_space_CS_inv(i,r,b,xp,xpb,nexternal,leg_PDGs,xjCS1,real_labels(:,i,b))
      call invariants_from_p(xpb,nexternal-1,xsb,ierr)
      if(ierr.eq.1)goto 999
      sbjr = xsb(jb,rb)
      sbkr = xsb(kb,rb)
      sbjk = xsb(jb,kb)
      if(sbjk.le.0d0.or.sbjr.le.0d0.or.sbkr.le.0d0) then
        write(77,*)'Inaccuracy 2 in M2_S_HCC_gqqx',sbjk,sbjr,sbkr
        goto 999
      endif
      if(leg_PDGs(j).eq.21.and.abs(leg_PDGs(k)).le.6)then
        zq = sbkr/(sbjr+sbkr)
        zg = sbjr/(sbjr+sbkr)
      elseif(leg_PDGs(k).eq.21.and.abs(leg_PDGs(j)).le.6)then
        zq = sbjr/(sbjr+sbkr)
        zg = sbkr/(sbjr+sbkr)
      endif
      if(zq.le.0d0.or.zq.ge.1d0)then
        write(77,*)'Inaccuracy 3 in M2_S_HCC_gqqx',zq
        goto 999
      endif
      Pjk_irb = CF*(2d0*zq/zg+zg)/sbjk
c
      call phase_space_CS_inv(ab,rb,bb,xpb,xpbb,nexternal-1,real_leg_PDGs,xjCS2,born_labels(:,ab,bb))
      if(xjCS1.eq.0d0.or.xjCS2.eq.0d0)goto 999
c     possible cuts: a cut mapped Born only drops its own term
      cut=docut(xpbb,nexternal-2,Born_leg_pdgs,0)
      call invariants_from_p(xpbb,nexternal-2,xsbb,ierr)
      if(ierr.eq.1)goto 999
c
      call get_sig2(xsb,alpha_mod_bar,nexternal-1)
      call get_wcbar_nlo(ab,bb,rb)
c
c     call Born matrix element
c     renormalisation scale for the remapped kinematics xpbb
      call set_mur_from_momenta(xpbb,nexternal-2,Born_leg_pdgs)
      alphas=alphas_current
      pref=(8d0*pi*alphas)**2
      call %(proc_prefix_Born)s_ME_ACCESSOR_HOOK(xpbb,hel,alphas,ans)
      BLO_irb_arb = pref*ans(0)*wcbar_nlo
      if(cut)BLO_irb_arb = 0d0
c     store the kinematics of this mapping, for the histograms
      xpbb_pl(:,:,5) = xpbb
      xsbb_pl(:,:,5) = xsbb
      pdg_pl(:,5) = Born_leg_pdgs
c
      M2_S_SC_CC_gqqx = CF*(rho_ab*Ei_ar*Pjk_ira*BLO_ira_bra+rho_ba*Ei_br*Pjk_irb*BLO_irb_arb)
c     (minus sign: S_HCC = S_CC - S_SC_CC)
      wpl(4) = -CF*rho_ab*Ei_ar*Pjk_ira*BLO_ira_bra
      wpl(5) = -CF*rho_ba*Ei_br*Pjk_irb*BLO_irb_arb
c
c     soft double-hardcollinear kernel, eq. (C.30) TODO: Q_ij contribution is zero for ee->jj
      M2_S_CC_gqqx = M2_S_CC_gqqx*ws12_nlo*extra*%(proc_prefix_rr)s_fl_factor*xj*dble(%(proc_prefix_Born)s_den)/dble(%(proc_prefix_rr)s_den)
      M2_S_SC_CC_gqqx = M2_S_SC_CC_gqqx*ws12_nlo*extra*%(proc_prefix_rr)s_fl_factor*xj*dble(%(proc_prefix_Born)s_den)/dble(%(proc_prefix_rr)s_den)
      M2_S_HCC_gqqx = M2_S_CC_gqqx - M2_S_SC_CC_gqqx
c
      if(test_sector_function)then
        M2_S_HCC_gqqx = ws12_nlo*wcbar_nlo
        M2_S_CC_gqqx = ws12_nlo*wcbar_nlo
        M2_S_SC_CC_gqqx = ws12_nlo*wcbar_nlo
      endif
c
      call ct_log('KS_CC                  ',M2_S_CC_gqqx)
      call ct_log('KS_SC_CC               ',M2_S_SC_CC_gqqx)
c
c     scale variations and histograms
c     plot each term at the kinematics of its own mapping
      fpl = ws12_nlo*extra*%(proc_prefix_rr)s_fl_factor*xj*dble(%(proc_prefix_Born)s_den)/dble(%(proc_prefix_rr)s_den)
      do npl=1,5
         if(wpl(npl).eq.0d0)cycle
c        (scale of this mapping)
         call set_mur_from_momenta(xpbb_pl(:,:,npl),nexternal-2,pdg_pl(:,npl))
         wgtpl = +wpl(npl)*fpl*wgt_chan
         call nnlo_fill(wgtpl,0d0,0d0,born_qcd_power+2,wgt,xpbb_pl(:,:,npl),xsbb_pl(:,:,npl),nexternal-2,pdg_pl(:,npl))
      enddo
c
c     sanity check
      if(abs(M2_S_HCC_gqqx).ge.huge(1d0).or.isnan(M2_S_HCC_gqqx))then
         write(77,*)'Exception caught in M2_S_HCC_gqqx',M2_S_HCC_gqqx
         goto 999
      endif
c
      return
 999  ierr=1
      return
      end
