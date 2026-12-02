
      double precision function M2_HC_CC_GQGQ(i,j,k,l,r,xs,xp,xsb,xpb,xsbb,xpbb,wgt,xj,xjb,nit,extra,wgt_chan,ierr)
c     C(i,j) C(i,j,k,l) * Wcollinear-doublecollinear - S(i) C(i,j) C(i,j,k,l) * Wsoftcollinear-doublecollinear
c     i, k are a g-g pair while j, l is a q (or qb) with any flavour
      use sectors4_module
      implicit none
      include 'nexternal.inc'
      include 'coupl.inc'
      include 'math.inc'
      include 'nsqso_born.inc'
      include 'leg_PDGs.inc'
      include 'input.inc'
      include 'run.inc'
      integer i,j,k,l,r,ierr,nit
      integer jb,kb,rb
      double precision pref,M2_C_CC_gqgq,M2_SC_CC_gqgq,M2tmp,wgt,wgts(1),wgtpl,wgt_chan,xj,xjb,extra
      double precision xs(nexternal,nexternal),xsb(nexternal-1,nexternal-1)
      double precision xsbb(nexternal-2,nexternal-2)
      double precision BLO,KKBLO
      double precision dot
      double precision xp(0:3,nexternal),xpb(0:3,nexternal-1)
      double precision xpbb(0:3,nexternal-2)
      double precision ktb(0:3),ktb2,kt(0:3),kt2
      double precision x,y,xinit
      double precision ans(0:NSQSO_BORN)
      double precision sij,sir,sjr,sbjk,sbjr,sbkr
      double precision zi,zj,zbj,zbk,zbki
      double precision Pij,Qij,Pb_jk,Ei_jr,Eb_jkr,Eb_kjr
      double precision alphas,alpha_qcd
      integer, parameter :: hel = - 1
      logical flavourmatch
c     set logical doplot
      logical doplot
      common/cdoplot/doplot
      double precision sCM
      common/cscm/sCM
      logical docut
      double precision %(proc_prefix_Born)s_GET_KKBLO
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
      integer map1,map2,parent_leg
      integer real_leg_pdgs(nexternal-1),Born_leg_pdgs(nexternal-2)
      common/c_NNLO_U_PDGs/real_leg_pdgs,Born_leg_pdgs
      integer real_mapped_labels(nexternal),Born_mapped_labels(nexternal-1)
      common/c_NNLO_mapped_labels/real_mapped_labels,Born_mapped_labels
      logical test_sector_function
      common/ctestsecfun/test_sector_function
c
c     initialise
      M2_HC_CC_gqgq=0d0
      M2_C_CC_gqgq=0d0
      M2_SC_CC_gqgq=0d0
      M2tmp=0d0
      ierr=0
c
c     check sector topology
      if(asec.eq.bsec.and.asec.eq.csec.and.asec.eq.dsec) then
        write (*,*) 'Wrong topology in M2_HC_CC_gqgq',asec,bsec,csec,dsec
        stop 1
      endif
c
c     check flavour match
      flavourmatch = leg_PDGs(i).eq.leg_PDGs(k).and.leg_PDGs(j).eq.leg_PDGs(l).and.abs(leg_PDGs(j)).le.5.and.leg_pdgs(i).ne.21
      if(.not.(flavourmatch))then
        write(*,*) 'Flavour mismatch in M2_HC_CC_gqgq', leg_PDGs(i),leg_PDGs(j),leg_PDGs(k)
        stop 1
      endif
c
c     possible cuts
      if(docut(xpbb,nexternal-2,Born_leg_pdgs,0))return
c
c     overall kernel prefix
c     renormalisation scale for the (mapped) kinematics of the matrix element
      call set_mur_from_momenta(xpbb,nexternal-2,Born_leg_pdgs)
      alphas=alphas_current
      pref=64d0*pi**2*alphas**2
c
c     invariant quantities
      sij  = xs(i,j)
      sir  = xs(i,r)
      sjr  = xs(j,r)
      zi   = sir/(sir+sjr)
      zj   = 1d0-zi
c
c     TODO: recoiler
      call invariants_from_p(xpb,nexternal-1,xsb,ierr)
      if(ierr.eq.1)goto 999
      jb = real_mapped_labels(j)
      kb = real_mapped_labels(k)
      rb = real_mapped_labels(r)
      sbjr = xsb(jb,rb)
      sbkr = xsb(kb,rb)
      sbjk = xsb(jb,kb)
      if(sbjk.lt.0d0.or.sbjr.lt.0d0.or.sbkr.lt.0d0) then
        write(77,*)'Inaccuracy 2 in M2_HC_CC_gqgq',sbjk,sbjr,sbkr
        goto 999
      endif
      zbj = sbjr/(sbjr+sbkr)
      zbk = 1d0-zbj
      parent_leg = real_mapped_labels(jb)
c
      call invariants_from_p(xpbb,nexternal-2,xsbb,ierr)
      if(ierr.eq.1)goto 999
c
c     calculate kt between i and j, as well as ktb between jb and kb
c     TODO: check if labels are fine after reshufflings
      kt(:) = zj*xp(:,i) - zi*xp(:,j) -(zj-zi)*sij/(sir+sjr)*xp(:,r)
      kt2 = -zi*zj*sij
      ktb(:) = zbk*xpb(:,jb) - zbj*xpb(:,kb) + (zbk-zbj)*sbjk/(sbjr+sbkr)*xpb(:,rb)
      ktb2 = -zbj*zbk*sbjk
c
c     call Born matrix element
      call %(proc_prefix_Born)s_ME_ACCESSOR_HOOK(xpbb,hel,alphas,ans)
      BLO = ANS(0)
c
      KKBLO = %(proc_prefix_Born)s_GET_KKBLO(parent_leg,xpbb,ktb)
c
c     collinear double-collinear kernel, eq. (C.46) of 2212.11190v2 TODO
      Pij = 2d0*CA*(zi/zj+zj/zi+zi*zj)
      Qij = -2d0*CA*zi*zj
      Pb_jk = CF*(2d0*zbk/zbj+zbj)
      Eb_jkr = sbkr/sbjk/sbjr
      Eb_kjr = sbjr/sbjk/sbkr
      M2tmp = Pij/sbjk*(Pb_jk*BLO+2d0*KKBLO)
      M2tmp = M2tmp + 2d0*CA*Eb_kjr*(-BLO+2d0*KKBLO)
      M2tmp = M2tmp - 2d0*CF*Eb_jkr*Qij*(-1d0+2d0*dot(kt,ktb)**2/kt2/ktb2)
      M2_C_CC_gqgq = M2tmp/sij
c
c     compute collinear double-collinear sector function eq. (C.88) of 2212.11190v2
      call get_sig2(xs,alpha_mod,nexternal)
      call get_wc_nlo(i,j,ksec,r)
      call get_sig2(xsb,alpha_mod_bar,nexternal-1)
      map1=real_mapped_labels(csec)
      map2=real_mapped_labels(dsec)
      call get_wcbar_nlo(map1,map2,rb)
      M2_C_CC_gqgq=M2_C_CC_gqgq*wc_nlo*wcbar_nlo
c
c     soft-collinear double-collinear kernel, eq. (C.47) of 2212.11190v2
      Ei_jr = sjr/sij/sir
      M2_SC_CC_gqgq = 2d0*CA*Ei_jr*(Pb_jk*BLO+2d0*KKBLO)/sbjk
c
c     compute soft-collinear double-collinear sector function eq. (C.89) of 2212.11190v2
      call get_sig2(xsb,alpha_mod_bar,nexternal-1)
      map1=real_mapped_labels(csec)
      map2=real_mapped_labels(dsec)
      call get_wcbar_nlo(map1,map2,rb)
      M2_SC_CC_gqgq=M2_SC_CC_gqgq*wcbar_nlo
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
      call ct_log('KC_CC                  ',M2_C_CC_gqgq,i)
      call ct_log('KS_C_CC                ',M2_SC_CC_gqgq,i)
c
c     plot
      wgtpl=-M2_HC_CC_gqgq*wgt/nit*wgt_chan
      wgts=wgtpl
c      if(doplot)call histo_fill(xpbb,xsbb,nexternal-2,Born_leg_pdgs,wgtpl)
      if(doplot)call analysis_fill(xpbb,xsbb,nexternal-2,Born_leg_pdgs,wgts)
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
