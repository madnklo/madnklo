
      double precision function M2_HC_SC_GGQ(k,i,j,xs,xp,wgt,xj,xjb,nit,extra,wgt_chan,ierr)
c     C(i,k) SC(i,j,k) - S(i) C(i,k) SC(i,j,k) kernel;
c     i, j is a g-g pair, k is a q (or qb)
c     2-jet version (4p sectors only)
      use sectors4_module
      implicit none
      include 'nexternal.inc'
      include 'coupl.inc'
      include 'math.inc'
      include 'damping_factors.inc'
      include 'colored_partons.inc'
      include 'mapped_labels_common.inc'
      include 'leg_PDGs.inc'
      include 'nsqso_born.inc'
      include 'input.inc'
      include 'run.inc'
      integer i,j,k,m,ierr,nit,itmp,jtmp,ktmp
      integer ib,jb,kb,mb,jbb,mbb
      double precision M2tmp,M2incC,M2_C_SC_ggq,M2_SC_SC_ggq,wgt,wgts(1),wgtpl,wgt_chan,xj,xjB,xjCS1,xjCS2
      double precision xs(nexternal,nexternal),xsb(nexternal-1,nexternal-1)
      double precision xsbb(nexternal-2,nexternal-2)
      double precision ccBLO_ijr_kmj
      double precision xp(0:3,nexternal),xpb(0:3,nexternal-1)
      double precision xpbb(0:3,nexternal-2)
      double precision sij,sik,sjk,sjr,sir,sbim,sbjk,sbjm,sbik,sbkm
      double precision zi,zj,Pijr,Ebk_jm,Ej_kr,Ei_jr,Cj
      double precision pref,extra,dot
      double precision alphas,ans(0:NSQSO_BORN)
      double precision alpha_qcd
      logical isNLOmappedQCDparton(nexternal-1)
      logical isLOmappedQCDparton(nexternal-2)
      logical flavourmatch_ijkj,flavourmatch_ijjk
c     set logical doplot
      logical doplot
      common/cdoplot/doplot
      double precision sCM
      common/cscm/sCM
      logical docut
      integer %(proc_prefix_rr)s_fl_factor
      common/%(proc_prefix_rr)s_flavour_factor/%(proc_prefix_rr)s_fl_factor
c     external
      integer get_color_dipole_index
      external get_color_dipole_index
      integer, parameter :: HEL = - 1
      double precision   %(proc_prefix_Born)s_GET_CCBLO
      integer %(proc_prefix_rr)s_den
      common/%(proc_prefix_rr)s_iden/%(proc_prefix_rr)s_den
      integer %(proc_prefix_Born)s_den
      common/%(proc_prefix_Born)s_iden/%(proc_prefix_Born)s_den
      integer isec,jsec,ksec,lsec,iref
      common/cpartindices/isec,jsec,ksec,lsec,iref
      integer asec,bsec,csec,dsec
      common/csecindices/asec,bsec,csec,dsec
      integer map1,map2
      integer real_leg_pdgs(nexternal-1),Born_leg_pdgs(nexternal-2)
      common/c_NNLO_U_PDGs/real_leg_pdgs,Born_leg_pdgs
      integer real_mapped_labels(nexternal),Born_mapped_labels(nexternal-1)
      common/c_NNLO_mapped_labels/real_mapped_labels,Born_mapped_labels
      logical test_sector_function
      common/ctestsecfun/test_sector_function
c
c     initialise
      M2_HC_SC_ggq=0d0
      M2_C_SC_ggq=0d0
      M2_SC_SC_ggq=0d0
      M2tmp=0d0
      ierr=0
c
c     check sector topology: this kernel is specialised to 2 jets in a 4p sector
      if(nexternal.ne.6.or.lsec.eq.0) then
        write (*,*) 'M2_HC_SC_ggq (2j) called outside 2j 4p sectors',nexternal,asec,bsec,csec,dsec
        stop 1
      endif
c
c     check flavour match
      flavourmatch_ijjk = leg_PDGs(i).eq.leg_PDGs(j).and.abs(leg_PDGs(k)).le.5.and.leg_PDGs(i).ne.leg_PDGs(k)
      flavourmatch_ijkj = leg_PDGs(i).eq.leg_PDGs(k).and.abs(leg_PDGs(j)).le.5.and.leg_PDGs(i).ne.leg_PDGs(j)
      if(leg_pdgs(i).eq.0 .or. .not.(flavourmatch_ijjk.or.flavourmatch_ijkj)) then
        write(*,*) 'Flavour mismatch in M2_HC_SC_ggq',leg_PDGs(i),leg_PDGs(j),leg_PDGs(k)
        stop 1
      endif
c
c     overall kernel prefix
c     renormalisation scale and prefactor: set right before each matrix
c     element below, on the remapped kinematics passed to it
c
c     include sector function
c     (wc_nlo = 1 for 2j 4p sectors, as in M2_HC_gq)
      wc_nlo = 1d0
c
c     invariant quantities
      sij = xs(i,j)
      sik = xs(i,k)
      sjk = xs(j,k)
c
c     fill mapped labels [ijr,kmj]
      call fill_real_mapped_labels(i,j,leg_pdgs,real_leg_pdgs)
      kb = real_labels(k,i,j)
      jb = real_labels(j,i,j)
      ib = real_labels(i,i,j)
      do m=1,nexternal
         if(.not.isNNLOQCDparton(m)) cycle
         if(m.eq.i.or.m.eq.j.or.m.eq.k) cycle
         call fill_born_mapped_labels(kb,real_labels(m,i,j),real_leg_pdgs,born_leg_pdgs)
      enddo
c
c     mutual-recoiler mapping: [ij(k lsec),kmj]
      call phase_space_K1_inv(i,j,k,lsec,xp,xpb,nexternal,leg_PDGs,xjCS1,real_labels(:,i,j))
      call invariants_from_p(xpb,nexternal-1,xsb,ierr)
      if(ierr.eq.1)goto 999
c
c     eikonal double sum
      do m=1,nexternal
         if(.not.isnnloqcdparton(m))cycle
         if(m.eq.i.or.m.eq.j.or.m.eq.k)cycle
         mb = real_labels(m,i,j)
         jbb = born_labels(jb,kb,mb)
         mbb = born_labels(mb,kb,mb)
c
c     underlying Born configuration is remapped
         call phase_space_CS_inv(kb,mb,jb,xpb,xpbb,nexternal-1,real_leg_PDGs,xjCS2,born_labels(:,kb,mb))
         if(xjCS1.eq.0d0.or.xjCS2.eq.0d0)goto 999
c     possible cuts
         if(docut(xpbb,nexternal-2,Born_leg_pdgs,0))cycle
         call invariants_from_p(xpbb,nexternal-2,xsbb,ierr)
         if(ierr.eq.1)goto 999
c
c     call colour-connected Born matrix element
c     renormalisation scale for the remapped kinematics xpbb
         call set_mur_from_momenta(xpbb,nexternal-2,Born_leg_pdgs)
         alphas=alphas_current
         pref=-(8d0*pi*alphas)**2
         call %(proc_prefix_Born)s_ME_ACCESSOR_HOOK(xpbb,hel,alphas,ANS)
         ccBLO_ijr_kmj = %(proc_prefix_Born)s_GET_CCBLO(jbb,mbb)
c
c     z with respect to the parent of (k,m), as in K1 (HC_gq_2j) and in
c     HC_CC_gqgq_2j, HC_SC_ggq_CC_gqgq_2j: with another reference vector
c     the integral over (i,j) is the same, but the K12 kernels do not
c     cancel locally for s_km -> 0 (behaviour 1/s_km, not integrable)
         sir = 2d0*dot(xp(:,i),xpbb(:,mbb))
         sjr = 2d0*dot(xp(:,j),xpbb(:,mbb))
         if(sir.le.0d0.or.sjr.le.0d0)then
            write(77,*)'Inaccuracy 1 in M2_HC_SC_ggq',sir,sjr
            goto 999
         endif
         zi = sir/(sir+sjr)
         zj = 1d0 - zi
         Pijr = CF*(2d0*zj/zi+zi)
         Ei_jr = sjr/sij/sir
c
c     invariant quantities
         sbjm = xsb(jb,mb)
         sbkm = xsb(kb,mb)
         sbjk = xsb(jb,kb)
         Ebk_jm = sbjm/sbjk/sbkm
c
c     collinear soft-collinear sector, eq. (C.78)
         call get_sig2(xsb,alpha_mod_bar,nexternal-1)
         map1=real_labels(csec,i,j)
         map2=real_labels(dsec,i,j)
         call get_wsbar_nlo(map1,map2)
c
c     collinear soft-collinear kernel, eq. (C.33), times its sector function
c     TODO: some contributions are 0 for ee->jj
         M2tmp = 2d0*Pijr/sij*Ebk_jm*ccBLO_ijr_kmj
         M2tmp = M2tmp*pref*extra*%(proc_prefix_rr)s_fl_factor*xj
         M2tmp = M2tmp*dble(%(proc_prefix_Born)s_den)/dble(%(proc_prefix_rr)s_den)
         M2incC = M2tmp*wc_nlo*wsbar_nlo
         M2_C_SC_ggq = M2_C_SC_ggq + M2incC
c
c     soft-collinear soft-collinear kernel, eq. (C.34)
c     TODO: some contributions are 0 for ee->jj
         if(leg_PDGs(j).eq.21)then
           Cj = CA
         elseif(abs(leg_PDGs(j)).le.6)then
           Cj = CF
         endif
         M2tmp = 4d0*Cj*Ei_jr*Ebk_jm*ccBLO_ijr_kmj
         M2tmp = M2tmp*pref*wsbar_nlo*extra*%(proc_prefix_rr)s_fl_factor*xj
         M2tmp = M2tmp*dble(%(proc_prefix_Born)s_den)/dble(%(proc_prefix_rr)s_den)
         M2_SC_SC_ggq = M2_SC_SC_ggq + M2tmp
c
c     plot both terms, C_SC - SC_SC: a two-factor K12 term, which enters
c     the counterterm with a minus sign
         wgtpl=+(M2incC-M2tmp)*wgt*wgt_chan
         wgts=wgtpl
c     if(doplot)call histo_fill(xpbb,xsbb,nexternal-2,Born_leg_pdgs,wgtpl)
         if(doplot)call analysis_fill(xpbb,xsbb,nexternal-2,Born_leg_pdgs,wgts)
      enddo
c
      M2_HC_SC_ggq = M2_C_SC_ggq - M2_SC_SC_ggq
c
      if(test_sector_function) then
        M2_HC_SC_ggq = wsbar_nlo*wc_nlo-wsbar_nlo
        M2_C_SC_ggq = wc_nlo*wsbar_nlo
        M2_SC_SC_ggq = wsbar_nlo
      endif
c
      call ct_log('KC_SC                  ',M2_C_SC_ggq)
      call ct_log('KS_C_SC                ',M2_SC_SC_ggq)
c
c     sanity check
      if(abs(M2_HC_SC_ggq).ge.huge(1d0).or.isnan(M2_HC_SC_ggq))then
         write(77,*)'Exception caught in M2_HC_SC_ggq',M2_HC_SC_ggq
         goto 999
      endif
c
      return
 999  ierr=1
      return
      end
