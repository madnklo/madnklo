      subroutine int_counter_I1_NNLO_%(isec)d_%(jsec)d(p,sNLO,sLO,I1NNLO,ierr)
c     MSbar integrated counterterm
c     FINITE_PART = I1NNLO(0)
c     SINGLE_POLE = I1NNLO(-1)
c     DOUBLE_POLE = I1NNLO(-2)
      use sectors2_module
      implicit none
      INCLUDE 'nexternal.inc'
      INCLUDE 'damping_factors.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'coupl.inc'
      INCLUDE 'math.inc'
      INCLUDE 'input.inc'
      INCLUDE 'leg_PDGs_%(NLO_process)s.inc'
      INCLUDE 'colored_partons.inc'
      INCLUDE 'all_iref_list.inc'
      integer c,d,k,r,ierr
      double precision p(0:3,nexternal)
      double precision sNLO(nexternal,nexternal),sLO(nexternal-1,nexternal-1)
      double precision I1NNLO(-2:0),I1NNLOS(-2:0),I1NNLOHC(-2:0),I1S(-2:0),pref
      double precision RNLO,CCRNLO,JK1hc(-2:0)
      double precision hcgluon,wboth,sigboth
c     dI1: derivative with respect to log(muR^2) of the finite part that
c     is not given by the poles (scale variations), see below
      double precision hcglog,dI1
      common/c_dI1/dI1
      integer is,ia,ib
      INCLUDE 'all_sector_list.inc'
      double precision Lcd,Lkr,sigma_c,sigma_gamma
      double precision A20a,A21a,A20b,A20,A21
      DOUBLE PRECISION ALPHAS,ANS(0:NSQSO_BORN)
      DOUBLE PRECISION ALPHA_QCD
      INTEGER, PARAMETER :: HEL = - 1
      double precision  %(NLO_proc_str)sGET_CCBLO
      double precision vv,ypl,Q2,ddilog
      DOUBLE PRECISION SS,MK2,ML2
      double precision res
      integer isec,jsec,ksec,lsec,iref0
      common/csecindices/isec,jsec,ksec,lsec,iref0
      double precision pmass(nexternal)
      include 'pmass.inc'
c
c     initialise
      ierr=0
c     renormalisation scale for the kinematics of this integrated counterterm
      call set_mur_from_momenta(p,nexternal,leg_pdgs_%(NLO_process)s)
      alphas=alphas_current
      isec = %(isec)d
      jsec = %(jsec)d
      pref = alphas/(2d0*pi)
      I1NNLO = 0d0
      I1NNLOs = 0d0
      I1NNLOhc = 0d0
      hcgluon = 0d0
      hcglog = 0d0
      dI1 = 0d0
c
c     Hard-collinear contribution
c     hcgluon: its kinematics-dependent finite part due to gluon
c     emission (q -> qg and g -> gg, without g -> qqbar), see below
      do k=1,nexternal
        if(.not.isnloqcdparton(k))cycle
        if(pmass(k).ne.0d0)cycle

        if(k.eq.isec.or.k.eq.jsec)then
          Lkr = log(sNLO(k,iref_of_sec(isec,jsec))/muR_current**2)
          if(abs(leg_pdgs_%(NLO_process)s(k)).le.6) then
            I1NNLOhc(-2) = 0d0
            I1NNLOhc(-1) = I1NNLOhc(-1) + gamma_hc_q
            I1NNLOhc( 0) = I1NNLOhc( 0) - gamma_hc_q*Lkr + phi_hc_q
            hcgluon = hcgluon - gamma_hc_q*Lkr
            hcglog = hcglog + gamma_hc_q
          elseif(leg_pdgs_%(NLO_process)s(k).eq.21) then
            I1NNLOhc(-2) = 0d0
            I1NNLOhc(-1) = I1NNLOhc(-1) + gamma_hc_g
            I1NNLOhc( 0) = I1NNLOhc( 0) - gamma_hc_g*Lkr + phi_hc_g
            hcgluon = hcgluon + CA/6d0*Lkr
            hcglog = hcglog - CA/6d0
          endif
        elseif(k.ne.isec.and.k.ne.jsec)then
          if(size(leg_pdgs_%(NLO_process)s).le.6)then
            call get_JK1hc(isec,jsec,k,snlo,JK1hc,ierr)
            if(ierr.ne.0)return
            I1NNLOhc(-2) = 0d0
            I1NNLOhc(-1) = I1NNLOhc(-1) + JK1hc(-1)
            I1NNLOhc( 0) = I1NNLOhc( 0) + JK1hc( 0)
            hcgluon = hcgluon + JK1hc(0) - phi_hc_q
            hcglog = hcglog + gamma_hc_q
          else
            write(*,*) "ee --> >2j is not implemented"
            goto 999
          endif
        endif
      enddo
c
c     The finite part above depends on the sector, through the recoiler
c     (all_iref_list) and the map (3-parton or mutual recoil), hence the
c     sector functions of I1 and of the local K1 must be the same. In
c     the double real, the mapped sectors of the gluon emissions (gg q qx)
c     contain both orderings, (g,q) and (q,g), and
c        Wbar = (sig_gq+sig_qg)/sum(sig_gq+sig_qg),
c     while the real virtual, which multiplies I1, has
c        W_NLO = sig_gq/sum(sig_gq).
c     The g -> qqbar part (four quarks) only has (g,q) and needs W_NLO.
c     W_NLO and Wbar coincide in all the limits of the real virtual:
c     KRV and I12 are not affected. The poles and the constants do not
c     depend on the sector: only hcgluon needs Wbar.
c
c     TODO: temporary solution. The orderings above are assumed here, for
c     e+e- -> 2 jets, while they are decided by the filtering of the
c     double-real sectors (sectors_for_RR.py). They should be read from
c     the double-real sector lists, which the generator writes before the
c     real virtual, for each type of first splitting. To be reconsidered
c     if the filtering changes, and for 3 or more jets.
      call get_sig2(sNLO,nexternal)
      call get_W_NLO(isec,jsec)
      wboth=0d0
      sigboth=0d0
      do is=1,lensectors
         ia=all_sector_list(1,is)
         ib=all_sector_list(2,is)
         sigboth=sigboth+sig2(ia,ib)
         if(ia.eq.isec.and.ib.eq.jsec)wboth=wboth+sig2(ia,ib)
         if(any(all_sector_list(1,:).eq.ib.and.all_sector_list(2,:).eq.ia))cycle
         sigboth=sigboth+sig2(ib,ia)
         if(ia.eq.isec.and.ib.eq.jsec)wboth=wboth+sig2(ib,ia)
      enddo
      if(W_NLO.le.0d0.or.sigboth.le.0d0)goto 999
      wboth=wboth/sigboth
      I1NNLOhc(0) = I1NNLOhc(0) + (wboth/W_NLO-1d0)*hcgluon
c
      call %(NLO_proc_str)sME_ACCESSOR_HOOK(P,HEL,ALPHAS,ANS)
      RNLO = ANS(0)
      if(RNLO.lt.0d0.or.abs(RNLO).ge.huge(1d0).or.isnan(RNLO))then
        write(77,*) 'int_real: '
        write(77,*) 'Wrong RNLO', RNLO
        goto 999
      endif
      I1NNLOhc=I1NNLOhc*RNLO
c     the logs of muR in the term with wboth have no pole: they cancel in
c     the sum over the sectors only
      dI1 = pref*(wboth/W_NLO-1d0)*hcglog*RNLO
c
c     Soft contribution
      do c=1,nexternal
        if(.not.ISNLOQCDPARTON(c))cycle
        do d=1,nexternal
          if(.not.ISNLOQCDPARTON(d))cycle
          if(d.eq.c)cycle
          if(pmass(c).eq.0d0.and.pmass(d).eq.0d0)then
            Lcd = log(sNLO(c,d)/muR_current**2)
            I1S(-2) = 1d0
            I1S(-1) = 2d0 - Lcd
            I1S( 0) = 6d0-7d0/2d0*zeta2 - 2d0*Lcd + Lcd**2d0/2d0
            call %(NLO_proc_str)sME_ACCESSOR_HOOK(p,hel,alphas,ans)
            CCRNLO = %(NLO_proc_str)sGET_CCBLO(c,d)
            I1S = -I1S*CCRNLO
            I1NNLOs = I1NNLOs + I1S
          elseif(pmass(c).eq.0d0.and.pmass(d).ne.0d0)then
            continue
          elseif(pmass(c).ne.0d0.and.pmass(d).eq.0d0)then
            continue
          elseif(pmass(c).ne.0d0.and.pmass(d).ne.0d0)then
            continue
c     ML2=PMASS(I)**2
c     MK2=PMASS(J)**2
c     SS=SLO(I,J)
c     VV=DSQRT(SS**2-4D0*ML2*MK2)/SS
c     Q2=SS+ML2+MK2
c     YPL=1D0+(DSQRT(ML2)-DSQRT(Q2))*2D0*DSQRT(ML2)/SS
c     call nnlo_rv_sub(ss,vv,mk2,ml2,muR_current,ccRNLO,res)
c     I1NNLOs(0) = res
c     I1NNLO(-1) = I1NNLO(-1) + CCRNLO*(-1D0/2D0)*(2D0 - 1D0/VV*DLOG((1D0+VV)/(1D0-VV)) )
          endif
        enddo
      enddo

      I1NNLO = pref * (I1NNLOhc + I1NNLOs)
c     Torino to ML conversion factor (gamma[1-eps] -> exp[ eps eulergamma]):
c     zeta2/2 times the double pole, as in the NLO integrated counterterm
      I1NNLO(0) = I1NNLO(0) + pi**2/12d0 * I1NNLO(-2)
c
      if(abs(I1NNLO(0)).ge.huge(1d0).or.isnan(I1NNLO(0)))then
         write(77,*)'Exception caught in int_counter_I1_NNLO',I1NNLO(0)
         goto 999
      endif
c
      return
 999  ierr=1
      return
      end

      subroutine GET_JK1hc(i,j,k,s,JK1hc,ierr)
c     Jhc integral for ee->2j, with dependence on the K1 mutual-recoiler.
c     It corresponds to J_hc^q(s) rho(s_ij/s)
c     i,j label the surviving gluon-quark sector after integrating K1.
      implicit none
      include 'nexternal.inc'
      include 'coupl.inc'
      include 'math.inc'
      include 'colored_partons.inc'
      INCLUDE 'leg_PDGs_%(NLO_process)s.inc'
      integer i,j,k,ierr
      double precision s(nexternal,nexternal),ss,v,u,vlog
      double precision lmu,JK1hc(-2:0)
      double precision pmass(nexternal)
      include 'pmass.inc'

      JK1hc = 0d0
      mu_r  = mur_current
      ss    = s(i,j)+s(i,k)+s(j,k)
      lmu   = dlog(ss/mu_r**2)
      ierr  = 0

c     exactly 3 final-state QCD partons, and i,j = g,q
      if(any(isNLOQCDparton(1:2)).or.count(isNLOQCDparton).ne.3)return
      if(leg_PDGS_%(NLO_process)s(i).ne.21.or.abs(leg_PDGS_%(NLO_process)s(j)).gt.6)return

      if(any(pmass([i,j,k]).ne.0d0))return
      if(s(i,j).le.0d0.or.(s(i,k)+s(j,k)).le.0d0.or.mu_r.le.0d0)then
        ierr=1
        return
      endif
      v  = s(i,j)/ss
      u  = (s(i,k)+s(j,k))/ss
      vlog=0d0
      if(u.lt.1d-7)then
        vlog=-1d0+u/2d0
      else
        vlog=v*log(v)/u
      endif
      JK1hc(-2) = 0d0
      JK1hc(-1) = gamma_hc_q
      JK1hc( 0) = phi_hc_q-gamma_hc_q*(lmu+vlog+2d0*log(u))
      end
