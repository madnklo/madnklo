

      SUBROUTINE SUB_M2_HC_RV_gq(ia,ib,ir,xs,xp,xsb,xpb,wgt,xj,xjb,nit,extra,wgt_chan,ierr,ret)
c     collinear limit C_(ia,ib) * Wcollinear for RV
c     this is meant to represent the full collinear
c     for sector (ia,ib)
      use sectors2_module
      implicit none
      include 'nexternal.inc'
      include 'coupl.inc'
      include 'math.inc'
      include 'nsqso_born.inc'
      include 'qcd_power.inc'
      include 'V_nsquaredSO.inc'
      include 'leg_PDGs.inc'
      include 'input.inc'
      include 'run.inc'
      include 'rv_mapped_labels_common.inc'
      double precision ret(-2:0)
      double precision M2_C_gq(-2:0),M2_C_gq_0,M2_SC_gq(-2:0)
      integer i,ia,ib,ir,ierr,nit,parent_leg
      double precision pref,wgt,wgt_chan,xj,xjb,extra,fpl,tree
      double precision xs(nexternal,nexternal),xsb(nexternal-1,nexternal-1)
      double precision BLO,VNLO(-2:0),EIK0,EIK1(-2:0)
      double precision xp(0:3,nexternal),xpb(0:3,nexternal-1)
      double precision sab,sar,sbr,x,logab
      double precision ANS(0:NSQSO_BORN)
      double precision res_delta(-2:0)
      integer, parameter :: hel = - 1
      double precision alphas,alpha_qcd
      double precision ddilog
c     set logical doplot
      logical doplot
      common/cdoplot/doplot
      double precision sCM
      common/cscm/sCM
      logical docut
      integer %(proc_prefix_real)s_fl_factor
      common/%(proc_prefix_real)s_flavour_factor/%(proc_prefix_real)s_fl_factor
      integer %(proc_prefix_real)s_den
      common/%(proc_prefix_real)s_iden/%(proc_prefix_real)s_den
      integer %(proc_prefix_HC_RV_gq)s_den
      common/%(proc_prefix_HC_RV_gq)s_iden/%(proc_prefix_HC_RV_gq)s_den
      integer isec,jsec,ksec,lsec,iref
      common/csecindices/isec,jsec,ksec,lsec,iref
      integer underlying_leg_pdgs(nexternal-1)
      common/c_U_PDGs/underlying_leg_pdgs
      logical v_init
      data v_init/.true./
      integer v_matelem_array_dim
      real*8 , allocatable :: v_matelem(:,:)
      integer v_returncode
      integer v_nsquaredso_loop
      real*8 , allocatable :: v_prec_found(:)
      double precision pmass(nexternal)
      include 'pmass.inc'
c
c     initialise
      ret=0d0
      M2_C_gq_0=0d0
      M2_C_gq=0d0
      M2_SC_gq=0d0
      ierr=0
c
c     checks
      if(.not.(abs(leg_pdgs(ib)).le.6.and.leg_pdgs(ia).eq.21))then
         write(*,*)'Wrong pdgs in M2_HC_RV_gq',leg_pdgs(ia),leg_pdgs(ib)
         stop
      endif
      if(.not.((ia.eq.isec.and.ib.eq.jsec).or.(ia.eq.jsec.and.ib.eq.isec)))then
         write(*,*)'Wrong indices in M2_HC_RV_gq',ia,ib,isec,jsec
         stop
      endif
c
      if (v_init) then
        v_init=.false.
        call %(V_long_proc_prefix)sget_answer_dimension(v_matelem_array_dim)
        allocate(v_matelem(0:3,0:v_matelem_array_dim))
        call %(V_long_proc_prefix)sget_nsqso_loop(v_nsquaredso_loop)
        allocate(v_prec_found(0:v_nsquaredso_loop))
      endif
c
c     possible cuts (delta_hc_rv_gq has other mappings: it cuts each of
c     them separately)
      if(docut(xpb,nexternal-1,underlying_leg_pdgs,0))goto 10
c
c     overall kernel prefix
c     renormalisation scale for the (mapped) kinematics of the matrix element
      call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
      alphas=alphas_current
      pref=8d0*pi*alphas
c
c     invariant quantities
      sab = xs(ia,ib)
      sar = xs(ia,ir)
      sbr = xs(ib,ir)
      x   = sbr/(sar+sbr)
      logab = dlog(sab/muR_current**2)
c
      EIK0     =  SBR/(SAB*SAR)
      EIK1(-2) =  CA*EIK0
      EIK1(-1) = -CA*EIK0*log(sab*sar/sbr/muR_current**2)
      EIK1( 0) =  CA*EIK0/2d0*(log(sab*sar/sbr/muR_current**2)**2-5d0*zeta2)
c     EIK1 (B.5) is calculated in a different convention than MadLoop
c     Torino to ML conversion factor (gamma[1-eps] -> exp[eps eulergamma])
      EIK1( 0) =  EIK1( 0)+CA*EIK0*zeta2/2d0
c
c     safety check
      if(sab.le.0d0.or.sar+sbr.le.0d0.or.x.le.0d0.or.x.ge.1d0)then
         write(77,*)'Inaccuracy 1 in M2_HC_RV_gq',sab,sar+sbr,x
         goto 999
      endif
c
c     call Born
      call %(proc_prefix_HC_RV_gq)s_ME_ACCESSOR_HOOK(xpb,hel,alphas,ANS)
      BLO = ANS(0)
      call %(V_long_proc_prefix)ssloopmatrix_thres(xpb,v_matelem,-1.0d0,v_prec_found,v_returncode)
      VNLO(-2:0) = [(V_MATELEM(i,0), i=3,1,-1)]
c
c     In the following equation the x variable is related to the quark energy
      M2_C_gq_0=BLO*CF*((1d0-x)+2d0*x/(1d0-x))
c
      M2_C_gq(-2:0) = VNLO*CF*((1d0-x)+2d0*x/(1d0-x))
      M2_C_gq(-2) = M2_C_gq(-2) + alphas/2d0/pi*M2_C_gq_0*(-CA)
      M2_C_gq(-1) = M2_C_gq(-1) + alphas/2d0/pi*M2_C_gq_0*(CA*logab+CA*dlog(1d0-x)+(2d0*CF-CA)*dlog(x)-BETA0/2D0)
      M2_C_GQ( 0) = M2_C_GQ(0) + alphas/2d0/pi*(M2_C_GQ_0*(CA*(7d0*zeta2-logab**2)/2d0+CA*(ddilog(-x/(1d0-x))-logab*dlog(1d0-x))+(2d0*CF-CA)*(ddilog(-(1d0-x)/x)-logab*dlog(x)))+BLO*CF*(CA-CF))
c     Ptilde (B.27) is calculated in a different convention than MadLoop
c     Torino to ML conversion factor (gamma[1-eps] -> exp[eps eulergamma])
      M2_C_GQ( 0) = M2_C_GQ(0) + alphas/2d0/pi*M2_C_GQ_0*(-CA)*zeta2/2d0

      if(ia.eq.isec) then
         M2_SC_gq(-2:0) = 2d0*CF*(EIK0*VNLO(-2:0)-alphas/2d0/pi*EIK1(-2:0)*BLO)
         M2_SC_gq(-1)   = M2_SC_gq(-1)-2d0*CF*alphas/2d0/pi*beta0/2d0*EIK0*BLO
      else
         continue
      endif
c
c     compute collinear limit of sector function
      call get_wc_nlo(isec,jsec,iref)
      M2_C_gq =  M2_C_gq*wc_nlo
c     tree-level counterterm, multiplied by the coupling renormalisation
      tree = M2_C_gq_0*wc_nlo/sab
      if(ia.eq.isec)tree = tree-2d0*CF*EIK0*BLO
      ret = M2_C_gq/sab-M2_SC_gq
c     include prefactors
      fpl = dble(%(proc_prefix_HC_RV_gq)s_den)/dble(%(proc_prefix_real)s_den)*%(proc_prefix_real)s_fl_factor*pref*xj*extra
      ret = ret*fpl
      tree = tree*fpl*(born_qcd_power+1)*beta0/2d0*alphas/2d0/pi
c
c     scale variations and histograms
      call nnlo_fill(-ret(0)*wgt_chan,-(ret(-1)+tree)*wgt_chan,-ret(-2)/2d0*wgt_chan,born_qcd_power+2,wgt,xpb,xsb,nexternal-1,underlying_leg_pdgs)
c
c     sanity check
      if(abs(ret(0)).ge.huge(1d0).or.isnan(ret(0)))then
         write(77,*)'Exception caught in M2_HC_RV_gq',ret(0)
         goto 999
      endif
c
c     add delta_hc_rv_gq (all prefactors included)
 10   call DELTA_HC_RV_gq(ia,ib,ir,xs,xp,wgt,xj,xjB,nit,extra,wgt_chan,ierr,res_delta)
      ret = ret + res_delta
c
      return
 999  ierr=1
      return
      end


      SUBROUTINE DELTA_HC_RV_gq(i,j,r,xs,xp,wgt,xj,xjB,nit,extra,wgt_chan,ierr,ret)
c     collinear limit C_(ia,ib) * Wcollinear for RV
c     this is meant to represent the full collinear
c     for sector (ia,ib)
      use sectors2_module
      implicit none
      include 'nexternal.inc'
      INCLUDE 'coupl.inc'
      include 'math.inc'
      include 'nsqso_born.inc'
      include 'qcd_power.inc'
      include 'leg_PDGs.inc'
      INCLUDE 'input.inc'
      INCLUDE 'run.inc'
      include 'rv_mapped_labels_common.inc'
      double precision ret(-2:0)
      double precision delta_C(-2:0),delta_SC(-2:0)
c     delta_C, delta_SC before the current mapping, and its contribution
      double precision prev_C(-2:0),prev_SC(-2:0),inc(-2:0)
      integer i,j,r,rp,c,d,k,l,ierr,nit
      integer ib,jb,cb,db,rb
      double precision pref,wgt,wgt_chan,fpl,xj,xjB,xjcs,extra
      double precision xs(nexternal,nexternal),xsb(nexternal-1,nexternal-1)
      double precision xp(0:3,nexternal),xpb(0:3,nexternal-1)
      double precision sij,sir,sjr,x,Pij_r,Pij_rp,Ei_jr,JhcJ(-2:0)
      double precision sic,sjc,scd,sbcd,sid,sjd,sbic,sbjc,sbir,sbjr
      double precision lcd,lcd2,lic,lic2,ljc,ljc2
      double precision ljr,ljr2,licr,licr2,ljcr,ljcr2
      double precision ans(0:nsqso_born),ccblo
      integer, parameter :: hel = - 1
      double precision alphas,alpha_qcd
      double precision %(proc_prefix_HC_RV_gq)s_GET_CCBLO
      double precision c_l(nexternal),rho_ij,rho_ji
      double precision gamma_hc_l(nexternal),phi_hc_l(nexternal)
c     set logical doplot
      logical doplot
      common/cdoplot/doplot
      double precision sCM
      common/cscm/sCM
      logical docut
      integer %(proc_prefix_real)s_fl_factor
      common/%(proc_prefix_real)s_flavour_factor/%(proc_prefix_real)s_fl_factor
      integer %(proc_prefix_real)s_den
      common/%(proc_prefix_real)s_iden/%(proc_prefix_real)s_den
      integer %(proc_prefix_HC_RV_gq)s_den
      common/%(proc_prefix_HC_RV_gq)s_iden/%(proc_prefix_HC_RV_gq)s_den
      integer isec,jsec,ksec,lsec,iref
      common/csecindices/isec,jsec,ksec,lsec,iref
      integer underlying_leg_pdgs(nexternal-1)
      common/c_U_PDGs/underlying_leg_pdgs
      include 'colored_partons.inc'
      double precision pmass(nexternal)
      include 'pmass.inc'
c     initialise
      ret=0d0
      delta_C=0d0
      delta_SC=0d0
      rp=0
      ierr=0
c
c     checks
      if(.not.(abs(leg_pdgs(j)).le.6.and.leg_pdgs(i).eq.21))then
         write(*,*)'Wrong pdgs in DELTA_HC_RV_gq',leg_pdgs(i),leg_pdgs(j)
         stop
      endif
      if(.not.((i.eq.isec.and.j.eq.jsec).or.(i.eq.jsec.and.j.eq.isec)))then
         write(*,*)'Wrong indices in DELTA_HC_RV_gq',i,j,isec,jsec
         stop
      endif
c
      do l=1,nexternal
        if(.not.isnloqcdparton(l))cycle
        if(abs(leg_pdgs(l)).le.6) then
          c_l(l)        = cf
          gamma_hc_l(l) = gamma_hc_q
          phi_hc_l(l)   = phi_hc_q
        elseif(leg_pdgs(l).eq.21) then
          c_l(l)        = ca
          gamma_hc_l(l) = gamma_hc_g
          phi_hc_l(l)   = phi_hc_g
        else
          write(*,*) 'Wrong colours in delta_HC_RV_gq', l, leg_pdgs(l)
          stop
        endif
      enddo

      if(leg_pdgs(i).eq.21.and.abs(leg_pdgs(j)).le.6)then
        rho_ij = rho_gq
        rho_ji = rho_qg
      elseif(leg_pdgs(j).eq.21.and.abs(leg_pdgs(i)).le.6)then
        rho_ij = rho_qg
        rho_ji = rho_gq
      endif

c     invariant quantities
      sij = xs(i,j)
      sir = xs(i,r)
      sjr = xs(j,r)
      x   = sjr/(sir+sjr)
      Pij_r = CF * (2d0*x/(1d0-x)+(1d0-x))
      Ei_jr = C_l(j) * 2d0 * sjr/sij/sir
      if(sij.le.0d0.or.sir+sjr.le.0d0.or.x.le.0d0.or.x.ge.1d0)then
         write(77,*)'Inaccuracy 1 in DELTA_HC_RV_gq',sij,sir+sjr,x
         goto 999
      endif
c
c     collinear limit of the sector function (it multiplies delta_C)
      call get_wc_nlo(i,j,r)
c     normalisation of each term in the integrand, for the scale
c     variations and the histograms, filled at the kinematics of its
c     mapping. The Delta terms have no (mu^2)^eps, hence no logs of
c     muR, except those with JhcJ
      fpl = -dble(%(proc_prefix_HC_RV_gq)s_den)/dble(%(proc_prefix_real)s_den)
      fpl = fpl*%(proc_prefix_real)s_fl_factor*xj*extra*wgt_chan/(2d0*pi)
c
      call fill_mapped_labels(i,j,leg_pdgs,underlying_leg_pdgs)
      ib = mapped_labels(i,i,j)
      jb = mapped_labels(j,i,j)
      rb = mapped_labels(r,i,j)

      do c=1,nexternal
        if(.not.isNLOQCDparton(c))cycle
        if(c.eq.i.or.c.eq.j) cycle

c       needed by all mappings: set before the cuts
        sic = xs(i,c)
        sjc = xs(j,c)
        cb  = mapped_labels(c,i,j)

c       mapping [ijr]
        call phase_space_CS_inv(i,j,r,xp,xpb,nexternal,leg_PDGs,xjCS,mapped_labels(:,i,j))
        if(xjCS.eq.0d0) goto 999
        if(docut(xpb,nexternal-1,underlying_leg_pdgs,0)) goto 11
        call invariants_from_p(xpb,nexternal-1,xsb,ierr)
        if(ierr.eq.1) goto 999
        call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
        alphas=alphas_current
        pref=8d0*pi*alphas
        prev_C  = delta_C
        prev_SC = delta_SC

        do d=1,nexternal
          if(.not.isNLOQCDparton(d))cycle
          if(d.eq.i.or.d.eq.j.or.d.eq.c) cycle

          sid = xs(i,d)
          sjd = xs(j,d)
          scd = xs(c,d)
          db  = mapped_labels(d,i,j)
          sbcd = xsb(cb,db)
          lcd  = dlog(scd/sbcd)
          lcd2 = dlog(scd/sbcd)**2d0/2

          call %(proc_prefix_HC_RV_gq)s_me_accessor_hook(xpb,hel,alphas,ans)
          ccblo = %(proc_prefix_HC_RV_gq)s_get_ccblo(cb,db)
          delta_C(-1) = delta_C(-1) - alphas*pref * Pij_r/sij * ccblo * lcd
          delta_C( 0) = delta_C( 0) + alphas*pref * Pij_r/sij * ccblo * lcd2
          if(i.eq.isec) then
            delta_SC(-1) = delta_SC(-1) - alphas*pref * Ei_jr * ccblo * lcd
            delta_SC( 0) = delta_SC( 0) + alphas*pref * Ei_jr * ccblo * lcd2
          endif
        enddo

        sbjc = xsb(jb,cb)
        ljc  = dlog(sbjc/(sir+sjr))
        ljc2 = dlog(sbjc/(sir+sjr))**2d0/2
        ljr  = dlog(sjr/(sir+sjr))
        ljr2 = dlog(sjr/(sir+sjr))**2d0/2

        call %(proc_prefix_HC_RV_gq)s_me_accessor_hook(xpb,hel,alphas,ans)
        ccblo = %(proc_prefix_HC_RV_gq)s_get_ccblo(jb,cb)
        delta_C(-1) = delta_C(-1) + alphas*pref * Pij_r/sij * 2d0*ccblo * ljc
        delta_C( 0) = delta_C( 0) - alphas*pref * Pij_r/sij * 2d0*ccblo * ljc2
        !the following terms vanish with their r' counterpart for ee->2j
        !delta_C(-1) = delta_C(-1) + alphas*pref * Pij_r/sij * ans(0) * gamma_hc_l(c)
        !delta_C( 0) = delta_C( 0) + alphas*pref * Pij_r/sij * ans(0) * phi_hc_l(c)
        if(i.eq.isec) then
          delta_SC(-1) = delta_SC(-1) - alphas*pref * Ei_jr * 2d0*ccblo * (ljr-ljc)
          delta_SC( 0) = delta_SC( 0) + alphas*pref * Ei_jr * 2d0*ccblo * (ljr2-ljc2)
          !the following terms vanish with their r' counterpart for ee->2j
          !delta_C(-1) = delta_C(-1) + alphas*pref * Ei_jr * ans(0) * gamma_hc_l(c)
          !delta_C( 0) = delta_C( 0) + alphas*pref * Ei_jr * ans(0) * phi_hc_l(c)
        endif
        inc = (delta_C-prev_C)*wc_nlo-(delta_SC-prev_SC)
        call nnlo_fill(fpl*inc(0),0d0,0d0,born_qcd_power+2,wgt,xpb,xsb,nexternal-1,underlying_leg_pdgs)

c       mapping [jri]
 11     call phase_space_CS_inv(j,r,i,xp,xpb,nexternal,leg_PDGs,xjCS,mapped_labels(:,i,j))
        if(xjCS.eq.0d0) goto 999
        if(docut(xpb,nexternal-1,underlying_leg_pdgs,0)) goto 12
        call invariants_from_p(xpb,nexternal-1,xsb,ierr)
        if(ierr.eq.1) goto 999
        call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
        alphas=alphas_current
        pref=8d0*pi*alphas
        prev_C  = delta_C
        prev_SC = delta_SC

        sbic  = xsb(ib,cb)
        sbir  = xsb(ib,rb)
        lic   = dlog(sbic/sbir)
        lic2  = dlog(sbic/sbir)**2d0/2
        licr  = dlog(sir*sbic/sbir/sic)
        licr2 = dlog(sir*sbic/sbir/sic)**2d0/2

        call %(proc_prefix_HC_RV_gq)s_me_accessor_hook(xpb,hel,alphas,ans)
        ccblo = %(proc_prefix_HC_RV_gq)s_get_ccblo(jb,cb)
        delta_C(-1) = delta_C(-1) - alphas*pref * Pij_r/sij * rho_ij*ccblo * (lic-licr)
        delta_C( 0) = delta_C( 0) + alphas*pref * Pij_r/sij * rho_ij*ccblo * (lic2-licr2)
        if(i.eq.isec) then
          delta_SC(-1) = delta_SC(-1) - alphas*pref * Ei_jr * ca/c_l(j)*ccblo * (lic-licr)
          delta_SC( 0) = delta_SC( 0) + alphas*pref * Ei_jr * ca/c_l(j)*ccblo * (lic2-licr2)
        endif
        inc = (delta_C-prev_C)*wc_nlo-(delta_SC-prev_SC)
        call nnlo_fill(fpl*inc(0),0d0,0d0,born_qcd_power+2,wgt,xpb,xsb,nexternal-1,underlying_leg_pdgs)

c       mapping [irj]
 12     call phase_space_CS_inv(i,r,j,xp,xpb,nexternal,leg_PDGs,xjCS,mapped_labels(:,i,j))
        if(xjCS.eq.0d0) goto 999
        if(docut(xpb,nexternal-1,underlying_leg_pdgs,0)) cycle
        call invariants_from_p(xpb,nexternal-1,xsb,ierr)
        if(ierr.eq.1) goto 999
        call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
        alphas=alphas_current
        pref=8d0*pi*alphas
        prev_C  = delta_C
        prev_SC = delta_SC

        sbjc  = xsb(jb,cb)
        sbjr  = xsb(jb,rb)
        ljc   = dlog(sbjc/sbjr)
        ljc2  = dlog(sbjc/sbjr)**2d0/2
        ljcr  = dlog(sjr*sbjc/sbjr/sjc)
        ljcr2 = dlog(sjr*sbjc/sbjr/sjc)**2d0/2

        call %(proc_prefix_HC_RV_gq)s_me_accessor_hook(xpb,hel,alphas,ans)
        ccblo = %(proc_prefix_HC_RV_gq)s_get_ccblo(jb,cb)
        delta_C(-1) = delta_C(-1) - alphas*pref * Pij_r/sij * rho_ji*ccblo * (ljc-ljcr)
        delta_C( 0) = delta_C( 0) + alphas*pref * Pij_r/sij * rho_ji*ccblo * (ljc2-ljcr2)
        if(i.eq.isec) then
          delta_SC(-1) = delta_SC(-1) - alphas*pref * Ei_jr * (2d0*c_l(j)-ca)/c_l(j)*ccblo * (ljc-ljcr)
          delta_SC( 0) = delta_SC( 0) + alphas*pref * Ei_jr * (2d0*c_l(j)-ca)/c_l(j)*ccblo * (ljc2-ljcr2)
        endif
        inc = (delta_C-prev_C)*wc_nlo-(delta_SC-prev_SC)
        call nnlo_fill(fpl*inc(0),0d0,0d0,born_qcd_power+2,wgt,xpb,xsb,nexternal-1,underlying_leg_pdgs)
      enddo

      delta_C = delta_C * wc_nlo

      do k=1,nexternal
        if(.not.isNLOQCDparton(k))cycle
        if(k.eq.i.or.k.eq.j) cycle

c       mapping [ijrp]
        if(nexternal.eq.5)cycle ! no rprime for 2 jets
        call phase_space_CS_inv(i,j,rp,xp,xpb,nexternal,leg_PDGs,xjCS,mapped_labels(:,i,j))
        if(xjCS.eq.0d0) goto 999
        if(docut(xpb,nexternal-1,underlying_leg_pdgs,0)) cycle
        call invariants_from_p(xpb,nexternal-1,xsb,ierr)
        if(ierr.eq.1) goto 999
        call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
        alphas=alphas_current
        pref=8d0*pi*alphas

        delta_C(-1) = delta_C(-1) ! no rprime for 2 jets
        delta_C( 0) = delta_C( 0) ! no rprime for 2 jets
        if(i.eq.isec) then
          delta_SC(-1) = delta_SC(-1) ! no rprime for 2 jets
          delta_SC( 0) = delta_SC( 0) ! no rprime for 2 jets
        endif
      enddo

c     mapping [ijr] - mapping [irj]
      if(i.eq.isec) then
        call phase_space_CS_inv(i,j,r,xp,xpb,nexternal,leg_PDGs,xjCS,mapped_labels(:,i,j))
        if(xjCS.eq.0d0) goto 999
        if(docut(xpb,nexternal-1,underlying_leg_pdgs,0)) goto 21
        call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
        call getJhc(j, sjr, JhcJ)
        alphas=alphas_current
        pref=8d0*pi*alphas
        call %(proc_prefix_HC_RV_gq)s_me_accessor_hook(xpb,hel,alphas,ans)
        inc = (2d0*pi)*pref * Ei_jr * JhcJ * ans(0)
        delta_SC = delta_SC + inc
        call invariants_from_p(xpb,nexternal-1,xsb,ierr)
        if(ierr.eq.1) goto 999
        call nnlo_fill(-fpl*inc(0),-fpl*inc(-1),0d0,born_qcd_power+2,wgt,xpb,xsb,nexternal-1,underlying_leg_pdgs)

 21     call phase_space_CS_inv(i,r,j,xp,xpb,nexternal,leg_PDGs,xjCS,mapped_labels(:,i,j))
        if(xjCS.eq.0d0) goto 999
        if(docut(xpb,nexternal-1,underlying_leg_pdgs,0)) goto 22
        call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
        call getJhc(j, sjr, JhcJ)
        alphas=alphas_current
        pref=8d0*pi*alphas
        call %(proc_prefix_HC_RV_gq)s_me_accessor_hook(xpb,hel,alphas,ans)
        inc = -(2d0*pi)*pref * Ei_jr * JhcJ * ans(0)
        delta_SC = delta_SC + inc
        call invariants_from_p(xpb,nexternal-1,xsb,ierr)
        if(ierr.eq.1) goto 999
        call nnlo_fill(-fpl*inc(0),-fpl*inc(-1),0d0,born_qcd_power+2,wgt,xpb,xsb,nexternal-1,underlying_leg_pdgs)
      endif

 22   ret = (delta_C-delta_SC) / (2d0*pi)
      ret = ret * dble(%(proc_prefix_HC_RV_gq)s_den)/dble(%(proc_prefix_real)s_den)
      ret = ret * %(proc_prefix_real)s_fl_factor*xj*extra

c
c     sanity check
      if(abs(ret(0)).ge.huge(1d0).or.isnan(ret(0)))then
         write(77,*)'Exception caught in DELTA_HC_RV_gq',ret(0)
         goto 999
      endif
c
      return
 999  ierr=1
      return
      end


      SUBROUTINE getJhc(k, s, Jhc)
C     eq. (E.9) of 2212.11190v2
      implicit none
      include 'coupl.inc'
      include 'math.inc'
      include 'leg_PDGs.inc'
      integer k
      double precision s,lmu,Jhc(-2:0)
      double precision alphas,alpha_qcd
      mu_r   = muR_current
      alphas = alpha_qcd(asmz,nloop,mu_r)
      lmu    = log(s/mu_r**2)

      Jhc(-2) = 0d0

      if(leg_PDGs(k).eq.21) then
        Jhc(-1) = gamma_hc_g
        Jhc( 0) = phi_hc_g - gamma_hc_g*lmu
      elseif(leg_PDGs(k).ne.0 .and.abs(leg_PDGs(k)).le.6) then
        Jhc(-1) = gamma_hc_q
        Jhc( 0) = phi_hc_q - gamma_hc_q*lmu
      endif
      Jhc       = alphas/2d0/pi * Jhc
      return
      END
