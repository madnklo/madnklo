

      SUBROUTINE SUB_M2_S_RV_g(i,xs,xp,wgt,xj,xjB,nit,extra,wgt_chan,ierr,ret)
c     single-soft limit S_(i) * Wsoft for RV
c     it returns 0 if i is not a gluon
      use sectors2_module
      implicit none
      include 'nexternal.inc'
      INCLUDE 'coupl.inc'
      include 'math.inc'
      include 'colored_partons.inc'
      include 'leg_PDGs.inc'
      include 'nsqso_born.inc'
      include 'qcd_power.inc'
      include 'V_nsquaredSO.inc'
      include 'input.inc'
      include 'run.inc'
      include 'rv_mapped_labels_common.inc'
      double precision ret(-2:0)
      integer i,l,m,q,lb,mb,qb,ierr,nit
      double precision pref,M2tmp(-2:0),wgt,wgt_chan,xj,xjB,xjCS,fpl,dv
      double precision xs(nexternal,nexternal),xsb(nexternal-1,nexternal-1)
      double precision BLO,ccBLO,triBLO,VNLO(-2:0),ccVNLO(-2:0),extra
      double precision xp(0:3,nexternal),xpb(0:3,nexternal-1)
      double precision sil,sim,slm,ml2,mm2,siq,smq
      double precision eik0,eik1(-2:0),eik2(-2:0)
      double precision res_delta(-2:0)
c     set logical doplot
      logical doplot
      common/cdoplot/doplot
      double precision sCM
      common/cscm/sCM
      logical docut
      integer %(proc_prefix_real)s_fl_factor
      common/%(proc_prefix_real)s_flavour_factor/%(proc_prefix_real)s_fl_factor
c     external
      integer get_color_dipole_index
      external get_color_dipole_index
      double precision alphas,ans(0:nsqso_born)
      double precision alpha_qcd
      integer, parameter :: HEL = - 1
      double precision  %(proc_prefix_S_RV_g)s_GET_CCBLO
      double precision  %(proc_prefix_S_RV_g)s_GET_TRIBLO
      integer %(proc_prefix_real)s_den
      common/%(proc_prefix_real)s_iden/%(proc_prefix_real)s_den
      integer %(proc_prefix_S_RV_g)s_den
      common/%(proc_prefix_S_RV_g)s_iden/%(proc_prefix_S_RV_g)s_den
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
      M2tmp=0d0
      ierr=0
c
c     checks
      if(leg_pdgs(i).ne.21)then
         write(*,*)'Wrong pdgs in M2_S_RV_g',leg_pdgs(i)
         stop
      endif
      if(.not.(i.eq.isec))then
         write(*,*)'Wrong indices in M2_S_RV_g',i,isec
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
c     call W soft
      call get_ws_nlo(isec,jsec)
c
c     overall kernel prefix
c     renormalisation scale and prefactor: set right before each matrix
c     element below, on the remapped kinematics passed to it
c
c     fill mapped labels with mapping (iml)
      do m=1,nexternal
        if(.not.isnloqcdparton(m)) cycle
        if(m.eq.i) cycle
        call fill_mapped_labels(i,m,leg_pdgs,underlying_leg_pdgs)
      enddo
c
c     eikonal double sum
      do m=1,nexternal
         if(.not.isNLOQCDparton(m))cycle
         if(m.eq.i)cycle
         do l=1,nexternal
            if(.not.isNLOQCDparton(l))cycle
            if(l.eq.i)cycle
            if(l.eq.m)cycle
c
c     phase-space mapping according to l and m, at fixed radiation
c     phase-space point: the singular kernel is in the same point
c     as the single-real, ensuring numerical stability, while the
c     underlying Born configuration is remapped
            call phase_space_CS_inv(i,m,l,xp,xpb,nexternal,leg_PDGs,xjCS,mapped_labels(:,i,m))
            if(xjCS.eq.0d0)goto 999
            call invariants_from_p(xpb,nexternal-1,xsb,ierr)
            if(ierr.eq.1)goto 999
c
c     possible cuts
            if(docut(xpb,nexternal-1,underlying_leg_pdgs,0))cycle
c
c     invariant quantities
            sil=xs(i,l)
            sim=xs(i,m)
            slm=xs(l,m)
            ml2=pmass(l)**2
            mm2=pmass(m)**2
c
c     safety check
            if(sil*sim.le.0d0)then
               write(77,*)'Inaccuracy 1 in M2_S_RV_g',sil,sim
               goto 999
            endif
c
c     call colour-connected Born and Virtual
            lb=mapped_labels(l,i,m)
            mb=mapped_labels(m,i,m)
c     renormalisation scale for the remapped kinematics xpb
            call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
            alphas=alphas_current
            pref=-8d0*pi*alphas
            call %(proc_prefix_S_RV_g)s_ME_ACCESSOR_HOOK(xpb,hel,alphas,ANS)
            ccBLO = %(proc_prefix_S_RV_g)s_GET_CCBLO(mb,lb)
c     renormalisation scale for the remapped kinematics xpb
            call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
            alphas=alphas_current
            pref=-8d0*pi*alphas
            call %(V_long_proc_prefix)ssloopmatrix_thres(xpb,v_matelem,-1.0d0,v_prec_found,v_returncode)
            VNLO(-2:0) = [(V_MATELEM(i,0), i=3,1,-1)]
            call %(V_long_proc_prefix)sget_ccvnlo(mb,lb,ccvnlo)
c
c     eikonals
            EIK0     =  SLM/(SIL*SIM) - ML2/SIL**2 - MM2/SIM**2
            EIK1(-2) =  CA*EIK0
            EIK1(-1) = -CA*EIK0*log(sil*sim/slm/muR_current**2)
            EIK1( 0) =  CA*EIK0/2d0*(log(sil*sim/slm/muR_current**2)**2-5d0*zeta2)
c     EIK1 (B.5) is calculated in a different convention than MadLoop
c     Torino to ML conversion factor (gamma[1-eps] -> exp[eps eulergamma])
            EIK1( 0) =  EIK1( 0)+CA*EIK0*zeta2/2d0

            M2TMP(-2:0) = CCVNLO(-2:0)*EIK0
            M2TMP(-2:0) = M2TMP(-2:0) - alphas/2d0/pi*CCBLO*EIK1(-2:0)
            M2TMP(-1)   = M2TMP(-1) - alphas*beta0/4d0/pi*CCBLO*EIK0

            do q=1,nexternal
               if(.not.isNLOQCDparton(q))cycle
               if(q.eq.i.or.q.eq.l.or.q.eq.m)cycle
c
c     invariant quantities
               siq=xs(i,q)
               smq=xs(m,q)
c
c     call triple-colour-connected Born
               qb=mapped_labels(q,i,m)
c               call %(proc_prefix_S_RV_g)s_ME_ACCESSOR_HOOK(xpb,hel,alphas,ANS)
               TRIBLO = 0d0 !%(proc_prefix_S_RV_g)s_GET_TRIBLO(lb,mb,qb)
c
c     eikonals
               EIK2(-2) = 0d0
               EIK2(-1) = EIK0
               EIK2( 0) = -EIK0*log(sim*siq/smq/muR_current**2)

               M2TMP(-2:0) = M2TMP(-2:0) + alphas*TRIBLO*EIK2(-2:0)
            enddo
c
            M2tmp(-2:0)=M2tmp(-2:0)*xj
            ret(-2:0)=ret(-2:0)+pref*M2tmp(-2:0)*WS_NLO*extra
c
c     scale variations and histograms, at the kinematics of the mapping
c     (iml): the coupling renormalisation multiplies ccBLO*EIK0
            fpl=-pref*WS_NLO*extra*wgt_chan
            fpl=fpl*dble(%(proc_prefix_S_RV_g)s_den)/dble(%(proc_prefix_real)s_den)*%(proc_prefix_real)s_fl_factor
            dv=M2tmp(-1)+(born_qcd_power+1)*beta0/2d0*alphas/2d0/pi*CCBLO*EIK0*xj
            call nnlo_fill(fpl*M2tmp(0),fpl*dv,fpl*M2tmp(-2)/2d0,born_qcd_power+2,wgt,xpb,xsb,nexternal-1,underlying_leg_pdgs)
c
         enddo
      enddo
c
c     apply flavour factor
      ret(-2:0) = ret(-2:0)*dble(%(proc_prefix_S_RV_g)s_den)/dble(%(proc_prefix_real)s_den)*%(proc_prefix_real)s_fl_factor
c
c     sanity check
      if(abs(ret(0)).ge.huge(1d0).or.isnan(ret(0)))then
         write(77,*)'Exception caught in finite part of M2_S_RV_g',ret(0)
         goto 999
      endif
c
c     add delta_s_rv_g (all prefactors included)
      call DELTA_S_RV_g(i,xs,xp,wgt,xj,xjB,nit,extra,wgt_chan,ierr,res_delta)
      ret = ret + res_delta
c
      return
 999  ierr=1
      return
      end


      subroutine DELTA_S_RV_g(i,xs,xp,wgt,xj,xjB,nit,extra,wgt_chan,ierr,res_delta)
c     Delta single-soft limit S_(i) * Wsoft for RV
c     it returns 0 if i is not a gluon
      use sectors2_module
      implicit none
      include 'nexternal.inc'
      include 'coupl.inc'
      include 'math.inc'
      include 'colored_partons.inc'
      include 'leg_PDGs.inc'
      include 'nsqso_born.inc'
      include 'qcd_power.inc'
      include 'input.inc'
      include 'run.inc'
      include 'rv_mapped_labels_common.inc'
      double precision res_delta(-2:0),delta_s(-2:0)
      integer i,l,lb,m,mb,t,tb,p,pb,q,qb,k,kb,rb,ierr,nit
      double precision pref,wgt,wgtpl,wgt_chan,xj,xjB,xjCS,extra
      double precision xp(0:3,nexternal),xpb(0:3,nexternal-1)
      double precision xs(nexternal,nexternal),xsb(nexternal-1,nexternal-1)
      double precision sil,sim,slm,spm,sbpm,spq,sbpq,stm,sbtm,sik,sir,skr
      double precision eik_lm,eik_kr,lpq,lpq2,ltm,ltm2
      double precision ccblo,quadblo
c     set logical doplot
      logical doplot
      common/cdoplot/doplot
      double precision sCM
      common/cscm/sCM
      logical docut
      integer %(proc_prefix_real)s_fl_factor
      common/%(proc_prefix_real)s_flavour_factor/%(proc_prefix_real)s_fl_factor
c     external
      integer get_color_dipole_index
      external get_color_dipole_index
      double precision alphas,ans(0:NSQSO_BORN)
      double precision alpha_qcd
      integer, parameter :: HEL = - 1
      double precision c_l,gamma_hc_l
      double precision  %(proc_prefix_S_RV_g)s_get_ccblo
      double precision  %(proc_prefix_S_RV_g)s_get_quadblo
      integer %(proc_prefix_real)s_den
      common/%(proc_prefix_real)s_iden/%(proc_prefix_real)s_den
      integer %(proc_prefix_S_RV_g)s_den
      common/%(proc_prefix_S_RV_g)s_iden/%(proc_prefix_S_RV_g)s_den
      integer isec,jsec,ksec,lsec,iref
      common/csecindices/isec,jsec,ksec,lsec,iref
      integer underlying_leg_pdgs(nexternal-1)
      common/c_U_PDGs/underlying_leg_pdgs
      double precision pmass(nexternal)
      include 'pmass.inc'
c
c     initialise
      res_delta = 0d0
      delta_s=0d0
      ierr=0
c
      do l=1,nexternal
        if(.not.isnloqcdparton(l)) cycle
        if(l.eq.i) cycle
        call fill_mapped_labels(i,l,leg_pdgs,underlying_leg_pdgs)
      enddo
c
      do l=1,nexternal
        if(.not.isNLOQCDparton(l))cycle
        if(l.eq.i)cycle
        do m=1,nexternal
          if(.not.isNLOQCDparton(m))cycle
          if(m.eq.i)cycle
          if(m.eq.l)cycle
          lb=mapped_labels(l,i,l)
          mb=mapped_labels(m,i,l)
          if(abs(leg_pdgs(l)).le.6) then
            gamma_hc_l = gamma_hc_q
            C_l = CF
          elseif(leg_pdgs(l).eq.21) then
            gamma_hc_l = gamma_hc_g
            C_l = CA
          endif
c
          sil=xs(i,l)
          sim=xs(i,m)
          slm=xs(l,m)
          if(sil*sim.le.0d0)then
            write(77,*)'Inaccuracy 1 in M2_S_RV_g',sil,sim
            goto 999
          endif
          eik_lm = slm/sil/sim
c
c         mapping [ilm]
          call phase_space_CS_inv(i,l,m,xp,xpb,nexternal,leg_PDGs,xjCS,mapped_labels(:,i,l))
          if(xjCS.eq.0d0)goto 999
          if(docut(xpb,nexternal-1,underlying_leg_pdgs,0)) goto 11
          call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
          alphas=alphas_current
          pref=-8d0*pi*alphas * alphas/2d0/pi
          call invariants_from_p(xpb,nexternal-1,xsb,ierr)
          if(ierr.eq.1)goto 999
          call %(proc_prefix_S_RV_g)s_me_accessor_hook(xpb,hel,alphas,ans)
          ccblo =%(proc_prefix_S_RV_g)s_get_ccblo(lb,mb)
          delta_s(-2) = delta_s(-2) + pref*eik_lm*2d0*C_l*ccblo
          delta_s(-1) = delta_s(-1) + pref*eik_lm*(4d0*C_l+gamma_hc_l)*ccblo
c
          do t=1,nexternal
            if(.not.(isNLOQCDparton(t))) cycle
            if(t.eq.i.or.t.eq.m) cycle
            tb = mapped_labels(t,i,l)
            stm = xs(t,m)
            sbtm = xsb(tb,mb)
            ltm = dlog(stm/sbtm)
            ltm2 = dlog(stm/sbtm)**2/2d0
            call %(proc_prefix_S_RV_g)s_me_accessor_hook(xpb,hel,alphas,ans)
            if(size(leg_pdgs).le.5) then
              quadblo = 2d0 * Cf**2 * ans(0)
            else
              write(77,*)'ee -> >2j is not implemented yet'
              goto 999
              !quadblo = %(proc_prefix_S_RV_g)s_get_quadblo(tb,mb,lb,mb)
            endif
            delta_s(-1) = delta_s(-1) - pref*eik_lm*ltm*quadblo
            delta_s(0)  = delta_s(0) + pref*eik_lm*ltm2*quadblo
c           scale variations (no logs of muR: these terms have no
c           (mu^2)^eps) and histograms, at the kinematics of the mapping
c           [ilm]
            wgtpl = -pref*eik_lm*ltm2*quadblo*ws_nlo*xj*extra*%(proc_prefix_real)s_fl_factor*wgt_chan
            call nnlo_fill(wgtpl,0d0,0d0,born_qcd_power+2,wgt,xpb,xsb,nexternal-1,underlying_leg_pdgs)
          enddo
c
          do p=1,nexternal
            if(.not.isNLOQCDparton(p))cycle
            if(p.eq.i.or.p.eq.l) cycle
            do q=1,nexternal
              if(.not.isNLOQCDparton(q))cycle
              if(q.eq.i.or.q.eq.l.or.q.eq.p) cycle
              pb = mapped_labels(p,i,l)
              qb = mapped_labels(q,i,l)
              spm = xs(p,m)
              spq = xs(p,q)
              sbpm = xsb(pb,mb)
              sbpq = xsb(pb,qb)
              lpq = dlog(spq/sbpq)
              lpq2 = dlog(spq/sbpq)**2/2d0
              call %(proc_prefix_S_RV_g)s_me_accessor_hook(xpb,hel,alphas,ans)
              if(size(leg_pdgs).le.5) then
                write(77,*)'ee -> >2j is not implemented yet'
                goto 999
                !quadblo = %(proc_prefix_S_RV_g)s_get_quadblo(pb,qb,lb,mb)
              endif
              quadblo = 0d0
              delta_s(-1) = delta_s(-1) - pref*eik_lm*lpq*quadblo/2d0
              delta_s(0)  = delta_s(0) + pref*eik_lm*lpq2*quadblo/2d0
c             scale variations and histograms, as above
              wgtpl = -pref*eik_lm*lpq2*quadblo/2d0*ws_nlo*xj*extra*%(proc_prefix_real)s_fl_factor*wgt_chan
              if(wgtpl.ne.0d0)call nnlo_fill(wgtpl,0d0,0d0,born_qcd_power+2,wgt,xpb,xsb,nexternal-1,underlying_leg_pdgs)
            enddo
          enddo
c
c         mapping [iml]
 11       call phase_space_CS_inv(i,m,l,xp,xpb,nexternal,leg_PDGs,xjCS,mapped_labels(:,i,m))
          if(xjCS.eq.0d0)goto 999
          if(docut(xpb,nexternal-1,underlying_leg_pdgs,0))cycle
          call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
          alphas=alphas_current
          pref=-8d0*pi*alphas * alphas/2d0/pi
          call invariants_from_p(xpb,nexternal-1,xsb,ierr)
          if(ierr.eq.1)goto 999
          call %(proc_prefix_S_RV_g)s_me_accessor_hook(xpb,hel,alphas,ans)
          lb=mapped_labels(l,i,m)
          mb=mapped_labels(m,i,m)
          ccblo = %(proc_prefix_S_RV_g)s_get_ccblo(lb,mb)
          delta_s(-2) = delta_s(-2) - pref*eik_lm*2d0*C_l*ccblo
          delta_s(-1) = delta_s(-1) - pref*eik_lm*(4d0*C_l+gamma_hc_l)*ccblo
        enddo

        do k=1,nexternal
          if(.not.isNLOQCDparton(k))cycle
          if(k.eq.i.or.k.eq.l.or.k.eq.iref) cycle
          kb=mapped_labels(k,i,iref)
          rb=mapped_labels(iref,i,iref)
          sik=xs(i,k)
          sir=xs(i,iref)
          skr=xs(k,iref)
          if(sik*sir.le.0d0)then
            write(77,*)'Inaccuracy 2 in M2_S_RV_g',sik,sir
            goto 999
          endif
          eik_kr = skr/(sik*sir)

          if(size(leg_pdgs).le.5)goto 777
c         TODO: 3rd line of (5.19) absent for ee->2j
c         mapping [irk]
          call phase_space_CS_inv(i,iref,k,xp,xpb,nexternal,leg_PDGs,xjCS,mapped_labels(:,i,iref))
          if(xjCS.eq.0d0)goto 999
          if(docut(xpb,nexternal-1,underlying_leg_pdgs,0)) goto 12
          call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
          alphas=alphas_current
          pref=-8d0*pi*alphas * alphas/2d0/pi
          call invariants_from_p(xpb,nexternal-1,xsb,ierr)
          if(ierr.eq.1)goto 999
          call %(proc_prefix_S_RV_g)s_me_accessor_hook(xpb,hel,alphas,ans)
          ccblo = %(proc_prefix_S_RV_g)s_get_ccblo(kb,rb)
          delta_s(-1) = delta_s(-1) + pref*eik_kr*gamma_hc_l*ccblo

c         mapping [ikr]
 12       call phase_space_CS_inv(i,k,iref,xp,xpb,nexternal,leg_PDGs,xjCS,mapped_labels(:,i,k))
          if(xjCS.eq.0d0)goto 999
c         a cut drops this term (it used to jump back to label 12: endless loop)
          if(docut(xpb,nexternal-1,underlying_leg_pdgs,0)) goto 777
          call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
          alphas=alphas_current
          pref=-8d0*pi*alphas * alphas/2d0/pi
          call invariants_from_p(xpb,nexternal-1,xsb,ierr)
          if(ierr.eq.1)goto 999
          call %(proc_prefix_S_RV_g)s_ME_ACCESSOR_HOOK(xpb,hel,alphas,ans)
          ccblo = %(proc_prefix_S_RV_g)s_get_ccblo(kb,rb)
          delta_s(-1) = delta_s(-1) - pref*eik_kr*gamma_hc_l*ccblo

 777      continue

        enddo
      enddo

      res_delta = delta_s * ws_nlo
      res_delta = res_delta * xj*extra* %(proc_prefix_real)s_fl_factor
c
c     sanity check
      if(abs(res_delta(0)).ge.huge(1d0).or.isnan(res_delta(0)))then
         write(77,*)'Exception caught in finite part of delta_S_RV_g',res_delta(0)
         goto 999
      endif
c
      return
 999  ierr=1
      return
      end
