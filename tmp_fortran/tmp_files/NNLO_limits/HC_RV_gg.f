

      SUBROUTINE SUB_M2_HC_RV_gg(ia,ib,ir,xs,xp,xsb,xpb,wgt,xj,nit,extra,wgt_chan,ierr,ret)
c     collinear limit C_(ia,ib) * Wcollinear for RV
c     this is meant to represent the full collinear
c     for sector (ia,ib)
      use sectors2_module
      implicit none
      include 'nexternal.inc'
      INCLUDE 'coupl.inc'
      include 'math.inc'
      include 'damping_factors.inc'
      include 'nsqso_born.inc'
      include 'qcd_power.inc'
      double precision tree
      include 'leg_PDGs.inc'
      INCLUDE 'input.inc'
      INCLUDE 'run.inc'
      double precision ret(-2:0)
      double precision M2_C_gg(-2:0),M2_C_gg_0,M2_SC_gg(-2:0)
      integer ia,ib,ir,ierr,nit,parent_leg
      double precision pref,wgt,wgts(1),wgtpl,wgt_chan,xj,extra
      double precision xs(nexternal,nexternal),xsb(nexternal-1,nexternal-1)
      double precision BLO,KKBLO,VLO(-2:0),KKVLO(-2:0),EIK0,EIK1(-2:0)
      double precision xp(0:3,nexternal),xpb(0:3,nexternal-1),kt(0:3)
      double precision sab,sar,sbr,x,y,xinit,logab,damp
      double precision wa,wb,wr,mb2,mr2
      double precision ANS(0:NSQSO_BORN)
      integer, parameter :: hel = - 1
      double precision alphas,alpha_qcd
      double precision %(proc_prefix_HC_RV_gg)s_GET_KKBLO
      double precision %(proc_prefix_HC_RV_gg)s_GET_KKVLO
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
      integer %(proc_prefix_HC_RV_gg)s_den
      common/%(proc_prefix_HC_RV_gg)s_iden/%(proc_prefix_HC_RV_gg)s_den
      integer isec,jsec,ksec,lsec,iref
      common/csecindices/isec,jsec,ksec,lsec,iref
      integer underlying_leg_pdgs(nexternal-1)
      common/c_U_PDGs/UNDERLYING_LEG_PDGS
      integer mapped_labels(nexternal)
      common/c_mapped_labels/mapped_labels
c
c     initialise
      ret=0d0
      M2_C_gg_0=0d0
      M2_C_gg=0d0
      M2_SC_gg=0d0
      ierr=0
      damp=0d0
c
c     checks
      if(leg_pdgs(ia).ne.21.or.leg_pdgs(ib).ne.21.or.underlying_leg_pdgs(mapped_labels(ib)).ne.21)then
         write(*,*)'Wrong pdgs in M2_HC_RV_gg',leg_pdgs(ia),leg_pdgs(ib),mapped_labels(ib)
         stop
      endif
      if(.not.(ia.eq.isec.and.ib.eq.jsec.and.ir.eq.iref))then
         write(*,*)'Wrong indices in M2_HC_RV_gg',ia,ib,ir,isec,jsec,iref
         stop
      endif
c
c     possible cuts
      if(docut(xpb,nexternal-1,underlying_leg_pdgs,0))return
dc
c     overall kernel prefix
c     renormalisation scale for the (mapped) kinematics of the matrix element
      call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
      alphas=alphas_current
      pref=8d0*pi*alphas
c
c     invariant quantities
      sab=xs(ia,ib)
      sar=xs(ia,ir)
      sbr=xs(ib,ir)
      mb2=pmass(ib)**2
      mr2=pmass(ir)**2
      x=sar/(sar+sbr)
      y=sab/(sab+sar+sbr)
      xinit = 1d0 - sab/(sar+sbr)
      logab=log(sab/muR_current**2)
c
      EIK0     =  SBR/(SAB*SAR) - MB2/SAB**2 - MR2/SAR**2
      EIK1(-2) =  CA*EIK0
      EIK1(-1) = -CA*EIK0*log(sab*sar/sbr/muR_current**2)
      EIK1( 0) =  CA*EIK0/2d0*(log(sab*sar/sbr/muR_current**2)**2-5d0*zeta2)
c
c     coefficients of kt
c     kt = wa pa + wb pb + wr pr
      wa= 1d0 - x
      wb= - x
      wr= - (1d0-2d0*x)*sab/(sar+sbr)
      kt(:) = wa*xp(:,ia) + wb*xp(:,ib) + wr*xp(:,ir)
c
c     safety check
      if(sab.le.0d0.or.sar+sbr.le.0d0.or.x.le.0d0.or.x.ge.1d0)then
         write(77,*)'Inaccuracy 1 in M2_HC_RV_gg',sab,sar+sbr,x
         goto 999
      endif
c
      parent_leg = mapped_labels(ib)
c     TODO: improve ktmuktnuBmunu / kt^2
c     call Born and spin-correlated Born
c      call %(proc_prefix_HC_RV_gg)s_ME_ACCESSOR_HOOK(xpb,hel,alphas,ANS)
      BLO = 0d0 !ANS(0)
      KKBLO = 0d0 !%(proc_prefix_HC_RV_gg)s_GET_KKBLO(parent_leg,xpb,kt)
c     call Virtual and spin-correlated Virtual
c      call %(proc_prefix_HC_RV_gg)s_ME_ACCESSOR_HOOK(xpb,hel,alphas,ANS)
      VLO = 0d0 !ANS(0)
      KKVLO = 0d0 !%(proc_prefix_HC_RV_gg)s_GET_KKVLO(parent_leg,xpb,kt)
c
      M2_C_GG_0 = CA*2d0*(2d0/sab*KKBLO+x/(1d0-x)*(1d0+1d0-x**alpha)*BLO+(1d0-x)/x*(1d0+1d0-(1d0-x)**alpha)*BLO)
      M2_C_GG(-2:0) = M2_C_GG(-2:0) + CA*2d0*(2d0/sab*KKVLO+x/(1d0-x)*(1d0+1d0-x**alpha)*VLO+(1d0-x)/x*(1d0+1d0-(1d0-x)**alpha)*VLO)
      M2_C_GG(-2) = M2_C_GG(-2) + alphas/2d0/pi*M2_C_GG_0*(-CA)
      M2_C_GG(-1) = M2_C_GG(-1) + alphas/2d0/pi*M2_C_GG_0*(CA*(logab+log(x*(1d0-x)))-beta0/2d0)
      M2_C_GG( 0) = M2_C_GG( 0) + alphas/2d0/pi*(M2_C_GG_0*CA*((7d0*zeta2-logab**2)/2d0-logab*log(x*(1d0-x))+ddilog(-(1d0-x)/x)+ddilog(-x/(1d0-x)))+1d0/sab*KKBLO*CA*(3d0*CA-beta0))
c
      M2_SC_gg(-2:0) = M2_SC_gg(-2:0)+2d0*CA*(EIK0*VLO(-2:0)-alphas/2d0/pi*EIK1(-2:0)*BLO)
      M2_SC_gg(-1)   = M2_SC_gg(-1)-2d0*CA*alphas/2d0/pi*beta0/2d0*EIK0*BLO
c
c     compute collinear limit of sector function
      call get_wc_nlo(isec,jsec,iref)
      M2_C_gg  = M2_C_gg*wc_nlo
c     account for different damping factors according to recoiler position (ir)
      if(ir.ge.2)then
         damp=(1d0-y)**beta_FF
      else
         damp=xinit**beta_FI
      endif
      ret = M2_C_gg-M2_SC_gg
c     include prefactors
      ret = ret *dble(%(proc_prefix_HC_RV_gg)s_den)/dble(%(proc_prefix_real)s_den)*%(proc_prefix_real)s_fl_factor*damp*pref/sab*xj*extra
c
c     scale variations and histograms (tree: multiplied by the coupling
c     renormalisation)
      tree = M2_C_gg_0*wc_nlo-2d0*CA*EIK0*BLO
      tree = tree*dble(%(proc_prefix_HC_RV_gg)s_den)/dble(%(proc_prefix_real)s_den)*%(proc_prefix_real)s_fl_factor*damp*pref/sab*xj*extra
      tree = tree*(born_qcd_power+1)*beta0/2d0*alphas/2d0/pi
      call nnlo_fill(-ret(0)*wgt_chan,-(ret(-1)+tree)*wgt_chan,-ret(-2)/2d0*wgt_chan,born_qcd_power+2,wgt,xpb,xsb,nexternal-1,underlying_leg_pdgs)
c
c     sanity check
      if(abs(ret(0)).ge.huge(1d0).or.isnan(ret(0)))then
         write(77,*)'Exception caught in M2_HC_RV_gg',ret(0)
         goto 999
      endif
c
      return
 999  ierr=1
      return
      end
