
      double precision function M2_HC_gg(ia,ib,ir,xs,xp,xsb,xpb,wgt,xj,nit,extra,wgt_chan,ierr)
c     collinear limit C_(ia,ib) * Wcollinear - S_(ia)C_(ia,ib)
      use sectors2_module
      implicit none
      logical sig2_called
      common/c_sig2_called/sig2_called
      double precision fl_factor_npo
      external fl_factor_npo
      include 'nexternal.inc'
      include 'coupl.inc'
      include 'math.inc'
      include 'damping_factors.inc'
      include 'nsqso_born.inc'
      include 'leg_PDGs.inc'
      include 'input.inc'
      include 'run.inc'
      include 'qcd_power.inc'
      integer ia,ib,ir,ierr,nit,parent_leg
      double precision pref,M2_C_gg,M2_SC_gg,wgt,wgts(sv_maxwgt),wgtpl,wgt_chan,xj,extra
      double precision xs(nexternal,nexternal),xsb(nexternal-1,nexternal-1)
      double precision BLO,KKBLO
      double precision xp(0:3,nexternal),xpb(0:3,nexternal-1),kt(0:3)
      double precision sab,sar,sbr,x,y,xinit,damp
      double precision wa,wb,wr
      double precision ans(0:nsqso_born)
      integer, parameter :: hel = - 1
      double precision alphas,alpha_qcd
      double precision lumi_npo
      external lumi_npo
      double precision %(proc_prefix_HC_gg)s_GET_KKBLO
c     set logical doplot
      logical doplot
      common/cdoplot/doplot
      double precision sCM
      common/cscm/sCM
      logical docut
c     channel decomposition: chan_nocut = .true. while the pieces are
c     evaluated for the channel fractions, without the cuts on the
c     mapped Born (local_counter_chan)
      logical chan_nocut
      common/c_chan_nocut/chan_nocut
      integer %(proc_prefix_real)s_fl_factor
      common/%(proc_prefix_real)s_flavour_factor/%(proc_prefix_real)s_fl_factor
      integer %(proc_prefix_real)s_den
      common/%(proc_prefix_real)s_iden/%(proc_prefix_real)s_den
      integer %(proc_prefix_HC_gg)s_den
      common/%(proc_prefix_HC_gg)s_iden/%(proc_prefix_HC_gg)s_den
      integer isec,jsec,ksec,lsec,iref
      common/csecindices/isec,jsec,ksec,lsec,iref
      integer underlying_leg_pdgs(nexternal-1)
      common/c_U_PDGs/UNDERLYING_LEG_PDGS
      integer mapped_labels(nexternal)
      common/c_mapped_labels/mapped_labels
      double precision pmass(nexternal)
      include 'pmass.inc'
c
c     initialise
      M2_C_gg=0d0
      M2_SC_gg=0d0
      M2_HC_gg=0d0
      ierr=0
      damp=0d0
c
c     checks
      if(leg_pdgs(ia).ne.21.or.leg_pdgs(ib).ne.21.or.underlying_leg_pdgs(mapped_labels(ib)).ne.21)then
         write(*,*)'Wrong pdgs in M2_HC_gg',leg_pdgs(ia),leg_pdgs(ib),mapped_labels(ib)
         stop
      endif
      if(.not.(ia.eq.isec.and.ib.eq.jsec.and.ir.eq.iref))then
         write(*,*)'Wrong indices in M2_HC_gg',ia,ib,ir,isec,jsec,iref
         stop
      endif
c
c     possible cuts
      if(.not.chan_nocut.and.docut(xpb,nexternal-1,underlying_leg_pdgs,0))return
c
c     overall kernel prefix
c     renormalisation scale for the mapped n-body kinematics
      call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
      alphas=alphas_current
      pref=8d0*pi*alphas
c
c     invariant quantities
      sab=xs(ia,ib)
      sar=xs(ia,ir)
      sbr=xs(ib,ir)
      x=sar/(sar+sbr)
      y=sab/(sab+sar+sbr)
      xinit = 1d0 - sab/(sar+sbr)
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
         write(77,*)'Inaccuracy 1 in M2_HC_gg',sab,sar+sbr,x
         goto 999
      endif
c
c     call Born
      call %(proc_prefix_HC_gg)s_ME_ACCESSOR_HOOK(xpb,hel,alphas,ANS)
      BLO = ANS(0)
c
      parent_leg = mapped_labels(ib)
## if (pyamplicol) {
      KKBLO = %(proc_prefix_HC_gg)s_GET_KKBLO(xpb,alphas,parent_leg,kt)
## } else {
      KKBLO = %(proc_prefix_HC_gg)s_GET_KKBLO(parent_leg,xpb,kt)
## }
c     TODO: improve ktmuktnuBmunu / kt^2
      M2_C_gg  = CA*2d0*(2d0/sab*KKBLO+x/(1d0-x)*BLO+(1d0-x)/x*BLO)
      M2_SC_gg = CA*2d0*((1d0-x)/x*(1d0-x)**alpha)*BLO
c     compute collinear limit of sector function
c     the sector-function normalisations of this phase-space point
c     (get_sig2): computed in the real-emission integrand only if
c     the real passes the cuts, so here when it does not
      if(.not.sig2_called)then
         call get_sig2(xs,nexternal)
         sig2_called=.true.
      endif
      call get_wc_nlo(isec,jsec,iref)
      M2_C_gg  = M2_C_gg*wc_nlo
c     damping with a massive recoiler is not available (the integrated
c     massive-recoiler counterterm is computed without damping)
      if(beta_FF.ne.0d0.and.pmass(ir).ne.0d0)then
         write(*,*)'M2_HC_gg: damping (beta_FF) not available with a'
         write(*,*)'massive recoiler: set beta_FF=0'
         stop
      endif
c     account for different damping factors according to recoiler position (ir)
      if(ir.gt.2)then
         damp=(1d0-y)**beta_FF
      else
         damp=xinit**beta_FI
      endif
      M2_HC_gg = M2_C_gg-M2_SC_gg
c     include prefactors
      M2_HC_gg = M2_HC_gg *dble(%(proc_prefix_HC_gg)s_den)/dble(%(proc_prefix_real)s_den)*fl_factor_npo(%(proc_prefix_real)s_fl_factor)*damp*pref/sab*xj*extra
c
c     parton luminosity (hadron beams), at the scale of the mapped
c     kinematics
      M2_HC_gg = M2_HC_gg*lumi_npo(xpb,nexternal-1,underlying_leg_pdgs)
c
c     plot
      wgtpl=-M2_HC_gg*wgt*wgt_chan
c     if(doplot)call histo_fill(xpb,xsb,nexternal-1,underlying_leg_pdgs,wgtpl)
      call sv_wgts(wgtpl,0d0,born_qcd_power+1,wgts)
c     renormalisation-scale variations: contribution to the integrand
c     (-K), ~ alpha_s^(b+1) at the scale of the mapped kinematics
      call sv_add(-M2_HC_gg*wgt_chan,0d0,born_qcd_power+1)
      if(doplot.and.wgtpl.ne.0d0)call analysis_fill(xpb,xsb,nexternal-1,underlying_leg_pdgs,wgts)
c
c     sanity check
      if(abs(M2_HC_gg).ge.huge(1d0).or.isnan(M2_HC_gg))then
         write(77,*)'Exception caught in M2_HC_gg',M2_HC_gg
         goto 999
      endif
c
      return
 999  ierr=1
      return
      end
