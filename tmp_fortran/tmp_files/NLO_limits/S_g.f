
      double precision function M2_S_g(i,xs,xp,wgt,xj,xjB,nit,extra,wgt_chan,ierr)
c     single-soft limit S_(i) * Wsoft
c     it returns 0 if i is not a gluon
      use sectors2_module
      implicit none
      double precision fl_factor_npo
      external fl_factor_npo
      include 'nexternal.inc'
      include 'coupl.inc'
      include 'math.inc'
      include 'damping_factors.inc'
      include 'colored_partons.inc'
      include 'leg_PDGs.inc'
      include 'nsqso_born.inc'
      include 'input.inc'
      include 'run.inc'
      include 'qcd_power.inc'
      integer i,l,m,lb,mb,ierr,nit,ke,kr,imap,nmap
      double precision pref,M2tmp,wgt,wgts(sv_maxwgt),wgtpl,wgt_chan,xj,xjB,xjCS
      double precision svpc
      double precision xs(nexternal,nexternal),xsb(nexternal-1,nexternal-1)
      double precision BLO,ccBLO,extra
      double precision xp(0:3,nexternal),xpb(0:3,nexternal-1)
      double precision sil,sim,slm,ml2,mm2,y,z,x,damp,wmap,lum
      double precision lumi_npo
      external lumi_npo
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
c     external
      integer get_color_dipole_index
      external get_color_dipole_index
      double precision alphas,ans(0:NSQSO_BORN)
      double precision alpha_qcd
      integer, parameter :: HEL = - 1
      double precision  %(proc_prefix_S_g)s_GET_CCBLO
      integer %(proc_prefix_real)s_den
      common/%(proc_prefix_real)s_iden/%(proc_prefix_real)s_den
      integer %(proc_prefix_S_g)s_den
      common/%(proc_prefix_S_g)s_iden/%(proc_prefix_S_g)s_den
      integer isec,jsec,ksec,lsec,iref
      common/csecindices/isec,jsec,ksec,lsec,iref
      integer underlying_leg_pdgs(nexternal-1)
      common/c_U_PDGs/UNDERLYING_LEG_PDGS
      integer mapped_labels(nexternal)
      common/c_mapped_labels/mapped_labels
      logical sig2_called
      common/c_sig2_called/sig2_called
c     channel decomposition (run_card channel_decomposition): when
c     ldip is nonzero, only the dipole (l,m) = (ldip,mdip) is
c     evaluated; when kedip is nonzero too, only its mapping with
c     emitter kedip (for the dipole between the two initial-state
c     partons, which has two mappings)
      integer ldip,mdip
      common/c_chan_dipole/ldip,mdip
      integer kedip
      common/c_chan_dipmap/kedip
      double precision pmass(nexternal)
      include 'pmass.inc'
c
c     initialise
      M2_S_g=0d0
      M2tmp=0d0
      ierr=0
      damp=0d0
c
c     checks
      if(leg_pdgs(i).ne.21)then
         write(*,*)'Wrong pdgs in M2_S_g',leg_pdgs(i)
         stop
      endif
      if(.not.(i.eq.isec))then
         write(*,*)'Wrong indices in M2_S_g',i,isec
         stop
      endif
c
c     call w soft
      if(.not.sig2_called)call get_sig2(xs,nexternal)
      call get_ws_nlo(isec,jsec)
c
c     overall kernel prefix: set inside the dipole loop, where the
c     renormalisation scale is evaluated on each dipole's mapped kinematics
c
c     eikonal double sum
c      do m=1,nexternal
c         if(.not.isNLOQCDparton(m))cycle
c         if(m.eq.i)cycle
c         do l=1,nexternal
c            if(.not.isNLOQCDparton(l))cycle
c            if(l.eq.i)cycle
c            if(l.eq.m)cycle
      do m=1,nexternal-1
         if(.not.isNLOQCDparton(m))cycle
         if(m.eq.i)cycle
         do l=m+1,nexternal
            if(.not.isNLOQCDparton(l))cycle
            if(l.eq.i)cycle
            if(ldip.ne.0.and.(l.ne.ldip.or.m.ne.mdip))cycle
c
c     mappings of the dipole (2209.09123, eq. (eq:SiRdef)): (i,l,m),
c     with emitter l > m and recoiler m. For the dipole between the
c     two initial-state partons, both mappings (i,l,m) and (i,m,l), i.e.
c     the rescaling of either beam, each with the partial fraction of the
c     eikonal that is collinear-singular along its rescaled beam ke:
c       s_lm/(s_il s_im) = sum over ke = l,m of
c                          s_lm/(s_i,ke (s_il+s_im))
c     (wmap = s_i,kr/(s_il+s_im)). The collinear limit i || ke is then
c     evaluated on the Born of the right beam (with the average of the
c     two mappings, half of it was on the Born of the other beam, boosted
c     by ln x: not integrable bin by bin in rapidity distributions). On
c     the FII radiative phase space the measure is symmetric in v and
c     1-v (s_i,ke = (1-x) v sbar, s_i,kr = (1-x)(1-v) sbar), so each
c     piece integrates to half of the eikonal: the integrated
c     counterterms I^II and J^II of 2209.09123 are unchanged (note
c     nlo_isr_phase0_map.md, Sec. 13.21)
            nmap=1
            if(l.le.2)nmap=2
            wmap=1d0
            do imap=1,nmap
            if(imap.eq.1)then
               ke=l
               kr=m
            else
               ke=m
               kr=l
            endif
            if(nmap.eq.2)wmap=xs(i,kr)/(xs(i,l)+xs(i,m))
            if(ldip.ne.0.and.kedip.ne.0.and.ke.ne.kedip)cycle
c
c     phase-space mapping according to l and m, at fixed radiation
c     phase-space point: the singular kernel is in the same point
c     as the single-real, ensuring numerical stability, while the
c     underlying Born configuration is remapped
            call phase_space_CS_inv(i,ke,kr,xp,xpb,nexternal,leg_PDGs,xjCS,mapped_labels)
            if(xjCS.eq.0d0)goto 999
            call invariants_from_p(xpb,nexternal-1,xsb,ierr)
            if(ierr.eq.1)goto 999
c
c     possible cuts
            if(.not.chan_nocut.and.docut(xpb,nexternal-1,underlying_leg_pdgs,0))cycle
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
               write(77,*)'Inaccuracy 1 in M2_S_g',sil,sim
               goto 999
            endif
c
c     renormalisation scale for this dipole's mapped n-body kinematics
            call set_mur_from_momenta(xpb,nexternal-1,underlying_leg_pdgs)
            alphas=alphas_current
            pref=-8d0*pi*alphas
c
c     call colour-connected Born
            call %(proc_prefix_S_g)s_ME_ACCESSOR_HOOK(xpb,hel,alphas,ANS)
            lb=mapped_labels(l)
            mb=mapped_labels(m)
## if (pyamplicol) {
            ccBLO = %(proc_prefix_S_g)s_GET_CCBLO(xpb,alphas,lb,mb)
## } else {
            ccBLO = %(proc_prefix_S_g)s_GET_CCBLO(lb,mb)
## }
c
c     eikonal
            M2tmp = slm/(sil*sim) - ml2/sil**2 - mm2/sim**2
            M2tmp = ccblo*M2tmp * 2d0
c
c     damping factors
            if(alpha.ne.0d0.and.(pmass(l).ne.0d0.or.pmass(m).ne.0d0))then
               write(*,*)'M2_S_g: damping (alpha) not available for'
               write(*,*)'dipoles with massive partons: set alpha=0'
               stop
            endif
            if(m.gt.2.and.l.gt.2)then
               y=sil/(sil+sim+slm)
               z=sim/(sim+slm)
               damp=((1d0-y)*(1d0-z))**alpha
            elseif(m.le.2.and.l.gt.2)then
               z=sim/(sim+slm)
               x=1d0 - sil/(sim+slm)
               damp=((1d0-z)*x)**alpha
            elseif(m.le.2.and.l.le.2)then
               x=1d0 - (sil+sim)/slm
               damp=x**alpha
            endif
            M2tmp=M2tmp*damp*xj*wmap
c
c     parton luminosity (hadron beams), at the scale of this mapping
            lum=lumi_npo(xpb,nexternal-1,underlying_leg_pdgs)
            M2tmp=M2tmp*lum
            M2_S_g=M2_S_g+pref*M2tmp*ws_nlo*extra
c
c     renormalisation-scale variations: contribution of this dipole
c     to the integrand (-K), ~ alpha_s^(b+1) at the dipole's scale
            svpc=-pref*M2tmp*WS_NLO*extra*wgt_chan
            svpc=svpc*dble(%(proc_prefix_S_g)s_den)/dble(%(proc_prefix_real)s_den)*fl_factor_npo(%(proc_prefix_real)s_fl_factor)
            call sv_add(svpc,0d0,born_qcd_power+1)
c
c     plot
            wgtpl=-pref*M2tmp*WS_NLO*extra*wgt*wgt_chan
            wgtpl = wgtpl*dble(%(proc_prefix_S_g)s_den)/dble(%(proc_prefix_real)s_den)*fl_factor_npo(%(proc_prefix_real)s_fl_factor)
c     if(doplot)call histo_fill(xpb,xsb,nexternal-1,underlying_leg_pdgs,wgtpl)
            call sv_wgts(wgtpl,0d0,born_qcd_power+1,wgts)
            if(doplot.and.wgtpl.ne.0d0)call analysis_fill(xpb,xsb,nexternal-1,underlying_leg_pdgs,wgts)
c
            enddo
         enddo
      enddo
c
c     apply flavour factor
      M2_S_g = M2_S_g *dble(%(proc_prefix_S_g)s_den)/dble(%(proc_prefix_real)s_den)*fl_factor_npo(%(proc_prefix_real)s_fl_factor)
c
c     sanity check
      if(abs(M2_S_g).ge.huge(1d0).or.isnan(M2_S_g))then
         write(77,*)'Exception caught in M2_S_g',M2_S_g
         goto 999
      endif
c
      return
 999  ierr=1
      return
      end

