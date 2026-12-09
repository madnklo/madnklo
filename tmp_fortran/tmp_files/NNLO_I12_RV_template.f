      subroutine int_counter_I12_NNLO_%(isec)d_%(jsec)d(p,sNLO,sLO,I12NNLO,ierr)
c     MSbar integrated counterterm
c     FINITE_PART = I12NNLO(0)
c     SINGLE_POLE = I12NNLO(-1)
c     DOUBLE_POLE = I12NNLO(-2)
      use sectors2_module
      implicit none
      INCLUDE 'nexternal.inc'
      INCLUDE 'coupl.inc'
      INCLUDE 'math.inc'
      INCLUDE 'damping_factors.inc'
      INCLUDE 'colored_partons.inc'
      INCLUDE 'leg_PDGs_%(NNLO_RV_proc_str)s.inc'
      INCLUDE 'nsqso_born.inc'
      INCLUDE 'input.inc'
      INCLUDE 'run.inc'
      INCLUDE 'virtual_recoilers.inc'
      INCLUDE 'rv_mapped_labels_common.inc'
      integer i,j,k,r,c,d,e,f,rp,rpp
      integer cb,db,rb,jb,kb
      integer ierr,k1_parent
c     JhcK1 is state: mapped_born resets it to the scale of the Born it evaluates,
c     so read it only right after the mapped_born call of its own Born.
      double precision hc0,JhcK1(-2:0),real_mu,primary_mu
      logical mapped_scale,primary_pass
      double precision p(0:3,nexternal),pb(0:3,nexternal-1),xjcs1
      double precision sNLO(nexternal,nexternal),sLO(nexternal-1,nexternal-1)
      double precision I12NNLO(-2:0),pref
      double precision Is(-2:0),Ic(-2:0),Isc(-2:0)
      double precision blo,blo_icd,ccblo,quadblo
      double precision Pgq,Pgq_sc,Ei_cd,Ei_ck,Ei_cr
      double precision C_l(nexternal),Cb_l
      double precision rho_ij_l,rhob_ij_l,rho_ji_l,rhob_ji_l
      double precision scd,scr,sck,sic,sid,sir,sik,sjr,sij,x
      double precision alphas,alpha_qcd,ans(0:nsqso_born)
      integer, parameter :: hel = - 1
      double precision  %(proc_prefix_S_RV_g)s_GET_CCBLO
      double precision  %(proc_prefix_S_RV_g)s_GET_QUADBLO
      integer iref1(nexternal)
      double precision res
      integer isec,jsec,ksec,lsec,iref0
      common/csecindices/isec,jsec,ksec,lsec,iref0
      integer underlying_leg_pdgs(nexternal-1)
      common/c_U_PDGs/underlying_leg_PDGs
      logical docut
      double precision JsIJ(-2:0),JsIR(-2:0),JsJR(-2:0)
      double precision JsIC(-2:0),JsID(-2:0),JsJC(-2:0),JsCD(-2:0)
      double precision JsDE(-2:0),JsEF(-2:0)
      double precision JhcIIR(-2:0),JhcIIRp(-2:0)
      double precision JhcJJR(-2:0),JhcKKRpp(-2:0),JhcRp(-2:0)
      double precision Pgq_rr,Pgq_sc_rr,x_rr
      integer rr,rv_rprime,rv_ref2
      double precision pmass(nexternal)
      include 'pmass.inc'
c
c     initialise
      call set_mur_from_momenta(p,nexternal,leg_pdgs_%(proc_prefix_real)s)
      real_mu=mur_current
      alphas=alphas_current
      pref=8d0*pi*alphas

      iref1 = 0
      do i=1,len_iref
         iref1(iref(1,i)) = iref(2,i)
      enddo
c     TODO: generalise r,rp,rpp
      r = jsec
      rp = iref0
      rpp = 0
c
      i = isec
      j = jsec
c
      ierr=0
      call rv_k1_hc(i,j,sNLO,k1_parent,hc0,ierr)
      if(ierr.ne.0)return
c     TODO: with a dynamic scale the local KRV kernels set mu_R on each mapped Born.
c     Only the K1 channel follows them here; for every other process I12 keeps the
c     real-event scale, and the KRV+I12 poles then cancel only for a fixed scale.
c     Extend mapped_scale to all channels (or hold the real scale in the kernels).
      mapped_scale=k1_parent.ne.0.and..not.fixed_ren_scale
      JhcK1=0d0
      JhcK1(-1)=alphas/(2d0*pi)*gamma_hc_q
      JhcK1(0)=alphas/(2d0*pi)*hc0
      Is = 0d0
      Ic = 0d0
      Isc = 0d0
      I12nnlo = 0d0
      blo = 0d0
      ccblo = 0d0
      quadblo = 0d0
c
c     SOFT PART OF I^(12), eq. (4.47)
c
      do c=1,nexternal
        if(.not.isnloqcdparton(c)) cycle
        if(c.eq.i) cycle
        call fill_mapped_labels(i,c,leg_pdgs_%(NNLO_RV_proc_str)s,underlying_leg_pdgs)
      enddo
c
      do c=1,nexternal
        if(.not.isnloqcdparton(c)) cycle
        if(c.eq.i) cycle
        do d=1,nexternal
          if(.not.isnloqcdparton(d)) cycle
          if(d.eq.i.or.d.eq.c) cycle
c
          scd = snlo(c,d)
          sic = snlo(i,c)
          sid = snlo(i,d)
          if(sic*sid.le.0d0)then
            write(77,*)'Inaccuracy 1 in I12_RV', sic, sid
            goto 999
          endif
          Ei_cd = scd / sic / sid
c
          cb = mapped_labels(c,i,c)
          db = mapped_labels(d,i,c)
          CALL PHASE_SPACE_CS_INV(I,C,D,P,PB,NEXTERNAL,LEG_PDGS_%(NNLO_RV_proc_str)s,XJCS1,MAPPED_LABELS(:,I,C))
c         A cut on (i,c,d) removes only the primary terms below; the exchanged
c         term uses the (i,d,c) Born and its own cut, as in DELTA_S_RV_g.
          primary_pass=.not.docut(pb,nexternal-1,underlying_leg_pdgs,0)
          if(primary_pass)then
            call mapped_born()
            blo_icd = blo
            primary_mu = mur_current
          endif
c
          do e=1,nexternal
            if(.not.isnloqcdparton(e)) cycle
            if(e.eq.i) cycle
c           The preceding spectator may have evaluated the exchanged Born.
            if(primary_pass)then
            if(mapped_scale)call set_mur(primary_mu)
            do f=1,nexternal
               if(.not.isnloqcdparton(f)) cycle
               if(f.eq.i.or.f.eq.e) cycle
c
               if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.5) then
                 quadblo = 2d0 * Cf**2 * blo_icd
               else
                 write(77,*)'ee -> >2j is not implemented yet'
                 goto 999
                 !quadblo = %(proc_prefix_S_RV_g)s_get_quadblo(c,d,e,f)
               endif
               call get_Js(snlo(e,f), JsEF)
               Is = Is + Ei_cd * JsEF * quadblo/2d0
             enddo
c
            endif
             if(e.eq.i.or.e.eq.d) cycle
             if(primary_pass)then
c
             if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.5) then
               quadblo = 2d0 * Cf**2 * blo_icd
             else
               write(77,*)'ee -> >2j is not implemented yet'
               goto 999
               !quadblo = %(proc_prefix_S_RV_g)s_get_quadblo(c,d,e,d)
             endif
             call get_Js(snlo(d,e), JsDE)
             Is = Is + Ei_cd * JsDE * quadblo
             endif
c
             cb = mapped_labels(c,i,d)
             db = mapped_labels(d,i,d)
c
             call phase_space_CS_inv(i,d,c,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,d))
             if(docut(pb,nexternal-1,underlying_leg_pdgs,0))cycle
             call mapped_born(cb,db)
c
             if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.5) then
               quadblo = 2d0 * Cf**2 * blo
             else
               write(77,*)'ee -> >2j is not implemented yet'
               goto 999
               !quadblo = %(proc_prefix_S_RV_g)s_get_quadblo(c,d,e,d)
             endif
             call get_Js(snlo(d,e), JsDE)
             Is = Is - Ei_cd * JsDE * quadblo
          enddo
c
          call phase_space_CS_inv(i,c,d,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,c))
          if(docut(pb,nexternal-1,underlying_leg_pdgs,0))cycle
          call mapped_born(cb,db)
c
          call get_Js(snlo(i,c), JsIC)
          call get_Js(snlo(i,d), JsID)
          call get_Js(snlo(c,d), JsCD)
          call get_Jhc(i, snlo(i,rp), JhcIIRp)
          Is = Is - Ei_cd * Ca * (JsIC+JsID-JsCD) * ccblo
          Is = Is - Ei_cd * JhcIIRp * ccblo
        enddo
      enddo
c
      do k=1,nexternal
        if(.not.isnloqcdparton(k)) cycle
        if(k.eq.i) cycle
c
c       r = r_ik of Eq. (4.47), same rule as Delta_S (Eq. (5.19)); no r_ik: no c,d terms
        r = rv_ref2(i,k,leg_PDGS_%(NNLO_RV_proc_str)s)
        if(r.eq.0) r = k
        sir = snlo(i,r)
c       r'' = r_ijk of Eq. (4.47) (r_ij for k = j); k itself selects the K1 integral
        rpp = rv_rprime(i,j,k,iref0,leg_PDGS_%(NNLO_RV_proc_str)s)
        if(rpp.eq.k.and.k.ne.k1_parent)then
          write(77,*)'I12_RV: no reference particle and no K1 integral for',i,j,k
          goto 999
        endif
        sik = snlo(i,k)
c
          do c=1,nexternal
            if(.not.isnloqcdparton(c)) cycle
            if(c.eq.i.or.c.eq.k) cycle
c
            cb = mapped_labels(c,i,c)
            rb = mapped_labels(r,i,c)
            kb = mapped_labels(k,i,c)
c
            sck = snlo(c,k)
            scr = snlo(c,r)
            sic = snlo(i,c)
            if(sic*sir*sik.le.0d0)then
              write(77,*)'Inaccuracy 1 in I12_RV', sic,sir,sik
              goto 999
            endif
            Ei_cr = scr / sic / sir
            Ei_ck = sck / sic / sik
c
            do d=1,nexternal
              if(c.eq.r) cycle
              if(.not.isnloqcdparton(d)) cycle
              if(d.eq.i.or.d.eq.c.or.d.eq.k.or.d.eq.r) cycle
c
              db = mapped_labels(d,i,c)
c
              scd = snlo(c,d)
              sid = snlo(i,d)
              if(sic*sid.le.0d0)then
                 write(77,*)'Inaccuracy 1 in I12_RV', sic,sid
                 goto 999
              endif
              Ei_cd = scd / sic / sid
c
              call phase_space_CS_inv(i,c,d,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,c))
              if(docut(pb,nexternal-1,underlying_leg_pdgs,0))cycle
              call mapped_born(cb,db)
              call jhc_rpp()
              Is = Is - JhcKKRpp * Ei_cd * ccblo
            enddo
c
            if(c.eq.r)goto 11
            call phase_space_CS_inv(i,c,r,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,c))
            if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 11
            call mapped_born(cb,rb)
            call jhc_rpp()
            Is = Is - JhcKKRpp * 2d0 * Ei_cr * ccblo
c
c     TODO: needs rpp in initial state for 2jets
c           temporary fix for checking I1-I12 at eps^-2 and eps^-1
c           if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.5)cycle
 11         call phase_space_CS_inv(i,c,k,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,c))
            if(docut(pb,nexternal-1,underlying_leg_pdgs,0))cycle
            call mapped_born(cb,kb)
            call jhc_rpp()
            Is = Is - JhcKKRpp * 2d0 * Ei_ck * ccblo
         enddo
      enddo
c
      Is = pref * Is
c
c     COLLINEAR + SOFT-COLLINEAR PART OF I^(12), eq. (4.48-49), with i=g, j=q
c
      r = iref0
      C_l = 0d0
      do c=1,nexternal
        if(abs(leg_PDGs_%(NNLO_RV_proc_str)s(c)).le.6)then
          C_l(c) = Cf
        elseif(abs(leg_PDGs_%(NNLO_RV_proc_str)s(c)).eq.21)then
          C_l(c) = Ca
        endif
      enddo
c
      jb = mapped_labels(j,i,j)
      if(abs(underlying_leg_pdgs(jb)).le.6)then
        Cb_l = Cf
      elseif(abs(underlying_leg_pdgs(jb)).eq.21)then
        Cb_l = Ca
      endif
c
      rho_ij_l = (Cb_l + C_l(i) - C_l(j)) / Cb_l
      rhob_ij_l = (Cb_l - C_l(i) - C_l(j)) / Cb_l
      rho_ji_l = (Cb_l + C_l(j) - C_l(i)) / Cb_l
      rhob_ji_l = (Cb_l - C_l(j) - C_l(i)) / Cb_l

c
      do c=1,nexternal
        if(.not.isnloqcdparton(c)) cycle
        if(c.eq.i.or.c.eq.j) cycle
        do d=1,nexternal
          if(.not.isnloqcdparton(d)) cycle
          if(d.eq.i.or.d.eq.j.or.d.eq.c) cycle
          write(77,*)'ee -> >2j is not implemented yet'
        enddo
c
        cb = mapped_labels(c,i,j)
c
        call phase_space_CS_inv(j,r,i,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
        if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 20
        call mapped_born(jb,cb)
        call get_Js(snlo(i,c),JsIC)
        Ic = Ic + rho_ij_l * JsIC * ccblo
        Isc = Isc + Ca * JsIC * ccblo
        if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.5) then
          write(77,*)'ee -> >2j is not implemented yet'
          write(77,*)'cal B contribution for i=q, j=qx missing'
        endif
c
 20     call phase_space_CS_inv(i,r,j,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
        if(docut(pb,nexternal-1,underlying_leg_pdgs,0))cycle
        call mapped_born(jb,cb)
        call get_Js(snlo(j,c), JsJC)
        Ic = Ic + rho_ji_l * JsJC * ccblo
        Isc = Isc + (2d0*C_l(j)-Ca) * JsJC * ccblo
        if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.5) then
          write(77,*)'ee -> >2j is not implemented yet'
          write(77,*)'cal B contribution for i=q, j=qx missing'
        endif
      enddo
c
      call phase_space_CS_inv(i,j,r,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
      if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 21
      call mapped_born()
      call get_Js(snlo(i,j), JsIJ)
      Ic = Ic + Cb_l * rhob_ij_l * JsIJ * blo
      Isc = Isc - C_l(j) * Ca * JsIJ * blo
      call get_Js(snlo(i,r), JsIR)
      Isc = Isc - Ca * C_l(j) * JsIR * blo
      call get_Js(snlo(j,r), JsJR)
      Isc = Isc - (2d0*C_l(j)-Ca) * C_l(j) * JsJR * blo
c
 21   call phase_space_CS_inv(j,r,i,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
      if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 22
      call mapped_born()
      call get_Js(snlo(i,r), JsIR)
      Ic = Ic + Cb_l * rho_ij_l * JsIR * blo
      Isc = Isc + Ca * C_l(j) * JsIR * blo
c
 22   call phase_space_CS_inv(i,r,j,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
      if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 23
      call mapped_born()
      call get_Js(snlo(j,r), JsJR)
      Ic = Ic + Cb_l * rho_ji_l * JsJR * blo
      Isc = Isc + (2d0*C_l(j)-Ca) * C_l(j) * JsJR * blo
      call get_Jhc(j, snlo(j,r), JhcJJR)
      Isc = Isc - C_l(j)*JhcJJR * blo
c
 23   call phase_space_CS_inv(i,j,r,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
      if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 24
      call mapped_born()
      call get_Js(snlo(i,r), JsIR)
      Ic = Ic - Cb_l * rho_ij_l * JsIR * blo
c
 24   call phase_space_CS_inv(j,i,r,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
      if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 25
      call mapped_born()
      call get_Js(snlo(j,r), JsJR)
      Ic = Ic - Cb_l * rho_ji_l * JsJR * blo
c
 25   call phase_space_CS_inv(i,j,r,p,pb,nexternal,leg_pdgs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
      if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 999
      call mapped_born()
      call get_Jhc(i, snlo(i,r), JhcIIR)
      call get_Jhc(j, snlo(j,r), JhcJJR)
      Ic = Ic - (JhcIIR+JhcJJR) * blo
      ! all Isc pieces but the one below have a different pre-factor
      Isc = Isc / (-C_l(j))
      Isc = Isc + JhcIIR * blo
c
c
      sij=snlo(i,j)
      sir=snlo(i,r)
      sjr=snlo(j,r)
      x=sjr/(sir+sjr)
      Pgq = Cf*(2d0*x/(1d0-x) + (1d0-x))
      Pgq_sc = Cf*(2d0*x/(1d0-x))
c
      call get_wc_nlo(isec,jsec,r)
      Ic  = -pref * Pgq/sij * Ic * Wc_nlo

      
      Isc =  pref * Pgq_sc/sij * Isc * 1d0

c     r' terms of Eqs. (4.48)-(4.49): for k /= i,j
c       + P_ij(r')/s_ij J_hc^k(s_kr') B(ijr') W_c(r') and + 2 C_fj E_jr' J_hc^k(s_kr') B(ijr'),
c     r' = rv_rprime(i,j,k,r), shared with Delta_C and Delta_SC in HC_RV_gq.f. Without a
c     reference particle r' = k and J_hc^k is the integrated K1 kernel (Documentation/cijkl_note).
      do k=1,nexternal
        if(.not.isnloqcdparton(k)) cycle
        if(k.eq.i.or.k.eq.j) cycle
        rr = rv_rprime(i,j,k,r,leg_PDGS_%(NNLO_RV_proc_str)s)
        if(rr.eq.k.and.k.ne.k1_parent)then
          write(77,*)'I12_RV: no reference particle and no K1 integral for',i,j,k
          goto 999
        endif
        call phase_space_CS_inv(i,j,rr,p,pb,nexternal,leg_PDGS_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
        if(docut(pb,nexternal-1,underlying_leg_pdgs,0))cycle
        call mapped_born()
        if(rr.eq.k)then
          JhcRp=JhcK1
        else
          call get_Jhc(k, snlo(k,rr), JhcRp)
        endif
        x_rr = snlo(j,rr)/(snlo(i,rr)+snlo(j,rr))
        Pgq_rr = Cf*(2d0*x_rr/(1d0-x_rr) + (1d0-x_rr))
        Pgq_sc_rr = Cf*(2d0*x_rr/(1d0-x_rr))
        call get_wc_nlo(isec,jsec,rr)
        Ic = Ic + pref*Pgq_rr/sij*blo*Wc_nlo*JhcRp
        Isc = Isc + pref*Pgq_sc_rr/sij*blo*JhcRp
      enddo
c
c     FINAL RESULT: eq. (4.46)
c
      call get_ws_nlo(isec,jsec)
      I12NNLO = Is*Ws_nlo + Ic - Isc
c
c
      if(abs(I12NNLO(0)).ge.huge(1d0).or.isnan(I12NNLO(0)))then
         write(77,*)'Exception caught in int_counter_I12_NNLO',I12NNLO(0)
         goto 999
      endif

      goto 900
 999  ierr=1
 900  if(mapped_scale)call set_mur(real_mu)
      return

      contains
      subroutine jhc_rpp()
c     J_hc^k(s_kr'') of Eq. (4.47); the K1 integral when r'' = k.
      if(rpp.eq.k)then
         JhcKKRpp=JhcK1
      else
         call get_Jhc(k, snlo(k,rpp), JhcKKRpp)
      endif
      end subroutine jhc_rpp
      subroutine mapped_born(first,second)
      integer, optional :: first,second
      double precision weight
      weight=1d0
      if(mapped_scale)then
         call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
c        The final prefactor already contains the real-point coupling.
         weight=alphas_current/alphas
c        Transport the logarithm in the K1 coefficient to this scale.
         JhcK1(-1)=alphas_current/(2d0*pi)*gamma_hc_q
         JhcK1(0)=alphas_current/(2d0*pi)*hc0+2d0*log(mur_current/real_mu)*JhcK1(-1)
      endif
      call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas_current,ans)
      blo=weight*ans(0)
      if(present(first))ccblo=weight*%(proc_prefix_S_RV_g)s_get_ccblo(first,second)
      end subroutine mapped_born
      end


      SUBROUTINE GET_Js(s, Js)
C     eq. (E.2) of 2212.11190v2
      implicit none
      include 'coupl.inc'
      include 'math.inc'
      double precision s,lmu,Js(-2:0)
      double precision alphas,alpha_qcd
      mu_r   = muR_current
      alphas = alpha_qcd(asmz,nloop,mu_r)
      lmu    = log(s/mu_r**2)
      Js(-2) = 1d0
      Js(-1) = 2d0 - lmu
      Js( 0) = 6d0 - 7d0/12d0*pi**2 - 2d0*lmu + 1d0/2d0*LMU**2
      Js     = alphas/2d0/pi * Js
      return
      END

      SUBROUTINE GET_Jhc(k, s, Jhc)
C     eq. (E.9) of 2212.11190v2
      implicit none
      include 'coupl.inc'
      include 'math.inc'
      include 'leg_PDGs_%(NNLO_RV_proc_str)s.inc'
      integer k
      double precision s,lmu,Jhc(-2:0)
      double precision alphas,alpha_qcd
      mu_r   = muR_current
      alphas = alpha_qcd(asmz,nloop,mu_r)
      lmu    = log(s/mu_r**2)

      Jhc(-2) = 0d0

      if(leg_PDGs_%(NNLO_RV_proc_str)s(k).eq.21) then
        Jhc(-1) = gamma_hc_g
        Jhc( 0) = phi_hc_g - gamma_hc_g*lmu
      elseif(leg_PDGs_%(NNLO_RV_proc_str)s(k).ne.0 .and.abs(leg_PDGs_%(NNLO_RV_proc_str)s(k)).le.6) then
        Jhc(-1) = gamma_hc_q
        Jhc( 0) = phi_hc_q - gamma_hc_q*lmu
      endif
      Jhc       = alphas/2d0/pi * Jhc
      return
      END

      integer function rv_ref2(i,k,pdgs)
c     r_ik of Eq. (A.14): same rule as recoiler_function.get_recoiler with i,k
c     excluded; 0 if no coloured parton other than i,k exists.
      implicit none
      include 'nexternal.inc'
      include 'colored_partons.inc'
      integer i,k,pdgs(nexternal),l
      rv_ref2 = 0
      do l=1,2
         if(.not.isNLOQCDparton(l).or.l.eq.i.or.l.eq.k)cycle
         rv_ref2 = l
         return
      enddo
      do l=3,nexternal
         if(.not.isNLOQCDparton(l).or.l.eq.i.or.l.eq.k)cycle
         if(rv_ref2.eq.0)then
            rv_ref2 = l
         elseif(pdgs(l).lt.pdgs(rv_ref2))then
            rv_ref2 = l
         endif
      enddo
      end

      integer function rv_rprime(i,j,k,r,pdgs)
c     Reference particle r_ijk (Eq. (A.14) of 2212.11190v2) for the r' and r'' terms of the
c     RV counterterms: Delta_C, Delta_SC (Eqs. (5.20), (5.22)) and I12 (Eqs. (4.47)-(4.49)).
c     - k = i or k = j: the triple degenerates to the pair, r_ij = r.
c     - otherwise the rule of recoiler_function.get_recoiler, excluding i, j, k: the
c       coloured initial-state parton with the lowest label, else the coloured
c       final-state parton with the lowest PDG code (lowest label on ties).
c     - if there is none (three coloured final-state partons, e.g. e+e- -> 2 jets), the
c       paper defines no r_ijk; return k, the parent of the integrated pair, which is
c       the inner recoiler of the K1 mutual-recoil package (Documentation/cijkl_note.tex).
c     The same rule must be used for r_ijk(l) in RR; this is not checked here.
      implicit none
      include 'nexternal.inc'
      include 'colored_partons.inc'
      integer i,j,k,r,pdgs(nexternal),l
      rv_rprime = r
      if(k.eq.i.or.k.eq.j) return
      rv_rprime = 0
      do l=1,2
         if(.not.isNLOQCDparton(l).or.l.eq.i.or.l.eq.j.or.l.eq.k)cycle
         rv_rprime = l
         return
      enddo
      do l=3,nexternal
         if(.not.isNLOQCDparton(l).or.l.eq.i.or.l.eq.j.or.l.eq.k)cycle
         if(rv_rprime.eq.0)then
            rv_rprime = l
         elseif(pdgs(l).lt.pdgs(rv_rprime))then
            rv_rprime = l
         endif
      enddo
      if(rv_rprime.eq.0) rv_rprime = k
      end

      subroutine rv_k1_hc(i,j,xs,parent,hc0,ierr)
c     Finite coefficient of J_hc^q(s) rho(s_ij/s), without alpha_s/(2 pi).
c     i,j label the surviving gluon-quark sector after integrating K1.
      implicit none
      include 'nexternal.inc'
      include 'coupl.inc'
      include 'math.inc'
      include 'colored_partons.inc'
      include 'leg_PDGs_%(NNLO_RV_proc_str)s.inc'
      integer i,j,parent,ierr,k
      double precision xs(nexternal,nexternal),hc0,a,b,s,v,u,vlog
      double precision pmass(nexternal)
      include 'pmass.inc'
      parent=0
      hc0=0d0
      ierr=0
      if(any(isNLOQCDparton(1:2)).or.count(isNLOQCDparton).ne.3)return
      if(i.le.2.or.j.le.2.or.i.eq.j)return
      if(leg_PDGS_%(NNLO_RV_proc_str)s(i).ne.21.or.abs(leg_PDGS_%(NNLO_RV_proc_str)s(j)).gt.6)return
      do k=3,nexternal
         if(isNLOQCDparton(k).and.k.ne.i.and.k.ne.j)exit
      enddo
      if(k.gt.nexternal)return
      if(leg_PDGS_%(NNLO_RV_proc_str)s(k).ne.-leg_PDGS_%(NNLO_RV_proc_str)s(j))return
      if(any(pmass([i,j,k]).ne.0d0))return
      a=xs(i,j)
      b=xs(i,k)+xs(j,k)
      if(a.lt.0d0.or.b.le.0d0.or.mur_current.le.0d0)then
         ierr=1
         return
      endif
      s=a+b
      v=a/s
      u=b/s
      vlog=0d0
      if(v.gt.0d0)then
         if(u.lt.1d-7)then
            vlog=-1d0+u/2d0
         else
            vlog=v*log(v)/u
         endif
      endif
      parent=k
      hc0=phi_hc_q-gamma_hc_q*(log(s/mur_current**2)+vlog+2d0*log(u))
      end
