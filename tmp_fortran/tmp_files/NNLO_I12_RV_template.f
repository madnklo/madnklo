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
      INCLUDE 'rv_mapped_labels_common.inc'
      INCLUDE 'all_iref_list.inc'
      integer i,j,k,r,c,d,e,f,rp,rpp
      integer cb,db,rb,jb,kb
      integer ierr
      double precision p(0:3,nexternal),pb(0:3,nexternal-1),xjcs1
      double precision sNLO(nexternal,nexternal),sLO(nexternal-1,nexternal-1)
      double precision I12NNLO(-2:0),pref
      double precision Is(-2:0),Ic(-2:0),Isc(-2:0)
      double precision blo,blo_icd,blo_idc,ccblo,quadblo
      double precision Pgq,Pgq_sc,Ei_cd,Ei_ck,Ei_cr
      double precision C_l(nexternal),Cb_l
      double precision rho_ij_l,rhob_ij_l,rho_ji_l,rhob_ji_l
      double precision scd,scr,sck,sic,sid,sir,sik,sjr,sij,x
      double precision alphas,alpha_qcd,ans(0:nsqso_born)
      integer, parameter :: hel = - 1
      double precision  %(proc_prefix_S_RV_g)s_GET_CCBLO
      double precision  %(proc_prefix_S_RV_g)s_GET_QUADBLO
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
      double precision JhcJJR(-2:0),JhcKKRpp(-2:0),JK1hc(-2:0)
      double precision i12_old(-2:0)
      double precision pmass(nexternal)
      include 'pmass.inc'
c
c     initialise
c     renormalisation scale: each term below sets it from the momenta pb
c     of its own mapping, as the local counterterm KRV that it matches.
c     Initialised here from the input (n+1)-body momenta p.
      call set_mur_from_momenta(p,nexternal,leg_pdgs_%(proc_prefix_real)s)
      alphas=alphas_current
      pref=8d0*pi*alphas

c     TODO: generalise r,rp,rpp
      r = jsec
      rp = iref0
      rpp = 0
c
      i = isec
      j = jsec
c
      Is = 0d0
      Ic = 0d0
      Isc = 0d0
      I12nnlo = 0d0
      call i12_plot_reset_%(isec)d_%(jsec)d()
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
          call phase_space_cs_inv(i,c,d,p,pb,nexternal,leg_pdgs_%(NNLO_RV_proc_str)s,xjcs1,mapped_labels(:,i,c))
          if(xjcs1.eq.0d0)goto 998
          if(docut(pb,nexternal-1,underlying_leg_pdgs,0))cycle
          call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
          alphas=alphas_current
          pref=8d0*pi*alphas
          call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
          blo_icd = ans(0)
c
          do e=1,nexternal
            if(.not.isnloqcdparton(e)) cycle
            if(e.eq.i) cycle
            do f=1,nexternal
               if(.not.isnloqcdparton(f)) cycle
               if(f.eq.i.or.f.eq.e) cycle
c
               if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.5) then
                 quadblo = 2d0 * Cf**2 * blo_icd
               else
                 write(*,*)'ee -> >2j is not implemented yet'
                 goto 999
                 !quadblo = %(proc_prefix_S_RV_g)s_get_quadblo(c,d,e,f)
               endif
               call get_Js(snlo(e,f), JsEF)
               i12_old = Is
               Is = Is + pref * Ei_cd * JsEF * quadblo/2d0
               call i12_plot_add_%(isec)d_%(jsec)d(1,Is-i12_old,pb,underlying_leg_pdgs)
             enddo
c
             if(e.eq.i.or.e.eq.d) cycle
             if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.5) then
               quadblo = 2d0 * Cf**2 * blo_icd
             else
               write(*,*)'ee -> >2j is not implemented yet'
               goto 999
               !quadblo = %(proc_prefix_S_RV_g)s_get_quadblo(c,d,e,d)
             endif
             call get_Js(snlo(d,e), JsDE)
             i12_old = Is
             Is = Is + pref * Ei_cd * JsDE * quadblo
             call i12_plot_add_%(isec)d_%(jsec)d(1,Is-i12_old,pb,underlying_leg_pdgs)
          enddo
c
          call phase_space_CS_inv(i,c,d,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,c))
          if(xjCS1.eq.0d0)goto 998
          if(docut(pb,nexternal-1,underlying_leg_pdgs,0))cycle
          call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
          alphas=alphas_current
          pref=8d0*pi*alphas
          call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
          cb = mapped_labels(c,i,c)
          db = mapped_labels(d,i,c)
          ccblo = %(proc_prefix_S_RV_g)s_get_ccblo(cb,db)
c
          call get_Js(snlo(i,c), JsIC)
          call get_Js(snlo(i,d), JsID)
          call get_Js(snlo(c,d), JsCD)
          call get_Jhc(i, snlo(i,rp), JhcIIRp)
          i12_old = Is
          Is = Is - pref * Ei_cd * Ca * (JsIC+JsID-JsCD) * ccblo
          call i12_plot_add_%(isec)d_%(jsec)d(1,Is-i12_old,pb,underlying_leg_pdgs)
          i12_old = Is
          Is = Is - pref * Ei_cd * JhcIIRp * ccblo
          call i12_plot_add_%(isec)d_%(jsec)d(1,Is-i12_old,pb,underlying_leg_pdgs)
        enddo
      enddo
c
      sir = snlo(i,r)
      do k=1,nexternal
        if(.not.isnloqcdparton(k)) cycle
        if(k.eq.i) cycle
        sik = snlo(i,k)
c
        do c=1,nexternal
          if(.not.isnloqcdparton(c)) cycle
          if(c.eq.i.or.c.eq.k) cycle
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
            if(xjCS1.eq.0d0)goto 998
            if(docut(pb,nexternal-1,underlying_leg_pdgs,0))cycle
            call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
            alphas=alphas_current
            pref=8d0*pi*alphas
            call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
            ccblo = %(proc_prefix_S_RV_g)s_get_ccblo(cb,db)
            call get_Jhc(k, snlo(k,rpp), JhcKKRpp)
            i12_old = Is
            Is = Is - pref * JhcKKRpp * Ei_cd * ccblo
            call i12_plot_add_%(isec)d_%(jsec)d(1,Is-i12_old,pb,underlying_leg_pdgs)
          enddo
c
          if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.5)goto 11
          if(c.eq.r)goto 11
          call phase_space_CS_inv(i,c,r,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,c))
          if(xjCS1.eq.0d0)goto 998
          if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 11
          call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
          alphas=alphas_current
          pref=8d0*pi*alphas
          call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
          ccblo = %(proc_prefix_S_RV_g)s_get_ccblo(cb,rb)
          call get_Jhc(k, snlo(k,rpp), JhcKKRpp)
          i12_old = Is
          Is = Is - pref * JhcKKRpp * 2d0 * Ei_cr * ccblo
          call i12_plot_add_%(isec)d_%(jsec)d(1,Is-i12_old,pb,underlying_leg_pdgs)
c
 11       call phase_space_CS_inv(i,c,k,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,c))
          if(xjCS1.eq.0d0)goto 998
          if(docut(pb,nexternal-1,underlying_leg_pdgs,0))cycle
          call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
          alphas=alphas_current
          pref=8d0*pi*alphas
          call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
          blo = ans(0)
          ccblo = %(proc_prefix_S_RV_g)s_get_ccblo(cb,kb)
          if(k.eq.j)then
            call get_Jhc(k, snlo(k,iref_of_sec(i,j)), JhcKKRpp)
          elseif(k.ne.j)then
            if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.6)then
              call get_JK1hc(i,j,k,snlo,JK1hc,ierr)
              if(ierr.ne.0)return
              JhcKKRPP = alphas/2d0/pi * JK1hc
            else
              write(*,*) "ee --> >2j is not implemented"
              goto 999
            endif
          endif
          i12_old = Is
          Is = Is - pref * JhcKKRpp * 2d0 * Ei_ck * ccblo
          call i12_plot_add_%(isec)d_%(jsec)d(1,Is-i12_old,pb,underlying_leg_pdgs)
        enddo
      enddo
c
c     mapping [idc]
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
          do e=1,nexternal
            if(.not.isnloqcdparton(e)) cycle
            if(e.eq.i.or.e.eq.d) cycle
c
            call phase_space_CS_inv(i,d,c,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,d))
            if(xjCS1.eq.0d0)goto 998
            if(docut(pb,nexternal-1,underlying_leg_pdgs,0))cycle
            call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
            alphas=alphas_current
            pref=8d0*pi*alphas
            call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
            blo_idc = ans(0)
c
            if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.5) then
              quadblo = 2d0 * Cf**2 * blo_idc
            else
              write(77,*)'ee -> >2j is not implemented yet'
              goto 999
              !quadblo = %(proc_prefix_S_RV_g)s_get_quadblo(c,d,e,d)
            endif
            call get_Js(snlo(d,e), JsDE)
            i12_old = Is
            Is = Is - pref * Ei_cd * JsDE * quadblo
            call i12_plot_add_%(isec)d_%(jsec)d(1,Is-i12_old,pb,underlying_leg_pdgs)
          enddo
        enddo
      enddo
c
      Is = Is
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
          goto 999
        enddo
c
        cb = mapped_labels(c,i,j)
c
        call phase_space_CS_inv(j,r,i,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
        if(xjCS1.eq.0d0)goto 998
        if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 20
        call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
        alphas=alphas_current
        pref=8d0*pi*alphas
        call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
        blo = ans(0)
        ccblo = %(proc_prefix_S_RV_g)s_get_ccblo(jb,cb)
        call get_Js(snlo(i,c),JsIC)
        i12_old = Ic
        Ic = Ic + pref * rho_ij_l * JsIC * ccblo
        call i12_plot_add_%(isec)d_%(jsec)d(2,Ic-i12_old,pb,underlying_leg_pdgs)
        i12_old = Isc
        Isc = Isc + pref * Ca * JsIC * ccblo
        call i12_plot_add_%(isec)d_%(jsec)d(3,Isc-i12_old,pb,underlying_leg_pdgs)
c        if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.5) then
c          write(77,*)'ee -> >2j is not implemented yet'
c          write(77,*)'cal B contribution for i=q, j=qx missing'
c        endif
c
 20     call phase_space_CS_inv(i,r,j,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
        if(xjCS1.eq.0d0)goto 998
        if(docut(pb,nexternal-1,underlying_leg_pdgs,0))cycle
        call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
        alphas=alphas_current
        pref=8d0*pi*alphas
        call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
        blo = ans(0)
        ccblo = %(proc_prefix_S_RV_g)s_get_ccblo(jb,cb)
        call get_Js(snlo(j,c), JsJC)
        i12_old = Ic
        Ic = Ic + pref * rho_ji_l * JsJC * ccblo
        call i12_plot_add_%(isec)d_%(jsec)d(2,Ic-i12_old,pb,underlying_leg_pdgs)
        i12_old = Isc
        Isc = Isc + pref * (2d0*C_l(j)-Ca) * JsJC * ccblo
        call i12_plot_add_%(isec)d_%(jsec)d(3,Isc-i12_old,pb,underlying_leg_pdgs)
c        if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.5) then
c          write(77,*)'ee -> >2j is not implemented yet'
c          write(77,*)'cal B contribution for i=q, j=qx missing'
c        endif
      enddo
c
      call phase_space_CS_inv(i,j,r,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
      if(xjCS1.eq.0d0)goto 998
      if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 21
      call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
      alphas=alphas_current
      pref=8d0*pi*alphas
      call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
      blo = ans(0)
      call get_Js(snlo(i,j), JsIJ)
      i12_old = Ic
      Ic = Ic + pref * Cb_l * rhob_ij_l * JsIJ * blo
      call i12_plot_add_%(isec)d_%(jsec)d(2,Ic-i12_old,pb,underlying_leg_pdgs)
      i12_old = Isc
      Isc = Isc - pref * C_l(j) * Ca * JsIJ * blo
      call i12_plot_add_%(isec)d_%(jsec)d(3,Isc-i12_old,pb,underlying_leg_pdgs)
      call get_Js(snlo(i,r), JsIR)
      i12_old = Isc
      Isc = Isc - pref * Ca * C_l(j) * JsIR * blo
      call i12_plot_add_%(isec)d_%(jsec)d(3,Isc-i12_old,pb,underlying_leg_pdgs)
      call get_Js(snlo(j,r), JsJR)
      i12_old = Isc
      Isc = Isc - pref * (2d0*C_l(j)-Ca) * C_l(j) * JsJR * blo
      call i12_plot_add_%(isec)d_%(jsec)d(3,Isc-i12_old,pb,underlying_leg_pdgs)
c
 21   call phase_space_CS_inv(j,r,i,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
      if(xjCS1.eq.0d0)goto 998
      if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 22
      call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
      alphas=alphas_current
      pref=8d0*pi*alphas
      call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
      blo = ans(0)
      call get_Js(snlo(i,r), JsIR)
      i12_old = Ic
      Ic = Ic + pref * Cb_l * rho_ij_l * JsIR * blo
      call i12_plot_add_%(isec)d_%(jsec)d(2,Ic-i12_old,pb,underlying_leg_pdgs)
      i12_old = Isc
      Isc = Isc + pref * Ca * C_l(j) * JsIR * blo
      call i12_plot_add_%(isec)d_%(jsec)d(3,Isc-i12_old,pb,underlying_leg_pdgs)
c
 22   call phase_space_CS_inv(i,r,j,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
      if(xjCS1.eq.0d0)goto 998
      if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 23
      call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
      alphas=alphas_current
      pref=8d0*pi*alphas
      call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
      blo = ans(0)
      call get_Js(snlo(j,r), JsJR)
      i12_old = Ic
      Ic = Ic + pref * Cb_l * rho_ji_l * JsJR * blo
      call i12_plot_add_%(isec)d_%(jsec)d(2,Ic-i12_old,pb,underlying_leg_pdgs)
      i12_old = Isc
      Isc = Isc + pref * (2d0*C_l(j)-Ca) * C_l(j) * JsJR * blo
      call i12_plot_add_%(isec)d_%(jsec)d(3,Isc-i12_old,pb,underlying_leg_pdgs)
      call get_Jhc(j, snlo(j,r), JhcJJR)
      i12_old = Isc
      Isc = Isc - pref * C_l(j)*JhcJJR * blo
      call i12_plot_add_%(isec)d_%(jsec)d(3,Isc-i12_old,pb,underlying_leg_pdgs)
c
 23   call phase_space_CS_inv(i,j,r,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
      if(xjCS1.eq.0d0)goto 998
      if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 24
      call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
      alphas=alphas_current
      pref=8d0*pi*alphas
      call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
      blo = ans(0)
      call get_Js(snlo(i,r), JsIR)
      i12_old = Ic
      Ic = Ic - pref * Cb_l * rho_ij_l * JsIR * blo
      call i12_plot_add_%(isec)d_%(jsec)d(2,Ic-i12_old,pb,underlying_leg_pdgs)
c
 24   call phase_space_CS_inv(j,i,r,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
      if(xjCS1.eq.0d0)goto 998
      if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 25
      call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
      alphas=alphas_current
      pref=8d0*pi*alphas
      call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
      blo = ans(0)
      call get_Js(snlo(j,r), JsJR)
      i12_old = Ic
      Ic = Ic - pref * Cb_l * rho_ji_l * JsJR * blo
      call i12_plot_add_%(isec)d_%(jsec)d(2,Ic-i12_old,pb,underlying_leg_pdgs)
c
 25   continue
c     all Isc pieces above have a pre-factor different from the one
c     below: rescale them, also if the mapped Born below is cut
      Isc = Isc / (-C_l(j))
      call phase_space_CS_inv(i,j,r,p,pb,nexternal,leg_pdgs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
      if(xjCS1.eq.0d0)goto 998
      if(docut(pb,nexternal-1,underlying_leg_pdgs,0))goto 26
      call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
      alphas=alphas_current
      pref=8d0*pi*alphas
      call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
      blo = ans(0)
      call get_Jhc(i, snlo(i,r), JhcIIR)
      call get_Jhc(j, snlo(j,r), JhcJJR)
      i12_old = Ic
      Ic = Ic - pref * (JhcIIR+JhcJJR) * blo
      call i12_plot_add_%(isec)d_%(jsec)d(2,Ic-i12_old,pb,underlying_leg_pdgs)
      i12_old = Isc
      Isc = Isc + pref * JhcIIR * blo
      call i12_plot_add_%(isec)d_%(jsec)d(4,Isc-i12_old,pb,underlying_leg_pdgs)
 26   continue
c
c      if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.5) then
c        write(77,*)'ee -> >2j is not implemented yet'
c        write(77,*)'r prime contribution missing'
c      endif
c
      sij=snlo(i,j)
      sir=snlo(i,r)
      sjr=snlo(j,r)
      x=sjr/(sir+sjr)
      Pgq = Cf*(2d0*x/(1d0-x) + (1d0-x))
      Pgq_sc = Cf*(2d0*x/(1d0-x))
c
      call get_wc_nlo(isec,jsec,r)
c     (pref, with alpha_s at the scale of each mapping, is already in
c     the terms above)
      Ic  = -Pgq/sij * Ic * Wc_nlo
      Isc =  Pgq_sc/sij * Isc * 1d0

c     mapping [ijr']
      do k=1,nexternal
        if(.not.isnloqcdparton(k)) cycle
        if(k.ne.i.and.k.ne.j)then
          if(size(leg_pdgs_%(NNLO_RV_proc_str)s).le.6)then
            call phase_space_CS_inv(i,j,k,p,pb,nexternal,leg_PDGs_%(NNLO_RV_proc_str)s,xjCS1,mapped_labels(:,i,j))
            if(xjCS1.eq.0d0)goto 998
            if(docut(pb,nexternal-1,underlying_leg_pdgs,0))cycle
            call set_mur_from_momenta(pb,nexternal-1,underlying_leg_pdgs)
            alphas=alphas_current
            pref=8d0*pi*alphas
            call %(proc_prefix_S_RV_g)s_me_accessor_hook(pb,hel,alphas,ans)
            blo = ans(0)
            call get_JK1hc(i,j,k,snlo,JK1hc,ierr)
            if(ierr.ne.0)return
            JhcKKRPP = alphas/2d0/pi * JK1hc
            i12_old = Ic
            Ic  = Ic  + pref*Pgq/sij*JhcKKRPP*blo*Wc_nlo
            call i12_plot_add_%(isec)d_%(jsec)d(5,Ic-i12_old,pb,underlying_leg_pdgs)
            i12_old = Isc
            Isc = Isc + pref*Pgq_sc/sij*JhcKKRPP*blo
            call i12_plot_add_%(isec)d_%(jsec)d(6,Isc-i12_old,pb,underlying_leg_pdgs)
          else
            write(*,*) "ee --> >2j is not implemented"
            goto 999
          endif
        endif
      enddo
c
c     FINAL RESULT: eq. (4.46)
c
      call get_ws_nlo(isec,jsec)
      I12NNLO = Is*Ws_nlo + Ic - Isc
c     Torino to ML conversion factor (gamma[1-eps] -> exp[ eps eulergamma]),
c     as in I1: zeta2/2 times the double pole (each histogram fill above
c     includes it for its term)
      I12NNLO(0) = I12NNLO(0) + pi**2/12d0 * I12NNLO(-2)
c     histograms: the weight of each recorded term in I12NNLO(0)
      call i12_plot_weights_%(isec)d_%(jsec)d(Ws_nlo,-Pgq/sij*Wc_nlo,-Pgq_sc/sij/(-C_l(j)),-Pgq_sc/sij)
c
      if(abs(I12NNLO(0)).ge.huge(1d0).or.isnan(I12NNLO(0)))then
         write(77,*)'Exception caught in int_counter_I12_NNLO',I12NNLO(0)
         goto 999
      endif

      return
c     a mapping failed (zero jacobian: negative mapped energy, or massive
c     mapping out of range): the point fails, as in the local counterterms
 998  write(77,*)'Zero jacobian of a mapping in int_counter_I12_NNLO'
 999  ierr=1
      return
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


c     Scale variations and histograms of I12: each term added to Is, Ic,
c     Isc is recorded with the (n+1)-body kinematics pb of its mapping,
c     as its weights at all the scales (sv_wgts_log2: the logs of muR of
c     the finite part are given by the poles of the term); at the end of
c     int_counter_I12_NNLO its weight in I12NNLO(0) is computed, and the
c     RV integrand fills them (i12_fill), as the counterevents of KRV.
c     tag 1: Is (times Ws_nlo); 2: Ic before its normalisation; 3: Isc
c     before the division by -C_l(j); 4: Isc between the division and its
c     normalisation; 5, 6: Ic, Isc after their normalisation.
      subroutine i12_plot_reset_%(isec)d_%(jsec)d()
      implicit none
      include 'coupl.inc'
      include 'math.inc'
      include 'nexternal.inc'
      integer i12_maxev
      parameter(i12_maxev=2000)
      integer i12_nev,i12_tag(i12_maxev),i12_pdg(nexternal-1,i12_maxev)
      double precision i12_w(sv_maxwgt,i12_maxev),i12_p(0:3,nexternal-1,i12_maxev)
      common/c_i12_plot/i12_p,i12_w,i12_nev,i12_tag,i12_pdg
      i12_nev=0
      return
      end

      subroutine i12_plot_add_%(isec)d_%(jsec)d(tag,val,pb,pdgs)
c     val: Laurent coefficients of the term. The finite part includes the
c     conversion factor of the final result (see I12NNLO(0))
      implicit none
      include 'coupl.inc'
      include 'math.inc'
      include 'nexternal.inc'
      include 'qcd_power.inc'
      integer tag,pdgs(nexternal-1),k
      double precision val(-2:0),pb(0:3,nexternal-1)
      integer i12_maxev
      parameter(i12_maxev=2000)
      integer i12_nev,i12_tag(i12_maxev),i12_pdg(nexternal-1,i12_maxev)
      double precision i12_w(sv_maxwgt,i12_maxev),i12_p(0:3,nexternal-1,i12_maxev)
      common/c_i12_plot/i12_p,i12_w,i12_nev,i12_tag,i12_pdg
      if(all(val.eq.0d0))return
      if(i12_nev.ge.i12_maxev)then
         write(77,*)'i12_plot_add: too many terms, histograms of I12 incomplete'
         return
      endif
      i12_nev=i12_nev+1
      i12_tag(i12_nev)=tag
      i12_w(:,i12_nev)=0d0
      call sv_wgts_log2(val(0)+pi**2/12d0*val(-2),val(-1),val(-2)/2d0,born_qcd_power+2,i12_w(1,i12_nev))
      do k=1,nexternal-1
         i12_pdg(k,i12_nev)=pdgs(k)
      enddo
      i12_p(:,:,i12_nev)=pb(:,:)
      return
      end

      subroutine i12_plot_weights_%(isec)d_%(jsec)d(c1,c2,c3,c4)
c     weight in I12NNLO(0) of each recorded term (see above)
      implicit none
      include 'coupl.inc'
      include 'math.inc'
      include 'nexternal.inc'
      double precision c1,c2,c3,c4,c(6)
      integer n
      integer i12_maxev
      parameter(i12_maxev=2000)
      integer i12_nev,i12_tag(i12_maxev),i12_pdg(nexternal-1,i12_maxev)
      double precision i12_w(sv_maxwgt,i12_maxev),i12_p(0:3,nexternal-1,i12_maxev)
      common/c_i12_plot/i12_p,i12_w,i12_nev,i12_tag,i12_pdg
c     I12NNLO = Is*Ws_nlo + Ic - Isc: c1 = Ws_nlo, c2 = the normalisation
c     of Ic, c3 and c4 = minus the normalisations of Isc (before and
c     after the division by -C_l(j))
      c(1)=c1
      c(2)=c2
      c(3)=c3
      c(4)=c4
      c(5)=1d0
      c(6)=-1d0
      do n=1,i12_nev
         i12_w(:,n)=c(i12_tag(n))*i12_w(:,n)
      enddo
      return
      end

      subroutine i12_fill_%(isec)d_%(jsec)d(scale,wgt)
c     add the terms of I12, with weight scale*(weight in I12NNLO(0)), to
c     the scale variations of the current point, and plot them (times
c     wgt)
      implicit none
      include 'coupl.inc'
      include 'math.inc'
      include 'nexternal.inc'
      double precision scale,wgt,wgts(sv_maxwgt),sb(nexternal-1,nexternal-1)
      integer n,ierr
      logical doplot
      common/cdoplot/doplot
      integer i12_maxev
      parameter(i12_maxev=2000)
      integer i12_nev,i12_tag(i12_maxev),i12_pdg(nexternal-1,i12_maxev)
      double precision i12_w(sv_maxwgt,i12_maxev),i12_p(0:3,nexternal-1,i12_maxev)
      common/c_i12_plot/i12_p,i12_w,i12_nev,i12_tag,i12_pdg
      do n=1,i12_nev
         wgts=scale*i12_w(:,n)
         call sv_add_wgts(wgts)
         if(.not.doplot)cycle
         call invariants_from_p(i12_p(0,1,n),nexternal-1,sb,ierr)
c        (should not happen: the mappings of I12 are checked)
         if(ierr.ne.0)then
            write(77,*)'i12_fill: invariants failed, term not plotted'
            cycle
         endif
         wgts=wgts*wgt
         call analysis_fill(i12_p(0,1,n),sb,nexternal-1,i12_pdg(1,n),wgts)
      enddo
      return
      end
