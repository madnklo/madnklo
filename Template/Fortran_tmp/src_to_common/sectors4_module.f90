module sectors4_module
  implicit none
  integer, public :: n_ext
  double precision, public, parameter :: alpha_mod=2d0
  double precision, public, parameter :: alpha_mod_bar=1d0
  double precision, public :: W_NNLO, WSS_NNLO, WCC_NNLO, WSS_CC_NNLO, WSC_IKL_NNLO, WSC_KIJ_NNLO, WSS_SC_IKL_NNLO, WSS_SC_KIJ_NNLO
  double precision, public :: WSC_CC_IJK_NNLO, WSC_CC_KIJ_NNLO, WSS_SC_CC_IJK_NNLO, WSS_SC_CC_KIJ_NNLO, WCC_IJKL_NNLO
  double precision, public :: WSC_IKL_CC_IJKL_NNLO, WSC_KIJ_CC_IJKL_NNLO, WSS_CC_IJKL_NNLO
  double precision, public :: Wbar_NLO, WS_NLO, WSbar_NLO, WC_NLO, WCbar_NLO, WS12_NLO
  double precision, allocatable, dimension(:,:), public :: p_mod,xs_mod
  double precision, allocatable, dimension(:,:), public :: w,w_m,sig2,hatsig2
  double precision, allocatable, dimension(:,:,:,:), public :: sigNNLO,hatsigNNLO
  public :: get_sigNNLO, get_hatsigNNLO, get_W_NNLO, get_WSS_NNLO, get_WCC_NNLO, get_WSS_CC_NNLO
  public :: get_WSC_IKL_NNLO, get_WSC_KIJ_NNLO, get_WSS_SC_IKL_NNLO, get_WSS_SC_KIJ_NNLO, get_WSC_CC_IJK_NNLO, get_WSC_CC_KIJ_NNLO
  public :: get_WSS_SC_CC_IJK_NNLO, get_WSS_SC_CC_KIJ_NNLO, get_WCC_IJKL_NNLO, get_WSC_IKL_CC_IJKL_NNLO, get_WSC_KIJ_CC_IJKL_NNLO
  public :: get_w, get_w_mutual, get_sig2, get_Wbar_NLO, get_WS_NLO, get_WSbar_NLO, get_WC_NLO, get_WCbar_NLO, get_WS12_NLO
  public :: get_WSS_CC_IJKL_NNLO
  private

contains

  subroutine get_sigNNLO(xs_in,n_ext_in)
    implicit none
    ! global
    include 'nexternal.inc'
    integer :: n_ext_in
    double precision, dimension (n_ext_in,n_ext_in) :: xs_in
    ! local
    integer :: i,j,k,l,del_jk
    double precision :: ei,ej,ek
    double precision :: wij, wik, wjk, wkl

    ! set global module variables
    n_ext=n_ext_in
    if (.not.allocated(xs_mod)) allocate(xs_mod(n_ext,n_ext))
    if (.not.allocated(sig2)) allocate(sig2(3:n_ext,3:n_ext))
    if (.not.allocated(sigNNLO)) allocate(sigNNLO(3:n_ext,3:n_ext,3:n_ext,3:n_ext))
    xs_mod=xs_in
    ! calculate 2-index and 4-index sigma
    sig2=0d0
    sigNNLO=0d0
    do i=3,n_ext
       do j=3,n_ext
          if(i.eq.j)cycle
          if( (xs_mod(i,1)+xs_mod(i,2))*(xs_mod(j,1)+xs_mod(j,2))*xs_mod(i,j)*xs_mod(1,2).ne.0d0 ) then
             ei=(xs_mod(i,1)+xs_mod(i,2))/xs_mod(1,2)
             wij=xs_mod(1,2)*xs_mod(i,j)/&
                  (xs_mod(i,1)+xs_mod(i,2))/(xs_mod(j,1)+xs_mod(j,2))
             sig2(i,j)=(1d0/ei/wij)**alpha_mod
          endif
          do k=3,n_ext
             if(k.eq.i)cycle
             del_jk=0
             if(j.eq.k) del_jk = 1
             do l=3,n_ext
                if(l.eq.i.or.l.eq.k)cycle
                if( (xs_mod(k,1)+xs_mod(k,2))*(xs_mod(l,1)+xs_mod(l,2))*xs_mod(k,l)*xs_mod(1,2).ne.0d0 )then
                   ek=(xs_mod(k,1)+xs_mod(k,2))/xs_mod(1,2)
                   wkl=xs_mod(1,2)*xs_mod(k,l)/&
                        (xs_mod(k,1)+xs_mod(k,2))/(xs_mod(l,1)+xs_mod(l,2))
                   sigNNLO(i,j,k,l) = sig2(i,j)*1d0/(ek+del_jk*ei)/wkl
                endif
             enddo
          enddo
       enddo
    enddo
  end subroutine get_sigNNLO

  subroutine get_hatsigNNLO(iref_in,xs_in,n_ext_in)
    implicit none
    ! global
    include 'nexternal.inc'
    integer :: n_ext_in, iref_in
    double precision, dimension (n_ext_in,n_ext_in) :: xs_in
    ! local
    integer :: i,j,k,l,r, del_jk
    double precision :: ei, ek, wij, wkl, wir, wkr

    ! set global module variables
    n_ext=n_ext_in
    if (.not.allocated(xs_mod)) allocate(xs_mod(n_ext,n_ext))
    if (.not.allocated(hatsig2)) allocate(hatsig2(3:n_ext,3:n_ext))
    if (.not.allocated(hatsigNNLO)) allocate(hatsigNNLO(3:n_ext,3:n_ext,3:n_ext,3:n_ext))
    xs_mod=xs_in
    ! calculate 2-index and 4-index hatsigma
    r = iref_in
    hatsig2=0d0
    hatsigNNLO=0d0
    do i=3,n_ext
       if(i.eq.r)cycle
       wir=xs_mod(1,2)*xs_mod(i,r)/&
            (xs_mod(i,1)+xs_mod(i,2))/(xs_mod(r,1)+xs_mod(r,2))
       do j=3,n_ext
          if(j.eq.i.or.j.eq.r)cycle
          if( (xs_mod(i,1)+xs_mod(i,2))*&
              (xs_mod(j,1)+xs_mod(j,2))*&
               xs_mod(i,j)*xs_mod(1,2).ne.0d0 ) then
             ei=(xs_mod(i,1)+xs_mod(i,2))/xs_mod(1,2)
             wij=xs_mod(1,2)*xs_mod(i,j)/&
                  (xs_mod(i,1)+xs_mod(i,2))/(xs_mod(j,1)+xs_mod(j,2))
             hatsig2(i,j)=(1d0/ei/wij/wir)**alpha_mod
          endif
          do k=3,n_ext
             if(k.eq.i.or.k.eq.r)cycle
             ek=(xs_mod(k,1)+xs_mod(k,2))/xs_mod(1,2)
             wkr=xs_mod(1,2)*xs_mod(k,r)/&
                  (xs_mod(k,1)+xs_mod(k,2))/(xs_mod(r,1)+xs_mod(r,2))
             if(k.eq.j)then
                do l=3,n_ext
                   if(l.eq.i.or.l.eq.k.or.l.eq.j.or.l.eq.r)cycle
                   if( (xs_mod(k,1)+xs_mod(k,2))*&
                        (xs_mod(l,1)+xs_mod(l,2))*&
                        xs_mod(k,l)*xs_mod(1,2).ne.0d0 ) then
                      wkl=xs_mod(1,2)*xs_mod(k,l)/&
                           (xs_mod(k,1)+xs_mod(k,2))/(xs_mod(l,1)+xs_mod(l,2))
                      hatsigNNLO(i,j,k,l) = hatsig2(i,j)/(ek*wkr+ei*wir)/wkl
                   endif
                enddo
             else
                l=j
                if( (xs_mod(k,1)+xs_mod(k,2))*&
                     (xs_mod(l,1)+xs_mod(l,2))*&
                     xs_mod(k,l)*xs_mod(1,2).ne.0d0 ) then
                   wkl=xs_mod(1,2)*xs_mod(k,l)/&
                        (xs_mod(k,1)+xs_mod(k,2))/(xs_mod(l,1)+xs_mod(l,2))
                   hatsigNNLO(i,j,k,l) = hatsig2(i,j)/(ek*wkr)/wkl
                endif
             endif
          enddo
       enddo
    enddo
  end subroutine get_hatsigNNLO

  subroutine get_W_NNLO(a,b,c,d)
    ! NNLO sector functions
     implicit none
    integer :: i,a,b,c,d,i1,i2,i3,i4
    double precision :: num,sigma
    include 'all_sector_list.inc'
    num = sigNNLO(a,b,c,d)
    sigma = 0d0
    do i=1,lensectors
       i1=all_sector_list(1,i)
       i2=all_sector_list(2,i)
       i3=all_sector_list(3,i)
       i4=all_sector_list(4,i)
       sigma = sigma + sigNNLO(i1,i2,i3,i4)
    enddo
    W_NNLO = num/sigma
  end subroutine get_W_NNLO

  subroutine get_WSS_NNLO(a,b,c,d)
    ! NNLO double-soft sector functions WSS
    implicit none
    integer :: i,a,b,c,d,ii(2),sec(4)
    double precision :: num,sigma
    include 'all_K2_sector_list.inc'
    num = sigNNLO(a,b,c,d)
    sigma = 0d0
    ii = sort2([a,c])
    do i=1,len
       sec=ss_sector_list(ii(1),ii(2),i,:)
       if(all(sec.eq.0))cycle
       sigma = sigma +  sigNNLO(sec(1),sec(2),sec(3),sec(4))
    enddo
    WSS_NNLO = num/sigma
  end subroutine get_WSS_NNLO

  subroutine get_WCC_NNLO(a,b,ic,id)
          ! NNLO double-collinear sector functions WCC
    implicit none
    integer :: i,ii(3),a,b,c,d,ic,id,sec(4)
    double precision :: num, sigma
    include 'all_K2_sector_list.inc'
    num = hatsigNNLO(a,b,ic,id)
    sigma = 0d0
    if(b.eq.ic) then
       c = id
    elseif(b.eq.id) then
       c = ic
    endif
    ii = sort3([a,b,c])
    do i=1,len
       sec=cc_sector_list(ii(1),ii(2),ii(3),i,:)
       if(all(sec.eq.0))cycle
       sigma = sigma + hatsigNNLO(sec(1),sec(2),sec(3),sec(4))
    enddo
    wcc_nnlo=num/sigma
  end subroutine get_WCC_NNLO

  subroutine get_WCC_IJKL_NNLO(a,b,c,d)
          ! NNLO double-collinear sector functions WCC
    implicit none
    integer :: i,a,b,c,d,ab(2),cd(2),key(4),sec(4)
    double precision :: num, sigma
    include 'all_K2_sector_list.inc'
    num = sigNNLO(a,b,c,d)/w_m(a,2)/w_m(c,1)
    sigma = 0d0
    ab = sort2([a,b])
    cd = sort2([c,d])
    if(ab(1).lt.cd(1))then
       key = [ab(1),ab(2),cd(1),cd(2)]
    else
       key = [cd(1),cd(2),ab(1),ab(2)]
    endif
    do i=1,len
       sec=cccc_sector_list(key(1),key(2),key(3),key(4),i,:)
       if(.not.(all(sec(1:2)==ab).or.all(sec(1:2)==cd)))cycle
       if(all(sec(1:2)==ab))then
         sigma = sigma + sigNNLO(sec(1),sec(2),sec(3),sec(4))/w_m(sec(1),2)/w_m(sec(3),1)
      elseif(all(sec(1:2)==cd))then
         sigma = sigma + sigNNLO(sec(1),sec(2),sec(3),sec(4))/w_m(sec(3),2)/w_m(sec(1),1)
       endif
    enddo
    wcc_ijkl_nnlo=num/sigma
  end subroutine get_WCC_IJKL_NNLO

  subroutine get_WSS_CC_IJKL_NNLO(a,b,c,d)
          ! NNLO double-soft double-collinear sector functions in 4p sectors:
    implicit none
    integer :: i,a,b,c,d,ab(2),cd(2),key(4),sec(4)
    double precision :: num, sigma
    include 'all_K2_sector_list.inc'
    num = sigNNLO(a,b,c,d)/w_m(a,2)/w_m(c,1)
    sigma = 0d0
    ab = sort2([a,b])
    cd = sort2([c,d])
    if(ab(1).lt.cd(1))then
       key = [ab(1),ab(2),cd(1),cd(2)]
    else
       key = [cd(1),cd(2),ab(1),ab(2)]
    endif
    do i=1,len
       sec=ss_cccc_sector_list(key(1),key(2),key(3),key(4),i,:)
       if(all(sec.eq.0))cycle
       if(all(sort2(sec(1:2))==ab))then
          sigma = sigma + sigNNLO(sec(1),sec(2),sec(3),sec(4))/w_m(sec(1),2)/w_m(sec(3),1)
       elseif(all(sort2(sec(1:2))==cd))then
          sigma = sigma + sigNNLO(sec(1),sec(2),sec(3),sec(4))/w_m(sec(3),2)/w_m(sec(1),1)
       endif
    enddo
    wss_cc_ijkl_nnlo=num/sigma
  end subroutine get_WSS_CC_IJKL_NNLO

  subroutine get_WSS_CC_NNLO(a,b,c,d)
          ! NNLO double-soft double-collinear sector functions WSSCC
    implicit none
    integer :: i,a,b,c,d,ib,ii(2),sec(4)
    double precision :: num, sigma
    include 'all_K2_sector_list.inc'
    num = hatsigNNLO(a,b,c,d)
    sigma = 0d0
    if(b.eq.c) then
       ib = b
    elseif(b.eq.d) then
       ib = c
    endif
    ii=sort2([a,ib])
    do i=1,len
       sec=ss_cc_sector_list(ii(1),ii(2),d,i,:)
       if(all(sec.eq.0))cycle
       sigma = sigma + &
            hatsigNNLO(sec(1),sec(2),sec(3),sec(4))
    enddo
    wss_cc_nnlo=num/sigma
  end subroutine get_WSS_CC_NNLO

  subroutine get_w(xs_in,n_ext_in)
    implicit none
    ! global
    integer :: n_ext_in
    double precision, dimension (n_ext_in,n_ext_in) :: xs_in
    ! local
    integer :: i,j
    ! set global module variables
    n_ext=n_ext_in
    if (.not.allocated(xs_mod)) allocate(xs_mod(n_ext,n_ext))
    if (.not.allocated(w)) allocate(w(3:n_ext,3:n_ext))
    xs_mod=xs_in
    ! calculate 2-index w
    w=0d0
    do i=3,n_ext
       do j=3,n_ext
          if(i.eq.j)cycle
          if((xs_mod(i,1)+xs_mod(i,2))*(xs_mod(j,1)+xs_mod(j,2)).ne.0d0)then
             w(i,j)=xs_mod(1,2)*xs_mod(i,j)/(xs_mod(i,1)+xs_mod(i,2))/(xs_mod(j,1)+xs_mod(j,2))
          endif
       enddo
    enddo
  end subroutine get_w

  subroutine get_w_mutual(p_in,n_ext_in,p_jb,p_kb)
    implicit none
    ! global
    integer :: n_ext_in
    double precision, dimension (0:3,n_ext_in) :: p_in
    ! local
    integer :: i,j
    double precision :: q(0:3), p_i(0:3), p_jb(0:3), p_kb(0:3), dot
    double precision :: sq, sqi, sqj, sqk, sij, sik
    ! set global module variables
    n_ext=n_ext_in
    if (.not.allocated(p_mod)) allocate(p_mod(0:3,n_ext))
    if (.not.allocated(w_m)) allocate(w_m(3:n_ext,2))
    p_mod=p_in
    q = p_in(:,1)+p_in(:,2)
    sq = dot(q,q)
    ! calculate 2-index w_mutual
    w_m = 0d0
    do i=3,n_ext
      p_i = p_in(:,i)
      sij = 2d0*dot(p_i,p_jb)
      sik = 2d0*dot(p_i,p_kb)
      sqi = 2d0*dot(q,p_i)
      sqj = 2d0*dot(q,p_jb)
      sqk = 2d0*dot(q,p_kb)
      if(sqi*sqj*sqk.ne.0d0)then
        w_m(i,1)=sq*sij/sqi/sqj
        w_m(i,2)=sq*sik/sqi/sqk
      endif
    enddo
  end subroutine get_w_mutual

  subroutine get_sig2(xs_in,alpha_in,n_ext_in)
    implicit none
    ! global
    integer :: n_ext_in
    double precision :: alpha_in
    double precision, dimension (n_ext_in,n_ext_in) :: xs_in
    ! local
    integer :: i,j
    double precision :: ei,ej,wij
    ! set global module variables
    n_ext=n_ext_in
    if (.not.allocated(xs_mod)) allocate(xs_mod(n_ext,n_ext))
    if (.not.allocated(sig2)) allocate(sig2(3:n_ext,3:n_ext))
    xs_mod=xs_in
    ! calculate 2-index sigma
    sig2=0d0
    do i=3,n_ext
       do j=3,n_ext
          if(i.eq.j)cycle
          if((xs_mod(i,1)+xs_mod(i,2))*(xs_mod(j,1)+xs_mod(j,2))*xs_mod(i,j)*xs_mod(1,2).ne.0d0)then
             ei=(xs_mod(i,1)+xs_mod(i,2))/xs_mod(1,2)
             ej=(xs_mod(j,1)+xs_mod(j,2))/xs_mod(1,2)
             wij=xs_mod(1,2)*xs_mod(i,j)/(xs_mod(i,1)+xs_mod(i,2))/(xs_mod(j,1)+xs_mod(j,2))
             sig2(i,j)=(1d0/ei/wij)**alpha_in
          endif
       enddo
    enddo
  end subroutine get_sig2

  subroutine get_Wbar_NLO(i1,i2)
    !     NLO sector functions W(i1,i2)
    implicit none
    integer :: i,j,i1,i2,sec1,sec2
    double precision :: num,sigma
    include 'all_sector_list.inc'
    num = sig2(i1,i2)
    sigma = 0d0
    j=1
    do i=1,lensectors
       sec1=bar_indices(j)
       sec2=bar_indices(j+1)
       j=j+2
       if(sec1.eq.0.and.sec2.eq.0) cycle
       sigma = sigma + sig2(sec1,sec2)
    enddo
    Wbar_NLO = num/sigma
  end subroutine get_Wbar_NLO

  subroutine get_WS_NLO(i1,i2)
    !     NLO soft sector functions WS(i1,i2) = barS_i1 W(i1,i2)
    implicit none
    integer :: i,i1,i2,sec(2)
    double precision :: num,sigma
    include 'all_K1_sector_list.inc'
    num = sig2(i1,i2)
    sigma = 0d0
    do i=1,len
       sec=s_sector_list(i1,i,:)
       if(all(sec.eq.0))cycle
       sigma = sigma + &
            sig2(sec(1),sec(2))
    enddo
    WS_NLO = num/sigma
  end subroutine get_WS_NLO

  subroutine get_WSbar_NLO(i1,i2)
    !     NLO sector functions WSbar(i1,i2)
    implicit none
    integer :: i,j,i1,i2,sec1,sec2
    double precision :: num,sigma
    include 'all_sector_list.inc'
    num = sig2(i1,i2)
    sigma = 0d0
    j=1
    do i=1,lensectors
       sec1=bar_indices(j)
       sec2=bar_indices(j+1)
       j=j+2
       if(sec1.ne.i1) cycle
       sigma = sigma + sig2(sec1,sec2)
    enddo
    WSbar_NLO = num/sigma
  end subroutine get_WSbar_NLO

  subroutine get_WC_NLO(i1,i2,i3,ir)
    !     NLO collinear sector functions WC(i1,i2) = barC_i1i2 W(i1,i2)
    implicit none
    integer :: i,i1,i2,i3,ir,sec(2)
    double precision :: num,sigma
    include 'all_K1_sector_list.inc'
    num = sig2(i1,ir)
    sigma = 0d0
    do i=1,len
       sec=c_sector_list(i1,i2,i3,i,:)
       if(all(sec.eq.0))cycle
       sigma = sigma + sig2(sec(1),sec(2))
    enddo
    WC_NLO = num/sigma
  end subroutine get_WC_NLO

  subroutine get_WCbar_NLO(i1,i2,ir)
    !     NLO sector functions WCbar(i1,i2) = barC_i1i2 Wbar(i1,i2)
    implicit none
    integer :: i,j,i1,i2,ir,sec1,sec2
    double precision :: num,sigma
    include 'all_sector_list.inc'
    num = sig2(i1,ir)
    sigma = 0d0
    j=1
    do i=1,lensectors
       sec1=bar_indices(j)
       sec2=bar_indices(j+1)
       j=j+2
       if((sec1.ne.i1.or.sec2.ne.i2).and.(sec1.ne.i2.or.sec2.ne.i1)) cycle
       sigma = sigma + sig2(sec1,ir)
    enddo
    WCbar_NLO = num/sigma
  end subroutine get_WCbar_NLO

  subroutine get_WSC_IKL_NNLO(a,b,c,d,r)
    implicit none
    integer :: a,b,c,d,r,ii(2)
    integer :: i,sec(4)
    double precision :: wr,num,sigma
    include 'all_K2_sector_list.inc'
    num = sig2(a,b)**alpha_mod*sig2(c,d)/w(c,r)
    sigma = 0d0
    ii = sort2([c,d])
    do i=1,len
       sec=sc_sector_list(a,ii(1),ii(2),i,:)
       if(all(sec.eq.0))cycle
       if(sec(1).eq.a) then
          wr=w(sec(3),r)
       else
          wr=w(sec(1),r)
       endif
       sigma = sigma + &
            sig2(sec(1),sec(2))**alpha_mod*sig2(sec(3),sec(4))/wr
    enddo
    WSC_IKL_NNLO = num/sigma
  end subroutine get_WSC_IKL_NNLO

 subroutine get_WSC_KIJ_NNLO(a,b,c,d,r)
    implicit none
    integer :: a,b,c,d,r,ii(2)
    integer :: i,sec(4)
    double precision :: wr,num,sigma
    include 'all_K2_sector_list.inc'
    num = sig2(a,b)**alpha_mod*sig2(c,d)/w(a,r)
    sigma = 0d0
    ii = sort2([a,b])
    do i=1,len
       sec=sc_sector_list(c,ii(1),ii(2),i,:)
       if(all(sec.eq.0))cycle
       if(sec(1).eq.c) then
          wr=w(sec(3),r)
       else
          wr=w(sec(1),r)
       endif
       sigma = sigma + &
            sig2(sec(1),sec(2))**alpha_mod*sig2(sec(3),sec(4))/wr
    enddo
    WSC_KIJ_NNLO = num/sigma
  end subroutine get_WSC_KIJ_NNLO

  subroutine get_WSS_SC_IKL_NNLO(a,b,c,d)
    !     NNLO double-soft soft-collinear sector functions WSS_SC(a,b,c,d)
    implicit none
    integer :: i,a,b,c,d,ic,sec(4)
    double precision :: num,sigma
    include 'all_K2_sector_list.inc'
    num = sig2(a,b)**alpha_mod*sig2(c,d)
    sigma=0d0
    if(b.eq.c) then
        ic=b
    else
        ic=c
    endif
    do i=1,len
       sec=ss_sc_sector_list(a,ic,d,i,:)
       if(all(sec.eq.0))cycle
       sigma = sigma + sig2(sec(1),sec(2))**alpha_mod*sig2(sec(3),sec(4))
    enddo
    WSS_SC_IKL_NNLO = num/sigma
  end subroutine get_WSS_SC_IKL_NNLO

  subroutine get_WSS_SC_KIJ_NNLO(a,b,c,d)
    !     NNLO double-soft soft-collinear sector functions WSS_SC(a,b,c,d)
    implicit none
    integer :: i,a,b,c,d,ic,id,sec(4)
    double precision :: num,sigma
    include 'all_K2_sector_list.inc'
    num = sig2(a,b)**alpha_mod*sig2(c,d)
    sigma=0d0
    if(b.eq.c) then
        ic=b
        id=d
    elseif(b.eq.d)then
        ic=c
        id=d
    else
        ic=c
        id=b
    endif
    do i=1,len
       sec=ss_sc_sector_list(ic,a,id,i,:)
       if(all(sec.eq.0))cycle
       sigma = sigma + sig2(sec(1),sec(2))**alpha_mod*sig2(sec(3),sec(4))
    enddo
    WSS_SC_KIJ_NNLO = num/sigma
  end subroutine get_WSS_SC_KIJ_NNLO

  subroutine get_WSC_CC_IJK_NNLO(a,b,c,d,r)
    !     NNLO soft-collinear double-collinear sector functions WSC_CC(a,b,c,d)
    implicit none
    integer :: i,a,b,c,d,r,ic,id,ii(2),sec(4)
    double precision :: num,sigma
    include 'all_K2_sector_list.inc'
    num = (sig2(a,b)/w(a,r))**alpha_mod*sig2(c,d)/w(c,r)
    if(b.eq.c) then
        ic=b
        id=d
    elseif(b.eq.d)then
        ic=d
        id=c
    endif
    sigma=0d0
    ii = sort2([ic,id])
    do i=1,len
       sec=sc_cc_sector_list(a,ii(1),ii(2),i,:)
       if(all(sec.eq.0))cycle
       sigma = sigma + (sig2(sec(1),sec(2))/w(sec(1),r))**alpha_mod*sig2(sec(3),sec(4))/w(sec(3),r)
    enddo
    WSC_CC_IJK_NNLO = num/sigma
  end subroutine get_WSC_CC_IJK_NNLO

  subroutine get_WSC_IKL_CC_IJKL_NNLO(a,b,c,d)
    ! NNLO soft-collinear double-collinear sector function in 4p sectors
    implicit none
    integer :: i,a,b,c,d,ii(2),sec(4)
    double precision :: num,sigma
    include 'all_K2_sector_list.inc'
    num = sig2(a,b)**alpha_mod*sig2(c,d)/w_m(c,1)
    sigma = 0d0
    ii = sort2([c,d])
    do i=1,len
       sec=sc_cccc_sector_list(a,b,ii(1),ii(2),i,:)
       if(all(sec.eq.0))cycle
       if(all(sec(1:2)==[a,b]))then
          sigma = sigma + sig2(sec(1),sec(2))**alpha_mod*sig2(sec(3),sec(4))/w_m(sec(3),1)
       else
          sigma = sigma + sig2(sec(1),sec(2))**alpha_mod*sig2(sec(3),sec(4))/w_m(sec(1),1)
       endif
    enddo
    WSC_IKL_CC_IJKL_NNLO = num/sigma
  end subroutine get_WSC_IKL_CC_IJKL_NNLO

  subroutine get_WSC_KIJ_CC_IJKL_NNLO(a,b,c,d)
    ! NNLO soft-collinear double-collinear sector function in 4p sectors
    implicit none
    integer :: i,a,b,c,d,ii(2),sec(4)
    double precision :: num,sigma
    include 'all_K2_sector_list.inc'
    num = sig2(a,b)**alpha_mod*sig2(c,d)/w_m(a,2)
    sigma = 0d0
    ii = sort2([a,b])
    do i=1,len
       sec=sc_cccc_sector_list(c,d,ii(1),ii(2),i,:)
       if(all(sec.eq.0))cycle
       if(all(sec(1:2)==[c,d]))then
          sigma = sigma + sig2(sec(1),sec(2))**alpha_mod*sig2(sec(3),sec(4))/w_m(sec(3),2)
       else
          sigma = sigma + sig2(sec(1),sec(2))**alpha_mod*sig2(sec(3),sec(4))/w_m(sec(1),2)
       endif
    enddo
    WSC_KIJ_CC_IJKL_NNLO = num/sigma
  end subroutine get_WSC_KIJ_CC_IJKL_NNLO

  subroutine get_WSC_CC_KIJ_NNLO(a,b,c,d,r)
    !     NNLO soft-collinear double-collinear sector functions WSC_CC(a,b,c,d)
    implicit none
    integer :: i,a,b,c,d,r,ic,id,ii(2),sec(4)
    double precision :: num,sigma
    include 'all_K2_sector_list.inc'
    num = (sig2(a,b)/w(a,r))**alpha_mod*sig2(c,d)/w(c,r)
    if(b.eq.c) then
        ic=b
        id=d
    elseif(b.eq.d)then
        ic=d
        id=c
    endif
    sigma=0d0
    ii = sort2([ic,id])
    do i=1,len
       sec=sc_cc_sector_list(ii(1),a,ii(2),i,:)
       if(all(sec.eq.0))cycle
       sigma = sigma + (sig2(sec(1),sec(2))/w(sec(1),r))**alpha_mod*sig2(sec(3),sec(4))/w(sec(3),r)
    enddo
    WSC_CC_KIJ_NNLO = num/sigma
  end subroutine get_WSC_CC_KIJ_NNLO

  subroutine get_WSS_SC_CC_IJK_NNLO(a,b,c,d,r)
    !     NNLO double-soft soft-collinear double-collinear sector functions WSS_SC_CC(a,b,c,d)
    implicit none
    integer :: i,a,b,c,d,r,ic,sec(4)
    double precision :: num,sigma
    include 'all_K2_sector_list.inc'
    num = (sig2(a,b)/w(a,r))**alpha_mod*sig2(c,d)/w(c,r)
    if(b.eq.c) then
        ic=b
    elseif(b.eq.d)then
        ic=c
    endif
    sigma=0d0
    do i=1,len
       sec=ss_sc_cc_sector_list(a,ic,d,i,:)
       if(all(sec.eq.0))cycle
       sigma = sigma + (sig2(sec(1),sec(2))/w(sec(1),r))**alpha_mod*sig2(sec(3),sec(4))/w(sec(3),r)
    enddo
    WSS_SC_CC_IJK_NNLO = num/sigma
  end subroutine get_WSS_SC_CC_IJK_NNLO

  subroutine get_WSS_SC_CC_KIJ_NNLO(a,b,c,d,r)
    !     NNLO double-soft soft-collinear double-collinear sector functions WSS_SC_CC(a,b,c,d)
    implicit none
    integer :: i,a,b,c,d,r,ic,sec(4)
    double precision :: num,sigma
    include 'all_K2_sector_list.inc'
    num = (sig2(a,b)/w(a,r))**alpha_mod*sig2(c,d)/w(c,r)
    if(b.eq.c) then
        ic=b
    elseif(b.eq.d)then
        ic=c
    endif
    sigma=0d0
    do i=1,len
       sec=ss_sc_cc_sector_list(ic,a,d,i,:)
       if(all(sec.eq.0))cycle
       sigma = sigma + (sig2(sec(1),sec(2))/w(sec(1),r))**alpha_mod*sig2(sec(3),sec(4))/w(sec(3),r)
    enddo
    WSS_SC_CC_KIJ_NNLO = num/sigma
  end subroutine get_WSS_SC_CC_KIJ_NNLO

  subroutine get_WS12_NLO(a,b,c)
    !     for K12 soft (double-soft) double-hardcollinear sector functions
    implicit none
    integer :: i,a,b,c
    double precision :: num,sigma
    num = sig2(a,b)**alpha_mod
    sigma=0d0
    sigma = sig2(a,b)**alpha_mod+sig2(a,c)**alpha_mod
    WS12_NLO = num/sigma
  end subroutine get_WS12_NLO


  subroutine swap(x,y)
  integer :: x,y,t
  t=x; x=y; y=t
  end subroutine swap

  function sort2(ii) result(jj)
    integer, intent(in) :: ii(2)
    integer :: jj(2)
    jj = ii
    if (jj(1) > jj(2)) call swap(jj(1), jj(2))
  end function sort2

  function sort3(ii) result(jj)
    integer, intent(in) :: ii(3)
    integer :: jj(3)
    jj = ii
    if (jj(1) > jj(2)) call swap(jj(1), jj(2))
    if (jj(1) > jj(3)) call swap(jj(1), jj(3))
    if (jj(2) > jj(3)) call swap(jj(2), jj(3))
  end function sort3

  function sort4(ii) result(jj)
    integer, intent(in) :: ii(4)
    integer :: jj(4)
    jj = ii
    if (jj(1) > jj(2)) call swap(jj(1), jj(2))
    if (jj(3) > jj(4)) call swap(jj(3), jj(4))
    if (jj(1) > jj(3)) call swap(jj(1), jj(3))
    if (jj(2) > jj(4)) call swap(jj(2), jj(4))
    if (jj(2) > jj(3)) call swap(jj(2), jj(3))
  end function sort4

end module sectors4_module
