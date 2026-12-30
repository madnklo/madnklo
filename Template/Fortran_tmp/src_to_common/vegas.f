C
C OpenMP  MXDIM=15 
C
C Must be compiled with the additional flag -omp on True64
C in order to use OpenMP features.
C The number of threads/processors is specified in the calling c-shell
C script (The input script) with:
C setenv OMP_NUM_THREADS n where n is the number of cpu's to be used
C
 
      SUBROUTINE vegas(region,ndim,fxn,init,ncall,itmx,nprn,tgral,sd,
     *  chi2a,acc,xi,it,ndo,si,swgt,schi)
      IMPLICIT NONE
Cc ho aggiunto acc
      integer mxdim
      parameter(mxdim=30)
      INTEGER init,itmx,ncall,ndim,nprn,ndmx,ncall_eff
      DOUBLE PRECISION tgral,chi2a,sd,acc,region(2*ndim),fxn,alph,tiny
      PARAMETER (alph=1.5,ndmx=50,tiny=1.d-30)
C      PARAMETER (ALPH=1.5,NDMX=100,TINY=1.e-30)
      EXTERNAL fxn
CU    USES fxn,ran2,rebin
      INTEGER i,idum,it,j,k,mds,nd,ndo,ng,npg,ia(mxdim),kg(mxdim)
      DOUBLE PRECISION rcalls,dv2g,dxg,f,f2,f2b,fb,rc,ti,tsi,wgt,xjac,xn,xnd,xo,
     *d(ndmx,mxdim),di(ndmx,mxdim),dt(mxdim),dx(mxdim),r(ndmx),x(mxdim),
     *xi(ndmx,mxdim),xin(ndmx),ran2
      DOUBLE PRECISION schi,si,swgt,resl,standdevl
*6
c      COMMON/abresl/resl(10),standdevl(10)
*6end
      COMMON/abchia/rcalls
      COMMON/abstat/ncall_eff
      INTEGER nevent,nflevts
      COMMON/phaiflav/nevent,nflevts

*for PHASE
      INTEGER ionesh
      COMMON/phaones/ionesh
      COMMON/rand/idum
*6
      INTEGER ivegasstop
      COMMON /phavestop/ivegasstop
*6end
*
      INTEGER ntotcells,naux,nlabel,nlocal
c     all the ncall calls are used: npg points in each supercell, plus
c     one in nrem = ncall-npg*ntotcells of them (npc points in the
c     current supercell), the estimates of each supercell with its own
c     number of points (wfac, tfac: 1 when npc = npg)
      INTEGER nrem,npc
      INTEGER*8 ilo,ihi
      DOUBLE PRECISION rstrat,wfac,tfac
      DOUBLE PRECISION sigma_sq_inv
      DOUBLE PRECISION ran_numb(mxdim)

      double precision HwU_values(2),sd_prev
      integer itlast
      logical doplot
      common/cdoplot/doplot
      integer ich
      common/comich/ich
c     How the iterations are combined, for all the contributions.
c     plain_average = .true. (default, see vegas_init): equal weights,
c     error sqrt(sum sigma**2)/it. plain_average = .false.: weights
c     1/sigma**2, as in the original vegas. When rare points have large
c     weights (subtracted real emission), the iterations that contain
c     them have large errors and count less, so that the average with
c     1/sigma**2 is biased; the one with equal weights is not
      logical plain_average
      common/cplain_average/plain_average
      double precision pl_sum,pl_var

      DATA mds/1/           ! mds =  1 importance sampling only
                            ! mds = -1 importance + stratified sampling
      SAVE




      
      IF(init.LE.0)THEN     ! Normal entry. Start from scratch
        mds=1
        ndo=1
C**
        it=1
C**
        DO 11 j=1,ndim
          xi(1,j)=1.d0     ! Initialization of variables passed to rebin
   11   CONTINUE            ! The actual values are totally irrelevant
      ENDIF   ! End IF (init.LE.0)
      
      
      IF (init.LE.1)THEN    ! Enter here to inherit grid but not results
        si=0.d0
        swgt=0.d0
        schi=0.d0
        pl_sum=0.d0
        pl_var=0.d0
c     renormalisation-scale variations (ren_scale.f): reset results
        call sv_vegas_reset()
C**
        it=1
C**
      ENDIF    ! End IF (init.LE.1)

      IF (init.LE.2)THEN    ! Enter here to inherit grid and results
        nd=ndmx             ! nd = number of elementary cell in the grid
        ! they are grouped ndmx/ng at a time for generating points
        ! but they are kept separated for grid refinements (di(i,j) and 
                     ! possibly d(i,j) run on nd values per dimension) 
        ng=1         ! ng = number of supercells in each dimension
        IF(mds.NE.0)THEN
          ng=int((ncall/2.d0+0.25d0)**(1.d0/ndim))
          mds=1
c          IF((2*ng-ndmx).ge.0)then
c            mds=-1
c            naux=ng/ndmx+1
c            nd=ng/naux
c            ng=naux*nd
c          ENDIF
        ENDIF
        ntotcells=ng**ndim            ! total number of supercells
        npg=max(ncall/ntotcells,2)    ! number of points per supercell
        rstrat=npg*ntotcells          
                       ! calls with npg points in every supercell
        nrem=max(ncall-npg*ntotcells,0)
                       ! supercells with one more point
        rcalls=rstrat+nrem
                       ! total number of effective calls per iteration
        dxg=1.d0/ng
        dv2g=(rstrat*dxg**ndim)**2/npg/npg/(npg-1.d0)
        xnd=nd
        dxg=dxg*xnd                   ! number of cells per supercell
        xjac=1.d0/rstrat

        DO 12 j=1,ndim
          dx(j)=region(j+ndim)-region(j)
          xjac=xjac*dx(j)
   12   CONTINUE

        IF(nd.NE.ndo)THEN   !  Do binning if necessary
c protect ionesh from redefining the grid

          if (ionesh.eq.1) then
            print*, '   '
            print*,' *************ERROR***********'
            print*, 'nd.ne ndo in wvegas!'
            stop
          endif
          

          DO 13 i=1,nd
            r(i)=1.d0
   13     CONTINUE
          DO 14 j=1,ndim
            CALL rebin(ndo/xnd,nd,r,xin,xi(1,j))
                              ! here all cells are created equal
   14     CONTINUE
          ndo=nd
        ENDIF
        IF(nprn.GE.0) WRITE(44,200) ndim,rcalls,it,itmx
      ENDIF    ! ENF IF (init.LE.2)
      
      DO 28 it=it,itmx          ! Main iteration loop
*6
c        IF(it.GE.2.AND.acc*abs(tgral).ge.sd) RETURN
*6end
        ti=0.d0
        tsi=0.d0
        DO 16 j=1,ndim
          kg(j)=1
          DO 15 i=1,nd
            d(i,j)=0.d0
            di(i,j)=0.d0
   15     CONTINUE
   16   CONTINUE

c for oneshot a cell is chosen at random and 
c   the function is evaluated only once

       IF (ionesh.EQ.1) THEN
          wgt=xjac
          DO  j=1,ndim
            kg(j)=int(ran2(idum)*ng+1)

            xn=(kg(j)-ran2(idum))*dxg+1.d0
            ia(j)=max(min(int(xn),ndmx),1)
            IF(ia(j).GT.1)THEN     ! xi(i,j)= upper limit of i-th cell 
                                        !  in j-th direction
              xo=xi(ia(j),j)-xi(ia(j)-1,j)
              rc=xi(ia(j)-1,j)+(xn-ia(j))*xo
            ELSE                        ! there is no xi(0,j)
              xo=xi(ia(j),j)
              rc=(xn-ia(j))*xo
            ENDIF
            x(j)=region(j)+rc*dx(j)
            wgt=wgt*xo*xnd
          END DO
          if(isnan(wgt))then
            write(*,*)'wgt=NaN, x:',x
          endif
          f=wgt*fxn(x,wgt)
c     PT against infinities
            if(abs(f).ge.huge(1d0).or.isnan(f))then
               write(*,*)'Something very bad in vegas 1'
               write(*,*)'wgt,f: ',wgt,f
               write(*,*)'x: ',x
               stop
            endif
c     end of PT against infinities
          RETURN
        ENDIF

c normal vegas continue: loop on supercells

* Return point for loop on cells 
C   10   CONTINUE
c The inner loop has been made explicit and exposed to parallelization
c
c Given ndim dimension and ng cells per dimension we have ng**ndim cells
c To identify a cell we can take a number ncell between 0 and ng**ndim-1
c and interpret it as a number in base ng with ndim digits.
c Taking ndim times the mod[ng,ncell] and then integer-dividing by ng
c (and adding one to all mod's) one gets an ndim unique vector with 
c entries between 1 and ng.
c 
!    $OMP PARALLEL DEFAULT(SHARED)
!    $OMP+         PRIVATE(NLOCAL,KG,FB,F2B,WGT,XN,IA,XO,RC,X,F,F2)
!$OMP PARALLEL DEFAULT(PRIVATE)
!$OMP+ SHARED(NG,NDIM,NPG,XJAC,IDUM,DXG,XI,REGION,XND,DX,DI,MDS,D,
!$OMP+        TI,TSI,NREM,NTOTCELLS,DV2G)

!   $OMP DO REDUCTION(+:TI,TSI)
!$OMP DO
        DO nlabel=0,ng**ndim-1
          nlocal=nlabel
          DO k=1,ndim
            kg(k)=mod(nlocal,ng)+1
            nlocal=nlocal/ng
          ENDDO   
          fb=0.d0
          f2b=0.d0
c         one more point in nrem supercells, evenly spread over the
c         labels (those where int(nlabel*nrem/ntotcells) increases).
c         A supercell with npc points has the weights times npg/npc
c         and the variance estimate times (npg-1)/(npc-1) (relative to
c         dv2g, applied at the end of the iteration)
          npc=npg
          wfac=1.d0
          tfac=1.d0
          if(nrem.gt.0)then
            ilo=(int(nlabel,8)*nrem)/ntotcells
            ihi=(int(nlabel+1,8)*nrem)/ntotcells
            if(ihi.gt.ilo)then
              npc=npg+1
              wfac=dble(npg)/dble(npc)
              tfac=1.d0/(dble(npg)*dv2g)
            endif
          endif
          DO 19 k=1,npc      ! Loop on points in a supercell
            wgt=xjac*wfac
!$OMP CRITICAL(idum_updating)
            DO j=1,ndim
              ran_numb(j)=ran2(idum)        ! Flat random variables
            ENDDO
!$OMP END CRITICAL(idum_updating)
            DO 17 j=1,ndim
             xn=(kg(j)-ran_numb(j))*dxg+1.d0  
                            ! Uniform coordinate in a supercell
              ia(j)=max(min(int(xn),ndmx),1)  
                           ! Uniform cell index: integer part of xn
              IF(ia(j).GT.1)THEN
                xo=xi(ia(j),j)-xi(ia(j)-1,j)  
                         ! width of the ia(j)-th cell in the j direction
                rc=xi(ia(j)-1,j)+(xn-ia(j))*xo 
                               ! upper of (ia(j)-1)-th cell + 
                               ! uniformdistribution  inside the cell
              ELSE
                xo=xi(ia(j),j)
                rc=(xn-ia(j))*xo
              ENDIF
* EM 10/3/03 additional check to avoid x(j)>1.d0
              rc=min(rc,1.d0)
* EMend
              x(j)=region(j)+rc*dx(j)
              wgt=wgt*xo*xnd    ! wgt includes width of cell dxg=xnd/ng
                                ! ng**(-ndmx) is in xjac
   17       CONTINUE
            if(isnan(wgt))then
              write(*,*)'wgt=NaN, x:',x
              write(*,*)'xo:',xo,'xnd: ',xnd
              write(*,*)'ia:',ia
            endif
            call sv_point_reset()
            f=wgt*fxn(x,wgt)
c     renormalisation-scale variations: accumulate this point
            call sv_vegas_point(f,wgt)
c     As in MG5_aMC: all (correlated) histogram fills made for this
c     phase-space point (event and counterevents) are added to the
c     histograms as a single point.
            if(doplot) then
!$OMP CRITICAL(hwu_points)
               call HwU_add_points
!$OMP END CRITICAL(hwu_points)
            endif
c     PT against infinities
            if(abs(f).ge.huge(1d0).or.isnan(f))then
               write(*,*)'Something very bad in vegas 2'
               write(*,*)'wgt,f: ',wgt,f
               write(*,*)'x: ',x
               stop
            endif
c     end of PT against infinities
            f2=f*f
            fb=fb+f
            f2b=f2b+f2
!$OMP CRITICAL(point_downloading)
            DO 18 j=1,ndim
              di(ia(j),j)=di(ia(j),j)+f
              IF(mds.GE.0) d(ia(j),j)=d(ia(j),j)+f2
   18       CONTINUE
!$OMP END CRITICAL(point_downloading)
   19     CONTINUE             ! end do on k=1,npc
c     Stratified variance of the histogram bins for this supercell.
c     NB: like HwU_add_points, this assumes the points of a supercell are
c     processed by a single thread (true when OpenMP is not enabled).
          if(doplot) then
!$OMP CRITICAL(hwu_points)
             call HwU_end_cell(npc)
!$OMP END CRITICAL(hwu_points)
          endif
c     renormalisation-scale variations: variance of this supercell
          call sv_vegas_end_cell(npc,tfac)
          f2b=sqrt(f2b*npc)
          f2b=(f2b-fb)*(f2b+fb)
          IF (f2b.LE.0.d0) f2b=tiny
!$OMP CRITICAL(cell_result_downloading)
          ti=ti+fb            ! ti accumulates fxn*wgt
          tsi=tsi+f2b*tfac
          ! tsi accumulates   sum(npg*(fxn*wgt)**2) - (sum(f*wgt))**2
       ! the extra factor of npg is later eliminated when multiplying by
       ! dv2g leading to the correct averages
       ! NOTICE THAT THE COMPUTATION OF ti AND tsi IS THE
       ! ONLY LINK BETWEEN THE DIFFERENT CYCLES IN THE LOOP
       ! IF ONE USES THE NEW METHOD OF DETERMINING kg(k)
          IF(mds.LT.0)THEN    ! Use stratified sampling
            DO 21 j=1,ndim
              d(ia(j),j)=d(ia(j),j)+f2b
   21       CONTINUE
          ENDIF
!$OMP END CRITICAL(cell_result_downloading)
       ENDDO   ! end do on nlabel
!$OMP END DO       
!$OMP END PARALLEL

! Compute final result for this iteration: ti already contains the 
!    average value of f*wgt
        tsi=tsi*dv2g        
c     accumulated sd before this iteration (0 at the first one), for HwU
        if(swgt.gt.0d0) then
           sd_prev=sqrt(1.d0/swgt)
        else
           sd_prev=0d0
        endif
        pl_sum=pl_sum+ti       ! for the plain average
        pl_var=pl_var+tsi
        sigma_sq_inv=1.d0/tsi  ! 1/sigma(itmx)**2
        si=si+sigma_sq_inv*ti  ! Accumulates  ti(itmx)/sigma(itmx)**2
        schi=schi+sigma_sq_inv*ti**2    
                               ! Accumulates  ti(itmx)**2/sigma(itmx)**2
        swgt=swgt+sigma_sq_inv ! Accumulates  1/sigma(itmx)**2
c     renormalisation-scale variations: combine the iterations with
c     the weights of the central value
        if(plain_average)then
           call sv_vegas_end_iter(dv2g,1.d0)
        else
           call sv_vegas_end_iter(dv2g,sigma_sq_inv)
        endif
        tgral=si/swgt
        chi2a=max((schi-si*tgral)/(it-.99d0),0.d0)
        sd=sqrt(1.d0/swgt)     ! sd= 1/sqrt(sum of 1/sigma(itmx)**2)
        if(plain_average)then
           tgral=pl_sum/it
           sd=sqrt(pl_var)/it
           chi2a=max((schi-2.d0*tgral*si+tgral**2*swgt)/(it-.99d0),0.d0)
        endif
        tsi=sqrt(tsi)          ! sd for this iteration
        IF(nprn.GE.0)THEN
C**  aggiunta di ncall_eff e sua inizializzazione dopo ogni iterazione
C**  ho modificato anche il FORMAT 201
          WRITE(44,201) it,ncall_eff,it,ti,tsi,tgral,sd,chi2a
**for pgf to write immeditely output
*          call flush(6)

          ncall_eff=0
*6
c          resl(it)=ti
c          standdevl(it)=tsi
*6end
          IF(nprn.NE.0)THEN
            DO 23 j=1,ndim
              WRITE(44,202) j,(xi(i,j),di(i,j),i=1+nprn/2,nd,nprn)
   23       CONTINUE
          ENDIF
        ENDIF

        DO 25 j=1,ndim      ! refine the grid
          xo=d(1,j)
          xn=d(2,j)
          d(1,j)=(xo+xn)/2.d0  
             ! average of (f*wgt)**2 aver the first two cells --> d(1,j)
          dt(j)=d(1,j)
          DO 24 i=2,nd-1
            rc=xo+xn
            xo=xn
            xn=d(i+1,j)
            d(i,j)=(rc+xn)/3.d0   
           ! average of (f*wgt)**2 aver the cells (i-1,i,i+1) --> d(i,j)
            dt(j)=dt(j)+d(i,j)    
       ! dt sums over the averaged cells. Notice that the sums does not 
       ! coincide with the sum over the cells before averaging
   24     CONTINUE
          d(nd,j)=(xo+xn)/2.d0    
       ! average of (f*wgt)**2 aver the last two cells --> d(nd,j)
          dt(j)=dt(j)+d(nd,j)     
   25   CONTINUE
        DO 27 j=1,ndim
          rc=0.d0
          DO 26 i=1,nd
            IF(d(i,j).lt.tiny) d(i,j)=tiny
            r(i)=((1.d0-d(i,j)/dt(j))/(log(dt(j))-log(d(i,j))))**alph    
                                           ! black magic
            rc=rc+r(i)
   26     CONTINUE
          CALL rebin(rc/xnd,nd,r,xin,xi(1,j))
   27   CONTINUE
*6
c     Histograms: same strategy as MG5_aMC. values(1) = uncertainty of
c     the total in this iteration, values(2) = accumulated uncertainty
c     before this iteration. The number of points is the actual one.
c     If vegas stops early (accuracy reached), this iteration is the
c     last one, so the channel histograms must be stored now.
        if(doplot) then
           HwU_values(1) = tsi
           HwU_values(2) = sd_prev
c          equal weights: 1/values(1) = 1, 1/values(2) = it-1
           if(plain_average)then
              HwU_values(1) = 1d0
              HwU_values(2) = 0d0
              if(it.gt.1) HwU_values(2) = 1d0/dble(it-1)
           endif
           itlast=itmx
           IF(it.GE.2.AND.acc*abs(tgral).ge.sd) itlast=it
           call HwU_accum_iter(doplot,nint(rcalls),HwU_values,it,itlast)
        endif
        IF(it.GE.2.AND.acc*abs(tgral).ge.sd) THEN
          ivegasstop=1
          RETURN
        ENDIF
*     6end
   28 CONTINUE

      RETURN
  200 FORMAT(/' input parameters for vegas:  ndim=',i3,'  ncall=',
     *f12.0/28x,'  it=',i5,'  itmx=',i5)
  201 FORMAT(/' iteration no.',i3,':',12x,'effective ncall=',i11/
     *' iteration no.',i3,': ','integral =',g14.7,'+/- ',g9.2/
     *' all iterations:   integral =',g14.7,'+/- ',g10.3,' chi**2/it'
     *'n =',g9.2)
  202 FORMAT(/' data for axis ',i2/'    X       delta i       ',
     *'   x       delta i       ','    x       delta i       ',/(1x,
     *f7.5,1x,g11.4,5x,f7.5,1x,g11.4,5x,f7.5,1x,g11.4))
      END
C  (C) Copr. 1986-92 Numerical Recipes Software #>,1')5c).

      FUNCTION ran2(idum)
      INTEGER idum,im1,im2,imm1,ia1,ia2,iq1,iq2,ir1,ir2,ntab,ndiv
      DOUBLE PRECISION ran2,am,eps,rnmx
      PARAMETER (im1=2147483563,im2=2147483399,am=1./im1,imm1=im1-1,
     *ia1=40014,ia2=40692,iq1=53668,iq2=52774,ir1=12211,ir2=3791,
     *ntab=32,ndiv=1+imm1/ntab,eps=1.2d-7,rnmx=1.-eps)
      INTEGER idum2,j,k,iv(ntab),iy
c     state of the generator in a common block (ran2_get_state,
c     ran2_set_state), initialised in block data ran2_init
      COMMON/ran2_state/idum2,iy,iv
      IF (idum.LE.0) THEN
        idum=max(-idum,1)
        idum2=idum
        DO 11 j=ntab+8,1,-1
          k=idum/iq1
          idum=ia1*(idum-k*iq1)-k*ir1
          IF (idum.LT.0) idum=idum+im1
          IF (j.LE.ntab) iv(j)=idum
   11   CONTINUE
        iy=iv(1)
      ENDIF
      k=idum/iq1
      idum=ia1*(idum-k*iq1)-k*ir1
      IF (idum.LT.0) idum=idum+im1
      k=idum2/iq2
      idum2=ia2*(idum2-k*iq2)-k*ir2
      IF (idum2.LT.0) idum2=idum2+im2
      j=1+iy/ndiv
      iy=iv(j)-idum2
      iv(j)=idum
      IF(iy.LT.1)iy=iy+imm1
      ran2=min(am*iy,rnmx)
      RETURN
      END
C  (C) Copr. 1986-92 Numerical Recipes Software #>,1')5c).


      INTEGER FUNCTION sector_seed(iseed,npart,pdgs,nsec,secs)
c     seed of ran2 for a sector: iseed of the run_card combined with the
c     process (flavours pdgs of its npart particles) and with the labels
c     secs(1:nsec) of the sector, so that all the sectors of all the
c     processes are statistically independent. The same iseed always
c     gives the same numbers. In R and RV the last label is the
c     contribution (-1: R, -2: RV), which have the same processes and
c     sectors
      IMPLICIT NONE
      INTEGER iseed,npart,nsec,pdgs(npart),secs(nsec),i
      INTEGER*8 ihash
      ihash=abs(iseed)
      DO i=1,npart
        ihash=mod(ihash*1000003_8+pdgs(i)+100,2147483562_8)
      ENDDO
      DO i=1,nsec
        ihash=mod(ihash*1000003_8+secs(i)+100,2147483562_8)
      ENDDO
      sector_seed=max(int(ihash),1)
      RETURN
      END


      SUBROUTINE write_warmup(tag,nch,ndim,ncl,nit,ncalls,cpu,s,ndo,xi)
c     NNLO drivers, --warmup: writes warmup_<tag>.dat, with the format of
c     the NLO drivers (driver_n.f, driver_npo): default calls ncl and
c     iterations nit of the main run, number of warm-up calls and CPU
c     time per call; for each channel, standard deviation per point s
c     and grid; state of the random numbers
      IMPLICIT NONE
      INTEGER mxdim,ndmx
      PARAMETER (mxdim=30,ndmx=50)
      CHARACTER*(*) tag
      INTEGER nch,ndim,ncl,nit,ndo(*),i,j,k,st(35)
      DOUBLE PRECISION ncalls,cpu,s(*),xi(ndmx,mxdim,*)
      CALL ran2_get_state(st)
      OPEN(UNIT=91,FILE='warmup_'//tag//'.dat',STATUS='replace')
      WRITE(91,*)'MADNKLO_WARMUP 1'
      WRITE(91,*)nch,ndim,ndmx,ncl,nit,ncalls,cpu
      DO i=1,nch
        WRITE(91,'(es26.17e3,i6)')s(i),ndo(i)
        WRITE(91,'(4es26.17e3)')((xi(j,k,i),j=1,ndmx),k=1,ndim)
      ENDDO
      WRITE(91,'(5i14)')st
      CLOSE(91)
      WRITE(*,*)'Warm-up written to warmup_'//tag//'.dat'
      RETURN
      END


      SUBROUTINE read_warmup(tag,nch,ndim,ncl,s,ndo,xi)
c     NNLO drivers, --main: reads warmup_<tag>.dat (see write_warmup),
c     restores the state of the random numbers, and replaces the calls
c     per iteration ncl with those of main_calls_<tag>.dat, if this file
c     exists (written by run_all.py)
      IMPLICIT NONE
      INTEGER mxdim,ndmx
      PARAMETER (mxdim=30,ndmx=50)
      CHARACTER*(*) tag
      INTEGER nch,ndim,ncl,ndo(*),i,j,k,st(35),n1,n2,n3
      DOUBLE PRECISION s(*),xi(ndmx,mxdim,*)
      OPEN(UNIT=91,FILE='warmup_'//tag//'.dat',STATUS='old')
      READ(91,*)
      READ(91,*)n1,n2,n3
      IF(n1.NE.nch.OR.n2.NE.ndim.OR.n3.NE.ndmx)THEN
        WRITE(*,*)'warmup_'//tag//'.dat does not match this executable'
        STOP 1
      ENDIF
      DO i=1,nch
        READ(91,*)s(i),ndo(i)
        READ(91,*)((xi(j,k,i),j=1,ndmx),k=1,ndim)
      ENDDO
      READ(91,*)st
      CLOSE(91)
      CALL ran2_set_state(st)
      OPEN(UNIT=91,FILE='main_calls_'//tag//'.dat',STATUS='old',ERR=11)
      READ(91,*)ncl
      CLOSE(91)
   11 CONTINUE
      RETURN
      END


      BLOCK DATA vegas_init
      LOGICAL plain_average
      COMMON/cplain_average/plain_average
      DATA plain_average/.true./
      END


      BLOCK DATA ran2_init
      INTEGER ntab
      PARAMETER (ntab=32)
      INTEGER idum2,iv(ntab),iy
      COMMON/ran2_state/idum2,iy,iv
      DATA idum2/123456789/, iv/ntab*0/, iy/0/
      END


      SUBROUTINE ran2_get_state(st)
c     full state of ran2: st(1) = idum (common rand), st(2) = idum2,
c     st(3) = iy, st(4:35) = iv
      IMPLICIT NONE
      INTEGER st(35),ntab,idum,i
      PARAMETER (ntab=32)
      INTEGER idum2,iv(ntab),iy
      COMMON/ran2_state/idum2,iy,iv
      COMMON/rand/idum
      st(1)=idum
      st(2)=idum2
      st(3)=iy
      DO i=1,ntab
        st(3+i)=iv(i)
      ENDDO
      RETURN
      END


      SUBROUTINE ran2_set_state(st)
      IMPLICIT NONE
      INTEGER st(35),ntab,idum,i
      PARAMETER (ntab=32)
      INTEGER idum2,iv(ntab),iy
      COMMON/ran2_state/idum2,iy,iv
      COMMON/rand/idum
      idum=st(1)
      idum2=st(2)
      iy=st(3)
      DO i=1,ntab
        iv(i)=st(3+i)
      ENDDO
      RETURN
      END


      SUBROUTINE rebin(rc,nd,r,xin,xi)
      INTEGER nd
      DOUBLE PRECISION rc,r(*),xi(*),xin(*)
C xin is purely internal to rebin. It enters the call to rebin in order to
C be an assumed dimension array
C rc is the sum of all bin height divided by the numer of bins = content of one new bin
C r is the distribution which has to be flattened
C xi is the array of the upper bounds of each cell which is recreated anew each time 
      INTEGER i,k
      DOUBLE PRECISION dr,xn,xo
      k=0
      xn=0.d0
      dr=0.d0
      DO 11 i=1,nd-1
    1   IF(rc.GT.dr)THEN
          k=k+1
          dr=dr+r(k)
          xo=xn
          xn=xi(k)
          GOTO 1
        ENDIF
        dr=dr-rc
        xin(i)=xn-(xn-xo)*dr/r(k)
   11 CONTINUE
      DO 12 i=1,nd-1
        xi(i)=xin(i)
   12 CONTINUE
      xi(nd)=1.d0
      RETURN
      END
C  (C) Copr. 1986-92 Numerical Recipes Software #>,1')5c).



* EM additional random number routines are needed if random numbers
* have to be generated in the full program OUTSIDE of VEGAS ( e.g for the
* overall azimuthal angle of an event) in order to avoid conflict between
* threads when using more than one processor

      SUBROUTINE random (r)
      IMPLICIT NONE
      DOUBLE PRECISION r
      INTEGER m, a, c
      PARAMETER (M = 259200, A = 7141, C = 54773)
      INTEGER n
      SAVE n
      DATA n /0/
      n = mod(n*a+c,m)
      r = dble (n) / dble (m)
      END


      FUNCTION rnd_1()
      IMPLICIT NONE
      DOUBLE PRECISION rnd_1
      INTEGER m, a, c
      PARAMETER (M = 259200, A = 7141, C = 54773)
      INTEGER n
      SAVE n
      DATA n /0/
      n = mod(n*a+c,m)
      rnd_1 = dble (n) / dble (m)
      END
