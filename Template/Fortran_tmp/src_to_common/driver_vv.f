      program driver_n_body
      implicit none
      include 'nexternal.inc'
      INCLUDE 'coupl.inc'
      INCLUDE 'input.inc'
      INCLUDE 'run.inc'
      INCLUDE 'cuts.inc'
      INCLUDE 'colored_partons.inc'
      INCLUDE 'ngraphs.inc'
      integer nchan,n_born_channels
      external n_born_channels
      integer mxdim
      parameter(mxdim=30)
      integer ndim,i,j,idum
      double precision s_had
      integer iu,iu1,iu2,iu7,iu8
      common/cdim/ndim
      double precision int_double_virtual
      double precision res_VV,err_VV
      external int_double_virtual
      integer order
      logical doplot
      common/cdoplot/doplot
      double precision rescale_plot_VV
      character*100 line
      integer nitVVth,nclVVth,nitVV,nclVV
      integer iseed
      common /to_seed/iseed
      common/iterations/nitVV
c
c     vegas declarations
      integer ndmx,nprn,ndo,init,it
      parameter (ndmx=50,nprn=0)
      double precision chi2a,acc,si,swgt,schi
      double precision region(2*mxdim),xi(ndmx,mxdim)
      parameter(acc=1d-10)
      common/rand/idum
c
      integer ich
      common/comich/ich
      integer nfail
      character*8 failure_stage
      common/cfailure_count/nfail
      common/cfailure_stage/failure_stage
      double precision sum_vv,sum_err_vv
      double precision xi_ch(ndmx,mxdim,N_MAX_CG)
      integer ndo_ch(N_MAX_CG),ncl_ch(N_MAX_CG),nclw_ch(N_MAX_CG)
      integer k,itw,nflw
      double precision s_ch(N_MAX_CG),s_prev(N_MAX_CG),s_mn(N_MAX_CG)
      double precision sum_s
      double precision rcalls
      common/abchia/rcalls
      integer nwgt
      character*80 weights_info(100)
c     test-only mode (command-line argument --test_only)
      logical test_only
c     warm-up and main phases (--warmup, --main)
      logical do_warm,do_main
      character*6 fpos
      character*7 fst
      double precision ncalls_w,cpu_call,t_w0,t_w1
      character*40 arg
      integer iarg
      double precision xtest(mxdim),wtest,ftest,ran2
      external ran2
      integer ntested_vv,ntest_vv
      parameter(ntest_vv=20)
      common/c_test_poles_VV/ntested_vv
c
      nfail=0
      sum_vv=0d0
      sum_err_vv=0d0
      res_vv=0d0
      err_vv=0d0
c
      call SETPARA('param_card.dat')
      call SETRUN('run_card.dat')
c
c     read inputs
      region=0d0
      order=0
      idum = -max(abs(iseed),1)
      s_had = (EBEAM(1)+EBEAM(2))**2
      NITVVTH = NITERS_VV_GRID
      NCLVVTH = NPOINTS_VV_GRID
      NITVV = NITERS_VV
      NCLVV = NPOINTS_VV
c     TODO: understand muR input fixed/dyn scale
c
c     initialise physics parameters
      iu1=44
      iu2=50
      iu=55
      iu7=77
      iu8=88
c
c     phase-space dimension, same for all contributions to this folder
      ndim=3*(nexternal-2)-4
      do i=1,2
         if(ISLOQCDPARTON(i)) ndim = ndim + 1
      enddo
      do i=1,ndim
         region(i)=0d0
         region(i+ndim)=1d0
      enddo
c
c     test-only mode: './double_virtual --test_only' only runs the pole
c     test of VV+I2+IRV on the first ntest_vv points passing the cuts
c     (test_poles_VV.log), as at the start of a normal run, without
c     integration
      test_only=.false.
      do iarg=1,command_argument_count()
         call get_command_argument(iarg,arg)
         if(trim(arg).eq.'--test_only')test_only=.true.
      enddo
      if(test_only)then
         open(unit=iu2,file='test_poles_VV.log')
         open(unit=iu7,file='failures_VV_test.log',status='replace')
         ich=1
         doplot=.false.
         failure_stage='test'
         ntested_vv=0
         do i=1,100000
            do j=1,ndim
               xtest(j)=ran2(idum)
            enddo
            wtest=1d0
            ftest=int_double_virtual(xtest,wtest)
            if(ntested_vv.ge.ntest_vv)exit
         enddo
         close(iu2)
         close(iu7)
         write(*,*)'Test only:',ntested_vv,
     &        ' points with VV+I2+IRV poles written to test_poles_VV.log'
         stop
      endif
c
c     phases: with --warmup, only the warm-up of the grids, whose state
c     is written to warmup_VV.dat (write_warmup in vegas.f); with
c     --main, only the main runs, from that state and with the calls per
c     iteration of main_calls_VV.dat, written by run_all.py, which
c     shares the calls among all the processes of the contribution
c     (optimal for the total error at fixed CPU time). Without
c     arguments, both, with the default calls: the result is the same as
c     --warmup followed by --main with these calls
      do_warm=.true.
      do_main=.true.
      do iarg=1,command_argument_count()
         call get_command_argument(iarg,arg)
         if(trim(arg).eq.'--warmup')do_main=.false.
         if(trim(arg).eq.'--main')do_warm=.false.
      enddo
      fpos='rewind'
      if(.not.do_warm)fpos='append'
      fst='replace'
      if(.not.do_warm)fst='unknown'
c
c     initialise histograms and open output files
c     (one weight per scale choice: renormalisation-scale variations by
c     reweighting, see ren_scale.f)
      call sv_init()
      call sv_weights_info(nwgt,weights_info,100)
      call analysis_begin(nwgt,weights_info)
      open(unit=iu1,file='integration_VV.log',position=fpos)
      open(unit=iu2,file='test_poles_VV.log',position=fpos)
      open(unit=iu7,file='failures_VV.log',status=fst,
     &     position=fpos,action='write')
      open(unit=iu8 ,file='VV_chan.log',position=fpos)
      if(do_main)open(unit=iu ,file='results_VV.log')
      line='=================================================='
c
c     channels: the phase-space configurations (configs.f), each
c     integrating VV times its multi-channel weight (born_chan_weight),
c     as for the Born (driver_n.f) and the virtual (driver_v.f).
c     Warm-up, iteration by iteration over all the channels: each
c     channel runs one vegas iteration on its own grid (flat at the
c     first one), which refines the grid; its standard deviation per
c     point on that grid, s = (error of the iteration)*sqrt(calls), is
c     measured. The npoints_VV_grid calls of an iteration are shared
c     equally at the first one, then in proportion to s of the
c     previous one (optimal for the total error), at least
c     max(1000,npoints_VV_grid/(10 nchan)) each, so that every channel
c     stays measured.
c     Main runs: the npoints_VV calls are shared in proportion to s
c     averaged over the last two warm-up iterations, at least
c     max(1000,npoints_VV/(10 nchan)) each; each main run continues on
c     the grid of its warm-up.
      nchan=n_born_channels()
      if(do_warm)then
      ncalls_w=0d0
      call cpu_time(t_w0)
      nflw=max(1000,nclVVth/(10*nchan))
      do ich=1,nchan
         nclw_ch(ich)=max(1000,nclVVth/nchan)
         s_ch(ich)=0d0
         s_prev(ich)=0d0
      enddo
      do itw=1,max(nitVVth,1)
         do ich=1,nchan
            if(itw.eq.1)then
               init=0
            else
               do k=1,ndim
                  do j=1,ndmx
                     xi(j,k)=xi_ch(j,k,ich)
                  enddo
               enddo
               ndo=ndo_ch(ich)
               init=1
            endif
            if(itw.eq.1)then
               write(iu1,*)
               write(iu1,*)'============================='
               write(iu1,*)' VV WARMUP, CHANNEL',ich
               write(iu1,*)'============================='
            endif
            doplot=.false.
            failure_stage='warmup'
            call vegas(region,ndim,int_double_virtual,init,nclw_ch(ich),
     &      1,nprn,res_vv,err_vv,chi2a,acc,xi,it,ndo,si,swgt,schi)
            do k=1,ndim
               do j=1,ndmx
                  xi_ch(j,k,ich)=xi(j,k)
               enddo
            enddo
            ndo_ch(ich)=ndo
            ncalls_w=ncalls_w+rcalls
            s_prev(ich)=s_ch(ich)
            s_ch(ich)=err_vv*dsqrt(rcalls)
            if(.not.(s_ch(ich).ge.0d0.and.s_ch(ich).lt.huge(1d0)))
     &           s_ch(ich)=0d0
            write(iu8,*)'VV warmup: channel, itn, calls, sd/point = ',
     &           ich,itw,nclw_ch(ich),s_ch(ich)
         enddo
c        calls of the next warm-up iteration
         sum_s=0d0
         do ich=1,nchan
            sum_s=sum_s+s_ch(ich)
         enddo
         if(nchan.gt.1.and.sum_s.gt.0d0)then
            do ich=1,nchan
               nclw_ch(ich)=max(nflw,nint(nclVVth*s_ch(ich)/sum_s))
            enddo
         endif
      enddo
      do ich=1,nchan
         s_mn(ich)=s_ch(ich)
         if(nitVVth.ge.2)s_mn(ich)=0.5d0*(s_ch(ich)+s_prev(ich))
      enddo
      call cpu_time(t_w1)
      cpu_call=(t_w1-t_w0)/max(ncalls_w,1d0)
      if(.not.do_main)then
         call write_warmup('VV',nchan,ndim,nclVV,nitVV,ncalls_w,
     &        cpu_call,s_mn,ndo_ch,xi_ch)
         close(iu1)
         close(iu2)
         if(nfail.gt.0)write(iu7,*)
     &        'Total ierr failures in the warm-up: ',nfail
         close(iu7)
         close(iu8)
         stop
      endif
      else
         call read_warmup('VV',nchan,ndim,nclVV,s_mn,ndo_ch,xi_ch)
c        the pole test has been done in the warm-up phase
         ntested_vv=ntest_vv
      endif
c     calls per iteration of the main runs
      sum_s=0d0
      do ich=1,nchan
         sum_s=sum_s+s_mn(ich)
      enddo
      do ich=1,nchan
         if(nchan.eq.1)then
            ncl_ch(ich)=nclVV
         elseif(sum_s.gt.0d0)then
            ncl_ch(ich)=max(1000,nclVV/(10*nchan),
     &           nint(nclVV*s_mn(ich)/sum_s))
         else
            ncl_ch(ich)=max(1000,nclVV/nchan)
         endif
      enddo
c
c     main runs, on the grids of the warm-ups
      do ich=1,nchan
         do k=1,ndim
            do j=1,ndmx
               xi(j,k)=xi_ch(j,k,ich)
            enddo
         enddo
         ndo=ndo_ch(ich)
         write(*,*)'VV for channel',ich
         write(iu1,*)
         write(iu1,*)'============================='
         write(iu1,*)' VV, CHANNEL',ich
         write(iu1,*)'============================='
         init=1
         doplot=.true.
         failure_stage='main'
         call vegas(region,ndim,int_double_virtual,init,ncl_ch(ich),
     &        nitVV,nprn,res_vv,err_vv,chi2a,acc,xi,it,ndo,si,swgt,schi)
         call sv_add_channel()
         write(iu8,*)'VV: channel, itns, calls = ',ich,nitVV,ncl_ch(ich)
         rescale_plot_VV=dble(nitVV)/min(dble(nitVV),dble(it))
         sum_vv = sum_vv + res_vv
         sum_err_vv = sum_err_vv + err_vv**2
         write(iu8,*)' sigma VV [pb], channel',ich,' = ',
     &   res_vv,' +-',err_vv
         write(iu8,*)
         write(*,*)'...done'
      enddo
c
c     finalise histograms and output files
      call analysis_end(1d0,'plot_VV.dat')
      sum_err_vv = dsqrt(sum_err_vv)
      write(iu,*)' sigma VV [pb]  = ',sum_vv,' +-',sum_err_vv
      call sv_write_results(iu,'VV',sum_vv,sum_err_vv)
      close(iu)
      close(iu1)
      close(iu2)
      if(nfail.gt.0)write(iu7,*)'Total ierr failures: ',nfail
      close(iu7)
      close(iu8)
c
      end
