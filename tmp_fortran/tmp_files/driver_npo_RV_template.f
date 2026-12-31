      program driver_%(isec)d_%(jsec)d
      implicit none
      include 'nexternal.inc'
      INCLUDE 'coupl.inc'
      INCLUDE 'input.inc'
      INCLUDE 'run.inc'
      INCLUDE 'cuts.inc'
      include 'colored_partons.inc'
      include 'leg_PDGs.inc'
      INCLUDE 'ngraphs_%(UBgraphs)s.inc'
      integer mxdim
      parameter(mxdim=30)
      integer ndim,i,j,idum
      double precision s_had
      integer iu,iu1,iu7,iu8,iu81,iu9,iu0
      common/cdim/ndim
      double precision int_real_virtual_%(isec)d_%(jsec)d
      double precision err_rv,res_rv
      external int_real_virtual_%(isec)d_%(jsec)d
      common/ciunitNLO/iu8,iu81
      integer order
      logical doplot
      common/cdoplot/doplot
      double precision rescale_plot_RV
      character*100 line
      integer nitRVth,nclRVth,nitRV,nclRV
      integer nitRVth0,nclRVth0,nclRV0,nclRVth1,nclRV1
      integer iseed
      common /to_seed/iseed
      integer sector_seed
      external sector_seed
      integer, dimension(3) :: secs=(/%(isec)d,%(jsec)d,-2/)
      COMMON/iterations/NITRV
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
      double precision sum_rv,sum_err_rv
c      double precision sum_err_rv_a,err_rv_a(N_MAX_CG)
      integer nwgt
      character*80 weights_info(100)
c     test-only mode (command-line argument --test_only)
      logical test_only
c     warm-up and main phases (--warmup, --main)
      logical do_warm,do_main
      character*6 fpos
      character*7 fst
      integer itw,ncalls1,ndo_w(1)
      double precision s_it,s_main(1),ncalls_w,cpu_call,t_w0,t_w1
      double precision rcalls
      common/abchia/rcalls
      character*40 arg
      integer iarg
      double precision xtest(mxdim),wtest,ftest,ran2
      external ran2
      integer ntested_rv,ntest_rv
      parameter(ntest_rv=20)
      common/c_tests_RV/ntested_rv
      INCLUDE 'all_sector_list.inc'
c
      nfail=0
      sum_rv=0d0
      sum_err_rv=0d0
      res_rv=0d0
      err_rv=0d0
c
      call SETPARA('param_card.dat')
      call SETRUN('run_card.dat')
c
c     read inputs
      region=0d0
      order=1
c     random seed: iseed of the run_card combined with the process, the
c     sector and the contribution (vegas.f), so that all sectors are
c     statistically independent
      idum = -sector_seed(iseed,nexternal,leg_pdgs,3,secs)
      s_had = (EBEAM(1)+EBEAM(2))**2
      NITRVTH = NITERS_RV_GRID
      NCLRVTH = max(1,int(NPOINTS_RV_GRID/dble(lensectors)))
      NITRV = NITERS_RV
      NCLRV = max(1,int(NPOINTS_RV/dble(lensectors)))
c     TODO: understand muR input fixed/dyn scale
c
c     initialise physics parameters and set sector parametrisation
      iu1=44
      iu=55
      iu7=77
      iu8=88
      iu81=881
      iu9=99
      iu0=50
c
c     phase-space dimension, same for all contributions to this folder
      ndim=3*(nexternal-2)-4
      do i=1,2
         if(ISNLOQCDPARTON(i)) ndim = ndim + 1
      enddo
      do i=1,ndim
         region(i)=0d0
         region(i+ndim)=1d0
      enddo
c
c     test-only mode: './sector_%(isec)d_%(jsec)d --test_only' only runs the
c     tests of the first points, as at the start of a normal run (IR
c     limits of RV-KRV in testRV_%(isec)d_%(jsec)d.log, of I1-I12 in
c     testI1_I12_%(isec)d_%(jsec)d.log, poles of RV+I1 and KRV+I12 in
c     poles_RV_%(isec)d_%(jsec)d.log), without integration
      test_only=.false.
      do iarg=1,command_argument_count()
         call get_command_argument(iarg,arg)
         if(trim(arg).eq.'--test_only')test_only=.true.
      enddo
      if(test_only)then
         open(unit=iu8,file='testRV_%(isec)d_%(jsec)d.log')
         open(unit=iu81,file='testI1_I12_%(isec)d_%(jsec)d.log')
         open(unit=iu0,file='poles_RV_%(isec)d_%(jsec)d.log')
         open(unit=iu7,file='failures_RV_%(isec)d_%(jsec)d_test.log',status='replace')
         ich=1
         doplot=.false.
         failure_stage='test'
         ntested_rv=0
         do i=1,100000
            do j=1,ndim
               xtest(j)=ran2(idum)
            enddo
            wtest=1d0
            ftest=int_real_virtual_%(isec)d_%(jsec)d(xtest,wtest)
            if(ntested_rv.ge.ntest_rv)exit
         enddo
         close(iu8)
         close(iu81)
         close(iu0)
         close(iu7)
         write(*,*)'Test only: tests written to testRV_%(isec)d_%(jsec)d.log,',' testI1_I12_%(isec)d_%(jsec)d.log, poles_RV_%(isec)d_%(jsec)d.log'
         stop
      endif
c
c     phases: with --warmup, only the warm-up of the grid, whose state is
c     written to warmup_RV_%(isec)d_%(jsec)d.dat (write_warmup in
c     vegas.f); with --main, only the main run, from that state and with
c     the calls per iteration of main_calls_RV_%(isec)d_%(jsec)d.dat,
c     written by run_all.py, which shares the calls among all the sectors
c     of the contribution (optimal for the total error at fixed CPU
c     time). Without arguments, both, with the default calls: the result
c     is the same as --warmup followed by --main with these calls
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
c     call histo_init
c     (one weight per scale choice: renormalisation-scale variations by
c     reweighting, see ren_scale.f)
      call sv_init()
      call sv_weights_info(nwgt,weights_info,100)
      call analysis_begin(nwgt,weights_info)
      open(unit=iu1,file='integration_RV_%(isec)d_%(jsec)d.log',position=fpos)
      open(unit=iu7,file='failures_RV_%(isec)d_%(jsec)d.log',status=fst,position=fpos,action='write')
      open(unit=iu8,file='testRV_%(isec)d_%(jsec)d.log',position=fpos)
      open(unit=iu81,file='testI1_I12_%(isec)d_%(jsec)d.log',position=fpos)
      open(unit=iu9,file='chan_RV_%(isec)d_%(jsec)d.log',position=fpos)
      if(do_main)open(unit=iu,file='results_RV_%(isec)d_%(jsec)d.log')
      open(unit=iu0,file='poles_RV_%(isec)d_%(jsec)d.log',position=fpos)
      line='=================================================='
      if(do_warm)write(iu9,*)' Real-Virtual contribution '
c
c
c     single channel: multichannelling was removed (commit d6a8be228);
c     the integrand is not multiplied by channel weights (wgt_chan=1),
c     so a sum over channels i=1,N_MAX_CG would multiply the result
c     by the number of channels. Restore both together if needed.
         ich=1
         if(do_warm)then
c        warm-up, one iteration at a time on the same grid. s = (error of
c        the iteration)*sqrt(calls) is the standard deviation per point;
c        s_main is its average over the second half of the iterations.
c        CPU time per call: from the second iteration on, since the first
c        one contains the limit tests
         write(*,*)'Real Virtual %(isec)d%(jsec)d warmup for channel',ich
         write(iu1,*)
         write(iu1,*)'============================='
         write(iu1,*)' REAL_VIRTUAL_%(isec)d_%(jsec)d WARMUP, CHANNEL',ich
         write(iu1,*)'============================='
         doplot=.false.
         failure_stage='warmup'
         ncalls_w=0d0
         ncalls1=0
         s_main(1)=0d0
         call cpu_time(t_w0)
         do itw=1,max(nitRVth,1)
            init=1
            if(itw.eq.1)init=0
            call vegas(region,ndim,int_real_virtual_%(isec)d_%(jsec)d,init,nclRVth,1,nprn,res_rv,err_rv,chi2a,acc,xi,it,ndo,si,swgt,schi)
            s_it=err_rv*dsqrt(rcalls)
            if(.not.(s_it.ge.0d0.and.s_it.lt.huge(1d0)))s_it=0d0
            if(itw.gt.max(nitRVth,1)/2)s_main(1)=s_main(1)+s_it/dble(max(nitRVth,1)-max(nitRVth,1)/2)
            ncalls_w=ncalls_w+rcalls
            if(itw.eq.1)then
               ncalls1=nint(rcalls)
               if(nitRVth.gt.1)call cpu_time(t_w0)
            endif
            write(iu9,*)'RV%(isec)d%(jsec)d warmup: channel, itn, calls, sd/point = ',ich,itw,nclRVth,s_it
         enddo
         call cpu_time(t_w1)
         if(nitRVth.le.1)ncalls1=0
         cpu_call=(t_w1-t_w0)/max(ncalls_w-ncalls1,1d0)
         ndo_w(1)=ndo
         if(.not.do_main)then
            call write_warmup('RV_%(isec)d_%(jsec)d',1,ndim,nclRV,nitRV,ncalls_w,cpu_call,s_main,ndo_w,xi)
            close(iu1)
            if(nfail.gt.0)write(iu7,*)'Total ierr failures in the warm-up: ',nfail
            close(iu7)
            close(iu8)
            close(iu9)
            close(iu81)
            close(iu0)
            stop
         endif
         else
            call read_warmup('RV_%(isec)d_%(jsec)d',1,ndim,nclRV,s_main,ndo_w,xi)
            ndo=ndo_w(1)
c           the limit tests have been done in the warm-up phase
            ntested_rv=ntest_rv
         endif
c
         write(*,*)'Real Virtual %(isec)d%(jsec)d for channel',ich
         write(iu1,*)
         write(iu1,*)'============================='
         write(iu1,*)' REAL_VIRTUAL_%(isec)d_%(jsec)d, CHANNEL',ich
         write(iu1,*)'============================='
         init=1
         doplot=.true.
         failure_stage='main'
         call vegas(region,ndim,int_real_virtual_%(isec)d_%(jsec)d,init,nclRV,nitRV,nprn,res_rv,err_rv,chi2a,acc,xi,it,ndo,si,swgt,schi)
         call sv_add_channel()
         rescale_plot_RV=dble(nitRV)/min(dble(nitRV),dble(it))
         sum_rv = sum_rv + res_rv
         sum_err_rv = sum_err_rv + err_rv**2
         write(iu9,*)'RV%(isec)d%(jsec)d: channel, itns, calls = ',ich,nitRV,nclRV
         write(iu9,*)' sigma RV%(isec)d_%(jsec)d [pb], channel',ich,' = ',res_rv,' +-',err_rv
         write(iu9,*)
c
         write(*,*)'...done'
c
c     finalise histograms and output files
      call analysis_end(1d0,'plot_RV_%(isec)d_%(jsec)d.dat')
      sum_err_rv = dsqrt(sum_err_rv)
c      call histo_final('plot_RV_%(isec)d_%(jsec)d.dat',rescale_plot_RV)
c      write(iu,*)
c      write(iu,*)' '//line
c      write(iu,*)
      write(iu,*)' sigma RV%(isec)d%(jsec)d [pb]  = ',sum_rv,' +-',sum_err_rv
      call sv_write_results(iu,'RV%(isec)d%(jsec)d',sum_rv,sum_err_rv)
c      write(iu,*)
c      write(iu,*)' '//line
c      write(iu,*)
      close(iu)
      close(iu1)
      if(nfail.gt.0)write(iu7,*)'Total ierr failures: ',nfail
      close(iu7)
      close(iu8)
      close(iu81)
      close(iu9)
c
      stop
      end
