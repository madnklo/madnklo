      program driver_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d
      implicit none
      include 'nexternal.inc'
      include 'leg_PDGs.inc'
      INCLUDE 'coupl.inc'
      INCLUDE 'input.inc'
      INCLUDE 'run.inc'
      INCLUDE 'cuts.inc'
      include 'colored_partons.inc'
      INCLUDE 'ngraphs_%(UBgraphs)s.inc'
      integer mxdim
      parameter(mxdim=30)
      integer ndim,i,j,idum
      double precision s_had
      integer iu,iu1,iu7,iu8,iu9
      common/cdim/ndim
      double precision int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d
      double precision err_rr,res_rr
      external int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d
      common/ciunitNLO/iu8
      integer order
      logical doplot
      common/cdoplot/doplot
      double precision rescale_plot_RR
      character*100 line
      integer nitRRth,nclRRth,nitRR,nclRR
      integer nitRRth0,nclRRth0,nclRR0,nclRRth1,nclRR1
      integer iseed
      common /to_seed/iseed
      integer sector_seed
      external sector_seed
      double precision CSpow(2)
      common/cCSpow/CSpow
      integer, dimension(4) :: secs=(/%(isec)d,%(jsec)d,%(c3p)d,%(d3p)d/)
      COMMON/iterations/NITRR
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
      double precision sum_rr,sum_err_rr
c      double precision sum_err_rr_a,err_rr_a(N_MAX_CG)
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
      integer ntested_rr,ntest_rr
      parameter(ntest_rr=20)
      common/c_tests_RR/ntested_rr
      INCLUDE 'all_sector_list.inc'
c
      nfail=0
      sum_rr=0d0
      sum_err_rr=0d0
      res_rr=0d0
      err_rr=0d0
c
      call SETPARA('param_card.dat')
      call SETRUN('run_card.dat')
c
c     read inputs
      region=0d0
      order=1
c     random seed: iseed of the run_card combined with the process and
c     the sector (vegas.f), so that all sectors are statistically
c     independent
      idum = -sector_seed(iseed,nexternal,leg_pdgs,4,secs)
c     RR only: sample y = x**2 in phase_space_CS and phase_space_K1
c     (default y = x). RR - K behaves as 1/sqrt(y) for y -> 0, so that
c     its variance is log divergent with y = x. CSpow is set here, and
c     not in CSmapping.f, in order not to alter the RV and NLO sampling
      CSpow(2)=2d0
      s_had = (EBEAM(1)+EBEAM(2))**2
      NITRRTH = NITERS_RR_GRID
      NCLRRTH = max(1,int(NPOINTS_RR_GRID/dble(lensectors)))
      NITRR = NITERS_RR
      NCLRR = max(1,int(NPOINTS_RR/dble(lensectors)))
c     TODO: understand muR input fixed/dyn scale
c
c     initialise physics parameters and set sector parametrisation
      iu1=44
      iu=55
      iu7=77
      iu8=88
      iu9=99
c
c     phase-space dimension, same for all contributions to this folder
      ndim=3*(nexternal-2)-4
      do i=1,2
         if(ISNNLOQCDPARTON(i)) ndim = ndim + 1
      enddo
      do i=1,ndim
         region(i)=0d0
         region(i+ndim)=1d0
      enddo
c
c     test-only mode: './sector_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d --test_only'
c     only runs the IR-limit tests of the first ntest_rr points passing
c     the cuts (testRR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.log), as at the start of a normal
c     run, without integration
      test_only=.false.
      do iarg=1,command_argument_count()
         call get_command_argument(iarg,arg)
         if(trim(arg).eq.'--test_only')test_only=.true.
      enddo
      if(test_only)then
         open(unit=iu8,file='testRR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.log')
         open(unit=iu7,file='failures_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d_test.log',status='replace')
         ich=1
         doplot=.false.
         failure_stage='test'
         ntested_rr=0
         do i=1,100000
            do j=1,ndim
               xtest(j)=ran2(idum)
            enddo
            wtest=1d0
            ftest=int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d(xtest,wtest)
            if(ntested_rr.ge.ntest_rr)exit
         enddo
         close(iu8)
         close(iu7)
         write(*,*)'Test only:',ntested_rr,' points with IR limits',' written to testRR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.log'
         stop
      endif
c
c     phases: with --warmup, only the warm-up of the grid, whose state is
c     written to warmup_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.dat (write_warmup in
c     vegas.f); with --main, only the main run, from that state and with
c     the calls per iteration of main_calls_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.dat,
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
c      call histo_init
c     (one weight per scale choice: renormalisation-scale variations by
c     reweighting, see ren_scale.f)
c     no loops here: no quadruple-precision couplings
      call tree_couplings_only()
      call sv_init()
      call sv_weights_info(nwgt,weights_info,100)
      call analysis_begin(nwgt,weights_info)
      open(unit=iu1,file='integration_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.log',position=fpos)
      open(unit=iu7,file='failures_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.log',status=fst,position=fpos,action='write')
      open(unit=iu8,file='testRR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.log',position=fpos)
      open(unit=iu9,file='chan_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.log',position=fpos)
      if(do_main)open(unit=iu,file='results_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.log')
      line='=================================================='
      if(do_warm)write(iu9,*)' Double-real contribution '
c      write(iu,*)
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
         write(*,*)'Double-real %(isec)d%(jsec)d%(c3p)d%(d3p)d warmup for channel',ich
         write(iu1,*)
         write(iu1,*)'============================='
         write(iu1,*)' DOUBLE-REAL_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d WARMUP, CHANNEL',ich
         write(iu1,*)'============================='
         doplot=.false.
         failure_stage='warmup'
         ncalls_w=0d0
         ncalls1=0
         s_main(1)=0d0
         call cpu_time(t_w0)
         do itw=1,max(nitRRth,1)
            init=1
            if(itw.eq.1)init=0
            call vegas(region,ndim,int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d,init,nclRRth,1,nprn,res_rr,err_rr,chi2a,acc,xi,it,ndo,si,swgt,schi)
            s_it=err_rr*dsqrt(rcalls)
            if(.not.(s_it.ge.0d0.and.s_it.lt.huge(1d0)))s_it=0d0
            if(itw.gt.max(nitRRth,1)/2)s_main(1)=s_main(1)+s_it/dble(max(nitRRth,1)-max(nitRRth,1)/2)
            ncalls_w=ncalls_w+rcalls
            if(itw.eq.1)then
               ncalls1=nint(rcalls)
               if(nitRRth.gt.1)call cpu_time(t_w0)
            endif
            write(iu9,*)'RR%(isec)d%(jsec)d%(c3p)d%(d3p)d warmup: channel, itn, calls, sd/point = ',ich,itw,nclRRth,s_it
         enddo
         call cpu_time(t_w1)
         if(nitRRth.le.1)ncalls1=0
         cpu_call=(t_w1-t_w0)/max(ncalls_w-ncalls1,1d0)
         ndo_w(1)=ndo
         if(.not.do_main)then
            call write_warmup('RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d',1,ndim,nclRR,nitRR,ncalls_w,cpu_call,s_main,ndo_w,xi)
            close(iu1)
            if(nfail.gt.0)write(iu7,*)'Total ierr failures in the warm-up: ',nfail
            close(iu7)
            close(iu8)
            close(iu9)
            stop
         endif
         else
            call read_warmup('RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d',1,ndim,nclRR,s_main,ndo_w,xi)
            ndo=ndo_w(1)
c           the limit tests have been done in the warm-up phase
            ntested_rr=ntest_rr
         endif
c
         write(*,*)'Double-real %(isec)d%(jsec)d%(c3p)d%(d3p)d for channel',ich
         write(iu1,*)
         write(iu1,*)'============================='
         write(iu1,*)' DOUBLE-REAL_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d, CHANNEL',ich
         write(iu1,*)'============================='
         init=1
         doplot=.true.
         failure_stage='main'
         call vegas(region,ndim,int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d,init,nclRR,nitRR,nprn,res_rr,err_rr,chi2a,acc,xi,it,ndo,si,swgt,schi)
         call sv_add_channel()
         rescale_plot_RR=dble(nitRR)/min(dble(nitRR),dble(it))
         sum_rr = sum_rr + res_rr
         sum_err_rr = sum_err_rr + err_rr**2
         write(iu9,*)' sigma RR%(isec)d_%(jsec)d%(c3p)d_%(d3p)d [pb], channel',ich,' = ',res_rr,' +-',err_rr
         write(iu9,*)
c
         write(*,*)'...done'
c
c     finalise histograms and output files
      call analysis_end(1d0,'plot_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.dat')
      sum_err_rr = dsqrt(sum_err_rr)
c      call histo_final('plot_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.dat', rescale_plot_RR)
c      write(iu,*)
c      write(iu,*)' '//line
c      write(iu,*)
      write(iu,*)' sigma RR%(isec)d%(jsec)d%(c3p)d%(d3p)d [pb]  = ', sum_rr,' +-',sum_err_rr
      call sv_write_results(iu,'RR%(isec)d%(jsec)d%(c3p)d%(d3p)d',sum_rr,sum_err_rr)
c      write(iu,*)
c      write(iu,*)' '//line
c      write(iu,*)
      close(iu)
      close(iu1)
      if(nfail.gt.0)write(iu7,*)'Total ierr failures: ',nfail
      close(iu7)
      close(iu8)
      close(iu9)
c
      end
