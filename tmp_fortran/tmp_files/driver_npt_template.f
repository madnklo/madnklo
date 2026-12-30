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
      integer*8 ihash
      double precision CSpow(2)
      common/cCSpow/CSpow
      logical plain_average
      common/cplain_average/plain_average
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
      character*20 weights_info(1)
c     test-only mode (command-line argument --test_only)
      logical test_only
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
c     the sector, so that all sectors are statistically independent
      ihash=abs(iseed)
      do i=1,nexternal
         ihash=mod(ihash*1000003_8+leg_pdgs(i)+100,2147483562_8)
      enddo
      do i=1,4
         ihash=mod(ihash*1000003_8+secs(i)+100,2147483562_8)
      enddo
      idum = -max(int(ihash),1)
c     RR only: sample y = x**2 in phase_space_CS and phase_space_K1
c     (default y = x). RR - K behaves as 1/sqrt(y) for y -> 0, so that
c     its variance is log divergent with y = x. CSpow is set here, and
c     not in CSmapping.f, in order not to alter the RV and NLO sampling
      CSpow(2)=2d0
c     RR only: plain average of the vegas iterations (default: weights
c     1/sigma**2). RR - K has rare points with large weights, and the
c     weighted average is biased (by 3 per cent of the NNLO correction in
c     e+ e- > j j). See vegas.f
      plain_average=.true.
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
c     initialise histograms and open output files
c      call histo_init
      nwgt=1
      weights_info(1)='central value'
      call analysis_begin(nwgt,weights_info)
      open(unit=iu1,file='integration_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.log')
      open(unit=iu7,file='failures_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.log',status='replace',action='write')
      open(unit=iu8,file='testRR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.log')
      open(unit=iu9,file='chan_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.log')
      open(unit=iu,file='results_RR_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d.log')
      line='=================================================='
      write(iu9,*)' Double-real contribution '
c      write(iu,*)
c
c     quickly get integration error per channel so to modulate
c     number of points thrown per channel in the main loop
c      nclRRth0=max(10000,int(nclRRth/5d0))
c      nitRRth0=max(5,int(nitRRth/2d0))
c      sum_err_rr_a=0d0
c      do i=1,N_MAX_CG
c         ich=i
c         init=0
c         doplot=.false.
c         call vegas(region,ndim,int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d,init,nclRRth0,nitRRth0,nprn,res_rr,err_rr,chi2a,acc,xi,it,ndo,si,swgt,schi)
c         err_rr_a(ich) = err_rr
c         sum_err_rr_a = sum_err_rr_a + err_rr_a(ich)
c      enddo
c
c     single channel: multichannelling was removed (commit d6a8be228);
c     the integrand is not multiplied by channel weights (wgt_chan=1),
c     so a sum over channels i=1,N_MAX_CG would multiply the result
c     by the number of channels. Restore both together if needed.
         ich=1
         write(*,*)'Double-real %(isec)d%(jsec)d%(c3p)d%(d3p)d warmup for channel',ich
         write(iu1,*)
         write(iu1,*)'============================='
         write(iu1,*)' DOUBLE-REAL_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d WARMUP, CHANNEL',ich
         write(iu1,*)'============================='
         init=0
         doplot=.false.
c         nclRRth1=max(1000,int(nclRRth*err_rr_a(ich)/sum_err_rr_a))
c         call vegas(region,ndim,int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d,init,nclRRth1,nitRRth,nprn,res_rr,err_rr,chi2a,acc,xi,it,ndo,si,swgt,schi)
         failure_stage='warmup'
         call vegas(region,ndim,int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d,init,nclRRth,nitRRth,nprn,res_rr,err_rr,chi2a,acc,xi,it,ndo,si,swgt,schi)
         write(iu9,*)'RR%(isec)d%(jsec)d%(c3p)d%(d3p)d warmup:channel, itns, calls = ',ich,nitRRth,nclRRth
c
         write(*,*)'Double-real %(isec)d%(jsec)d%(c3p)d%(d3p)d for channel',ich
         write(iu1,*)
         write(iu1,*)'============================='
         write(iu1,*)' DOUBLE-REAL_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d, CHANNEL',ich
         write(iu1,*)'============================='
         init=1
         doplot=.true.
c         nclRR1=max(1000,int(nclRR*err_rr_a(ich)/sum_err_rr_a))
c         call vegas(region,ndim,int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d,init,nclRR1,nitRR,nprn,res_rr,err_rr,chi2a,acc,xi,it,ndo,si,swgt,schi)
         failure_stage='main'
         call vegas(region,ndim,int_double_real_%(isec)d_%(jsec)d_%(c3p)d_%(d3p)d,init,nclRR,nitRR,nprn,res_rr,err_rr,chi2a,acc,xi,it,ndo,si,swgt,schi)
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
