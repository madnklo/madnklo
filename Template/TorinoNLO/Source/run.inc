c**************************************************************
c    run.inc 
c**************************************************************
c
c     Scales
c
      real*8          scale,scalefact,ellissextonfact,alpsfact
      logical         fixed_ren_scale,fixed_fac_scale,fixed_couplings,hmult
      integer         ickkw,nhmult,dynamical_scale_choice
      common/to_scale/scale,scalefact,ellissextonfact,alpsfact,fixed_ren_scale,
     $                fixed_fac_scale,fixed_couplings,ickkw,nhmult,hmult,
     $                dynamical_scale_choice

c    Integrators parameters
      real * 8 req_acc_fo
      integer npoints_fo_grid,npoints_fo,niters_fo_grid,niters_fo
      common/integ_param/req_acc_fo,npoints_fo_grid,npoints_fo,
     $			niters_fo_grid,niters_fo
      integer npoints_b_grid,niters_b_grid,npoints_b,niters_b
      integer npoints_v_grid,niters_v_grid,npoints_v,niters_v
      integer npoints_r_grid,niters_r_grid,npoints_r,niters_r
      integer npoints_vv_grid,niters_vv_grid,npoints_vv,niters_vv
      integer npoints_rv_grid,niters_rv_grid,npoints_rv,niters_rv
      integer npoints_rr_grid,niters_rr_grid,npoints_rr,niters_rr
      common/torino_integ_b/npoints_b_grid,niters_b_grid,
     $                       npoints_b,niters_b
      common/torino_integ_v/npoints_v_grid,niters_v_grid,
     $                       npoints_v,niters_v
c     integrated counterterms of the virtual (I + J + C): number of their
c     phase-space points per loop point (1: integrated with the loop)
      integer n_vc_folds
      common/torino_integ_vc/n_vc_folds
      common/torino_integ_r/npoints_r_grid,niters_r_grid,
     $                       npoints_r,niters_r
      common/torino_integ_vv/npoints_vv_grid,niters_vv_grid,
     $                        npoints_vv,niters_vv
      common/torino_integ_rv/npoints_rv_grid,niters_rv_grid,
     $                        npoints_rv,niters_rv
      common/torino_integ_rr/npoints_rr_grid,niters_rr_grid,
     $                        npoints_rr,niters_rr
c
c New stuff for scales (NLO)
c

c Same as fixed_ren_scale and fixed_fac_scale, for Ellis-Sexton scale
      logical fixed_QES_scale
      common/cfxQES/fixed_QES_scale

c Ratios of current values of scales over their reference values. The
c latter may be fixed or dynamic
      double precision muR_over_ref,muF1_over_ref,muF2_over_ref,
     #                 QES_over_ref,muF_over_ref
      common/cscales_fact/muR_over_ref,muF1_over_ref,muF2_over_ref,
     #                    QES_over_ref,muF_over_ref

c Values of fixed reference scales, to be given in input
      double precision muR_ref_fixed,muF1_ref_fixed,
     #                 muF2_ref_fixed,QES_ref_fixed,muF_ref_fixed
      common/cscales_fixed_values/muR_ref_fixed,muF1_ref_fixed,
     #                 muF2_ref_fixed,QES_ref_fixed,muF_ref_fixed

c Values of the current scales squared. The information is partly
c redundant with that of common block /to_scale/
      double precision muR2_current,muF12_current,
     #                 muF22_current,QES2_current
      common/cscales_current_values/muR2_current,muF12_current,
     #                              muF22_current,QES2_current

c Re-scale of the shower starting scale
      double precision shower_scale_factor
      common/cshower_scale_factor/shower_scale_factor
c
c     Collider
c
      integer                                        lpp(2)
      double precision    ebeam(2), xbk(2),q2fact(2)
      common/to_collider/ ebeam   , xbk   ,q2fact,   lpp
c
c     BW treatment
c      
      double precision bwcutoff
      common/to_bwcutoff/ bwcutoff
c
c     Sudakov grid file name
c
      character*130 issgridfile
      common/to_sgridfile/issgridfile
c
c     kT/pT scheme for xqcut, clustering according to channel
c
      integer ktscheme
      logical chcluster,pdfwgt
      common/to_cluster/ktscheme,chcluster,pdfwgt

c
c     Shower MonteCarlo
c     
      character*10 shower_mc
      common /cMonteCarloType/shower_mc
c
c     Reweight info
c
      logical do_rwgt_scale, do_rwgt_pdf, store_rwgt_info
      integer pdf_set_min, pdf_set_max
      double precision rw_Fscale_down, rw_Fscale_up, rw_Rscale_down, rw_Rscale_up
      common/to_rwgt/ do_rwgt_scale, rw_Fscale_down, rw_Fscale_up, rw_Rscale_down, rw_Rscale_up,
     # do_rwgt_pdf, pdf_set_min, pdf_set_max,
     # store_rwgt_info 
c
c    For FO run (with lhe type of analysis
c
      double precision FO_LHE_weight_ratio
      common /FO_ANALYSIS_LHW/FO_LHE_weight_ratio
c
c     Histograms (HwU.f): half-width of the bin-smearing kernel, in
c     units of the bin width (run_card hwu_smear, 0 = no smearing)
c
      double precision hwu_smear
      common /to_hwu_smear/hwu_smear
c
c     Running of alpha_s without PDFs (run_card alphas_nloop: number of
c     loops; alphas_nf: 0 = flavours of the model, 5 = always 5), see
c     setrun.f and alphaS.f
c
      integer alphas_nloop,alphas_nf
      common /to_alphas_running/alphas_nloop,alphas_nf
c
c     NLO real (R) integration: channel decomposition (run_card
c     channel_decomposition, channel_delta)
c
      logical channel_decomposition
      double precision channel_delta
      common /to_nlo_channels/channel_decomposition,channel_delta
