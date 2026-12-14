## The paper's Simon RDM_ViSi written directly in current DMC2 (no saved EMC2 object or archived spec is read).
## Source: the Codex compatibility review of 14 December 2026 (build_current_simon.R there), unchanged below this header.
## Checked there against the archived specification: same parameter names, subject order, contrasts, constants,
## pre-transform and prior; participant log-likelihoods identical to the migrated archived model at 10,878 fixed
## parameter values (README.md, "Current-DMC2 route"; evidence/README.md). Usage:
##   source("walkthrough/simon/current/build_current_simon.R"); emc <- build_current_simon(dat)
## Design notes:
##   lR = latent response (the accumulator); lM = it matches the colour (RS), iM = it matches the position (IS).
##   ad = (-1/2, 1/2) on (FALSE, TRUE): v_lMd, v_iMd are match minus mismatch on log rate; s uses -ad, so s_iMd is
##   mismatch minus match on log s, the diffusion coefficient (within-trial noise; the RDM has no between-trial rate
##   variability), so a negative s_iMd means more noise for the accumulator the position matches. s = 0 fixes the base
##   log s (s = 1); A = -Inf makes the RDM start point fixed (A = 0).
##   pre_transform exp on v_iMd: the sampled v_iMd is the log of the iM rate effect, so that effect is positive.
## Review prototype: express the paper's Simon RDM_ViSi directly in current DMC2.
## Requires the analysed Simon data. No legacy fit/specification object or fitting call.
build_current_simon <- function(dat,n_chains=6,rt_resolution=1/60) {
  stopifnot(all(c('subjects','rt','RS','IS','R') %in% names(dat)))
  ad<-matrix(c(-.5,.5),ncol=1,dimnames=list(NULL,'d'))
  contrasts<-list(B=list(lR=ad,iM=-ad),v=list(lM=ad,iM=ad),s=list(lM=-ad,iM=-ad))
  des<-DMC2::design(data=dat,model=DMC2::RDM,
    matchfun=function(d)d$RS==d$lR,
    functions=list(iM=function(d)factor(d$IS==d$lR),
                   CI=function(d)factor(d$RS==d$IS,labels=c('incong','cong')),
                   CIR=function(d)factor(d$RS!=d$IS,labels=c('cong','incong'))),
    formula=list(B~lR,v~lM+iM,s~lM+iM,t0~1,A~1),
    contrasts=contrasts,constants=c(s=0,A=-Inf),
    pre_transform=list(func=c(v_iMd='exp')),report_p_vector=FALSE)
  ## Same sampled-scale population prior as the archived specification: N(0,I), v=2,A=.3.
  pr<-DMC2::prior(des,type='standard',pmean=0,psd=1,v=2,A=.3)
  DMC2::make_emc(dat,des,type='standard',prior_list=pr,n_chains=n_chains,rt_resolution=rt_resolution)
}
