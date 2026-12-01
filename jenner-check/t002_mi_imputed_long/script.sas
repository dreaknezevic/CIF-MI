
*************************************************************;
*** Generate competing risks data with missing event type ;

data data; do ID=1 to 400; output; end; run;

data data; set data;
 *call streaminit(12345678);
 covar = rand('bernoulli',0.5)+1;

 if covar=1 then do;   
  T1 = rand('weibull', 0.7, 11); 
  T2 = rand('weibull', 1.3, 12); 
  C = rand('weibull', 1, 7); 
 end;

 if covar=2 then do; 
  T1 = rand('weibull', 1, 11);
  T2 = rand('weibull', 1, 12);
  C = rand('weibull', 1, 7);
 end;

 years = min(T1, T2, C); 
 if years=T1 then cause_complete=1; *event of interest ;
  else if years=T2 then cause_complete=2; *competing event ;
  else if years=C then cause_complete=0; *censor ;

 * Impose approximately 30% missing onto event type ;
 if cause_complete=0 then cause=0;
  else cause = ifn(rand('Binomial',.3,1),.,cause_complete);
 
 drop T1 T2 C;
run;
***************************;
*** Calculate CIF using MI ; 
***************************;

* Multiple imputation for missing event type
   - Covariate data should be complete for events
   - In real data it is desirable to use many covariates for imputation 
     in our toy simulated data we only have one covariate ;
proc mi data=data out=mi nimpute=20 noprint;
 where cause~=0;
 class cause covar;
 var cause covar years;
 fcs discrim(cause / classeffects=include) nbiter=100; 
run;

data mi; set mi(rename=(_imputation_=n));
 keep ID n cause;
run;

* Create long dataset by imputation number ;
data patients; set data(keep=ID years covar); run;
data repeat; do n=1 to 20; output; end; run;
proc sql; create table list as select * from repeat cross join patients; quit;

data mi; merge list mi; 
 by n ID; 
 if cause=. then cause=0;
run;

proc datasets noprint; 
 delete patients repeat list; 
run; quit;
