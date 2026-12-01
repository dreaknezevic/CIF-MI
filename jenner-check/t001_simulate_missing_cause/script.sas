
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

* Frequency of event type and missing ;
proc freq data=data; 
 where cause~=0;
 tables cause_complete cause / missing; 
run;

* Formats to use in display ;
proc format;
  value covar
  1="Group 1"
  2="Group 2"
 ;

 value cause 
  1="Dead of disease"
  2="Dead of other causes"
  3="Dead of unknown causes"
 ;
run;
