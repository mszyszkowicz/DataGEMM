/* Simulated -2 log L values for the best model at tau=0.1 and tau=0.2.
   The tau comparison is the one in SCHIF.sas, before and after the change. */

%macro pick(wc_a=, wc_b=);
  %put CASE tau0.1=&wc_a. tau0.2=&wc_b.;

  /* as written in SCHIF.sas */
  %if &wc_a.<=low_wc_b. %then %do; %let before=0.1; %end;
  %else %do; %let before=0.2; %end;

  /* with the second value referenced and compared as a number */
  %if %sysevalf(&wc_a.<=&wc_b.) %then %do; %let after=0.1; %end;
  %else %do; %let after=0.2; %end;

  %put RESULT tau_before=&before. tau_after=&after.;
%mend pick;

%pick(wc_a=5210.44, wc_b=5188.07);
%pick(wc_a=5210.44, wc_b=5225.91);
%pick(wc_a=18342.7, wc_b=18301.25);
