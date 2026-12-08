*q2.5;
proc format ;
   value TREATMENTFmt 0='Control'
                1='Treatment';
   value QUANTITYFmt 0='Low'
                1='High';
run;
data LTT;
   input TREATMENT QUANTITY COUNT;
   datalines;
0 0  77
0 1  23
1 0  81
1 1  19
;

proc freq data=LTT order=data;
   format TREATMENT TREATMENTFmt. QUANTITY QUANTITYFmt.;
   tables TREATMENT*QUANTITY / chisq;
   weight COUNT;
run;

