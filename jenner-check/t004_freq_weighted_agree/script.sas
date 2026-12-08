*q11;
proc format ;
   value CONTROLFmt 0='Low'
                1='High';
   value POSTFmt 0='Low'
                1='High';
run;
data LTT;
   input control post COUNT;
   datalines;
0 0  70
0 1  7
1 0  11
1 1  12
;
proc freq data=LTT order=data;
   format control CONTROLFmt. post POSTFmt.;
   tables control*post / agree;
   weight COUNT;
run;
