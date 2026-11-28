/* sas/crosscheck.sas
   Re-analyze the trial in results/one_trial.csv (written by R/04_crosscheck.R) in SAS
   and compare with results/crosscheck_R_values.csv.
   Works in SAS OnDemand for Academics (free): upload the project folder, set the path below,
   and run the whole file. In SAS Studio, right-click the folder > Properties to copy its path. */

%let root = /home/your_user_id/win-ratio-simulation;   /* <-- change this */

proc import datafile="&root/results/one_trial.csv" out=trial dbms=csv replace;
  getnames=yes;
run;

/* Time to first event: hospitalization, or death if it came first */
data trial;
  set trial;
  first_event = (d_hosp = 1 or (d_death = 1 and y_death <= y_hosp));
run;

/* 1. Log-rank tests: compare the chi-square with R */
title "Log-rank test: death";
proc lifetest data=trial notable;
  time y_death*d_death(0);
  strata trt / test=logrank;
run;

title "Log-rank test: time to first event";
proc lifetest data=trial notable;
  time y_hosp*first_event(0);
  strata trt / test=logrank;
run;

/* 2. Cox model for death: hazard ratio for treatment vs. control (Efron ties, as in R) */
title "Cox model: death";
proc phreg data=trial;
  model y_death*d_death(0) = trt / ties=efron risklimits;
run;

/* 3. Win ratio: compare every treated patient with every control patient.
      Death decides first; if death does not decide the pair, hospitalization does. */
title "Win ratio from all treated-control pairs";
proc sql;
  create table pairs as
  select t.id as id_trt, c.id as id_ctrl,
         case
           when c.d_death = 1 and c.y_death < t.y_death then  1   /* control died first */
           when t.d_death = 1 and t.y_death < c.y_death then -1   /* treated died first */
           when c.d_hosp  = 1 and c.y_hosp  < t.y_hosp  then  1   /* control hospitalized first */
           when t.d_hosp  = 1 and t.y_hosp  < c.y_hosp  then -1   /* treated hospitalized first */
           else 0
         end as score
  from trial(where=(trt = 1)) as t, trial(where=(trt = 0)) as c;

  select sum(score =  1) as wins,
         sum(score = -1) as losses,
         sum(score =  0) as ties,
         calculated wins / calculated losses as win_ratio format=10.6
  from pairs;
quit;
title;
