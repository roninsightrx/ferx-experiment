$PROBLEM 1-compartment oral absorption PK model
$INPUT ID TIME AMT DV EVID MDV DROP RATE
$DATA /work/data.csv IGNORE=@
$SUBROUTINES ADVAN2 TRANS2

$PK
  TVCL = THETA(1)
  TVV  = THETA(2)
  TVKA = THETA(3)
  CL   = TVCL * EXP(ETA(1))
  V    = TVV  * EXP(ETA(2))
  KA   = TVKA * EXP(ETA(3))
  S2   = V

$ERROR
  IPRED = F
  IRES  = DV - IPRED
  IF (IPRED.GT.0) THEN
    IWRE = IRES / (IPRED * SQRT(SIGMA(1,1)))
  ELSE
    IWRE = 0
  ENDIF
  Y     = IPRED * (1 + EPS(1))

$THETA
  (0.1, 7.5, 100)    ; TVCL
  (1.0, 75.0, 500)    ; TVV
  (0.01, 1.05, 50)    ; TVKA

$OMEGA
  0.135               ; ETA_CL
  0.135               ; ETA_V
  0.225               ; ETA_KA

$SIGMA
  0.06                ; proportional error variance

$ESTIMATION METHOD=1 MAXEVAL=9999 PRINT=5 NOABORT SIGDIGITS=3
$COVARIANCE
$TABLE ID TIME DV PRED IPRED CWRES IWRE ETA1 ETA2 ETA3
       NOPRINT ONEHEADER FILE=sdtab
