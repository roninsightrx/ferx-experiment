$PROBLEM 2-compartment IV bolus PK model
$INPUT ID TIME AMT DV EVID MDV CMT RATE
$DATA /work/data.csv IGNORE=@
$SUBROUTINES ADVAN3 TRANS4

$PK
  TVCL = THETA(1)
  TVV1 = THETA(2)
  TVQ  = THETA(3)
  TVV2 = THETA(4)
  CL   = TVCL * EXP(ETA(1))
  V1   = TVV1 * EXP(ETA(2))
  Q    = TVQ  * EXP(ETA(3))
  V2   = TVV2 * EXP(ETA(4))
  S1   = V1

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
  (1.0, 30.0, 500)    ; TVV1
  (0.01, 4.5, 100)    ; TVQ
  (1.0, 60.0, 500)    ; TVV2

$OMEGA
  0.135               ; ETA_CL
  0.135               ; ETA_V1
  0.135               ; ETA_Q
  0.135               ; ETA_V2

$SIGMA
  0.06                ; proportional error variance

$ESTIMATION METHOD=1 MAXEVAL=9999 PRINT=5 NOABORT SIGDIGITS=3
$COVARIANCE
$TABLE ID TIME DV PRED IPRED CWRES IWRE ETA1 ETA2 ETA3 ETA4
       NOPRINT ONEHEADER FILE=sdtab
