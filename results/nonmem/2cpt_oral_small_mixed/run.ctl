$PROBLEM 2-compartment oral absorption PK model
$INPUT ID TIME AMT DV EVID MDV DROP RATE
$DATA /work/data.csv IGNORE=@
$SUBROUTINES ADVAN4 TRANS4

$PK
  TVCL = THETA(1)
  TVV1 = THETA(2)
  TVQ  = THETA(3)
  TVV2 = THETA(4)
  TVKA = THETA(5)
  CL   = TVCL * EXP(ETA(1))
  V2   = TVV1 * EXP(ETA(2))
  Q    = TVQ  * EXP(ETA(3))
  V3   = TVV2 * EXP(ETA(4))
  KA   = TVKA * EXP(ETA(5))
  S2   = V2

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
  (0.01, 1.05, 50)    ; TVKA

$OMEGA
  0.135               ; ETA_CL
  0.135               ; ETA_V1
  0.135               ; ETA_Q
  0.135               ; ETA_V2
  0.225               ; ETA_KA

$SIGMA
  0.06                ; proportional error variance

$ESTIMATION METHOD=1 MAXEVAL=9999 PRINT=5 NOABORT SIGDIGITS=3
$COVARIANCE
$TABLE ID TIME DV PRED IPRED CWRES IWRE ETA1 ETA2 ETA3 ETA4 ETA5
       NOPRINT ONEHEADER FILE=sdtab
