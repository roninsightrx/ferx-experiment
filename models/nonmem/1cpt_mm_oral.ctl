$PROBLEM 1-compartment oral PK with Michaelis-Menten elimination
$INPUT ID TIME AMT DV EVID MDV DROP RATE
$DATA __DATA_PATH__ IGNORE=@
$SUBROUTINES ADVAN6 TRANS1 TOL=6

$MODEL
  COMP=(DEPOT)
  COMP=(CENTRAL)

$PK
  TVVMAX = THETA(1)
  TVKM   = THETA(2)
  TVV    = THETA(3)
  TVKA   = THETA(4)
  VMAX   = TVVMAX * EXP(ETA(1))
  KM     = TVKM
  V      = TVV * EXP(ETA(2))
  KA     = TVKA
  S2     = V

$DES
  DADT(1) = -KA * A(1)
  CP      = A(2) / V
  DADT(2) = KA * A(1) - VMAX * CP / (KM + CP)

$ERROR
  CPOBS = A(2) / V
  IPRED = CPOBS
  IRES  = DV - IPRED
  IF (IPRED.GT.0) THEN
    IWRE = IRES / (IPRED * SQRT(SIGMA(1,1)))
  ELSE
    IWRE = 0
  ENDIF
  Y     = IPRED * (1 + EPS(1))

$THETA
  (0.1, 6.0, 50)     ; TVVMAX
  (0.1, 9.0, 100)     ; TVKM
  (1.0, 18.0, 200)    ; TVV
  (0.05, 2.25, 20)    ; TVKA

$OMEGA
  0.225               ; ETA_VMAX
  0.15                ; ETA_V

$SIGMA
  0.06                ; proportional error variance

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 PRINT=5 NOABORT SIGDIGITS=3
$COVARIANCE
$TABLE ID TIME DV PRED IPRED CWRES IWRE ETA1 ETA2
       NOPRINT ONEHEADER FILE=sdtab
