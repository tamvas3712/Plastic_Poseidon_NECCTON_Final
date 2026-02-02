! --- specify number of nests
    INTEGER :: NESTS
    PARAMETER (NESTS = 5)

    LOGICAL :: NESTTIME
    LOGICAL :: NORTHBOUND_F(NESTS),SOUTHBOUND_F(NESTS), &
    WESTBOUND_F(NESTS),EASTBOUND_F(NESTS)
! --- Step 1
! ---- Specify which boundaries of the fine grid model are open
    DATA  NORTHBOUND_F/.FALSE.,.FALSE., .FALSE., .TRUE.,.FALSE./
    DATA  SOUTHBOUND_F/.TRUE.,.FALSE., .TRUE., .FALSE.,.FALSE./
    DATA  WESTBOUND_F/.FALSE.,.TRUE., .FALSE., .FALSE.,.TRUE./
    DATA  EASTBOUND_F/.FALSE.,.TRUE., .FALSE., .TRUE.,.FALSE./


! --- Step 2
! ---- Specify south-north latitude and west-east longitude of fine grid model
!      Specify horizontal resolution of fine grid

    REAL :: LAT_SOUTH_F(NESTS),LAT_NORTH_F(NESTS), &
    LON_WEST_F(NESTS),LON_EAST_F(NESTS)

    DATA LAT_SOUTH_F/ 38.7, 30.4, 37.375, 35.4625,38.84075/
    DATA LAT_NORTH_F/ 41.033, 41.0, 37.591666667, 35.545833333, &
    39.12408/
    DATA LON_WEST_F / 22.533, 19.5, 22.720833333,24.0625,20.6476/
    DATA LON_EAST_F / 27.0, 30.0, 23.141666666, 24.258333333, &
    21.18511/

    REAL :: RESX_F(NESTS), RESY_F(NESTS)
    DATA RESX_F/60.,30., 240., 240., 240. /
    DATA RESY_F/60.,30., 240., 240., 240. /

! --- Step 3
! ---- How often coarse grid model BCs are to be written?(in hours)
    PARAMETER ( TIMENEST_ECO = 24.,TIMENEST=3.)

!------------------------------------------------------------
    INTEGER :: OUT_UNIT_NEST(NESTS),OUT_UNIT_NEST_ECO(NESTS)
    INTEGER :: OUT_UNIT_NESTcoa(NESTS)
    DATA OUT_UNIT_NEST/ 200,202,204,206,208/
    DATA OUT_UNIT_NEST_ECO/ 201,203,205,207,209/
    DATA OUT_UNIT_NESTcoa/ 301,303,305,307,309/
    CHARACTER FILE_NEST_OUT*19

    LOGICAL :: FIRST_WRITE
    DATA FIRST_WRITE/.TRUE./

