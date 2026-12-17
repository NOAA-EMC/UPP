! This is a test program for UPP.
!
! This program tests the FDLVL_MASS() subroutine
!
! Alyson Stahl, 12/2026
program test_fdlvl_mass
      use vrbls3d,    only: T,Q,ZMID,PMID,PINT,ZINT
      use vrbls2d,    only: FIS
      use masks,      only: LMH
      use ctlblk_mod, only: JSTA, JEND, SPVAL, LM, JSTA_M, JEND_M, MODELNAME, &
                            ISTA, IEND,  ISTA_M, IEND_M
      use gridspec_mod, only: GRIDTYPE
    implicit none

    real, parameter :: tol = 1.0e-6
    integer :: res = 0
    
    interface 
        subroutine FDLVL_MASS(ITYPE,NFD,PTFD,HTFD,NIN,QIN,QTYPE,QFD)
            use ctlblk_mod, only: JSTA, JEND, ISTA, IEND, LM
            integer, intent(in) :: NFD, NIN
            integer, intent(in) ::  ITYPE(NFD)
            real, intent(in) :: PTFD(NFD), HTFD(NFD)
            real, intent(in) :: QIN(ISTA:IEND,JSTA:JEND,LM,NIN)
            character, intent(in) :: QTYPE(NIN)
            real, intent(out) :: QFD(ISTA:IEND,JSTA:JEND,NFD,NIN)
        end subroutine 
    end interface
  
    call test_gridtype_A_gfs_itype1(res)
    if (res .ne. 0) stop 10

    call test_gridtype_A_gfs_itype2(res)
    if (res .ne. 0) stop 20

    call test_gridtype_A_not_gfs_itype1(res)
    if (res .ne. 0) stop 30

    call test_gridtype_A_not_gfs_itype2(res)
    if (res .ne. 0) stop 40

    call test_not_gridtype_A_gfs_itype1(res)
    if (res .ne. 0) stop 50

    call test_not_gridtype_A_gfs_itype2(res)
    if (res .ne. 0) stop 60

    call test_not_gridtype_A_not_gfs_itype1(res)
    if (res .ne. 0) stop 70

    call test_not_gridtype_A_not_gfs_itype2(res)
    if (res .ne. 0) stop 80

    print *, "SUCCESS!"
contains
    subroutine test_gridtype_A_gfs_itype1(res)
        use params_mod, only: G
        integer, parameter :: ntests = 8
        integer, parameter :: nlevs = 3
        integer, parameter :: NFD = 1, NIN = 6
        !
        integer, intent(inout) :: res
        integer :: j, n
        integer :: ITYPE(NFD)
        real :: PTFD(NFD), HTFD(NFD), QIN(1,ntests,nlevs,NIN)
        character :: QTYPE(NIN)
        real :: QFD(1, ntests, NFD, NIN)
        real :: EXP_QFD(1, ntests, NFD, NIN)

        ! Tests with modelname == 'GFS', gridtype == 'A', and ITYPE == 1
        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        ista_m = 1
        iend_m = 1
        jsta_m = 1
        jend_m = ntests
        lm = nlevs
        spval = 9.9e10
        modelname = 'GFS'
        gridtype = 'A'

        ! MSL levels are used
        ITYPE = 1

        ! Use all valid QTYPEs + 1 invalid.
        QTYPE(1) = "T"      ! Temperature
        QTYPE(2) = "Q"      ! Specific Humidity
        QTYPE(3) = "K"      ! Turbulent Kinetic Energy
        ! Not checked for in subroutine
        QTYPE(4) = "C"      ! 5 Cloud Species
        QTYPE(5) = "W"      ! Vertical Velocity or Omega
        QTYPE(6) = "?"      ! Invalid

        allocate(T(ista:iend,jsta:jend,lm))
        allocate(Q(ista:iend,jsta:jend,lm))
        allocate(ZMID(ista:iend,jsta:jend,lm))
        allocate(PMID(ista:iend,jsta:jend,lm))
        allocate(PINT(ista:iend,jsta:jend,lm+1))
        allocate(ZINT(ista:iend,jsta:jend,lm+1))
        allocate(FIS(ista:iend,jsta:jend))
        allocate(LMH(ista:iend,jsta:jend))

        LMH = LM
        HTFD = 50.0
        PTFD = 101325.0 * exp(-G * HTFD / (287.0 * 285.0))
        FIS = 0.0

        ! Test Case 1: L < LM and QIN(1,1,L,N) < SPVAL and QIN(1,1,L+1,N) < SPVAL
        ZINT(1,1,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,1,1:3) = [225.0, 125.0, 25.0]
        PMID(1,1,:) = 101325.0 * exp(-G * ZMID(1,1,:) / (287.0 * 285.0))
        PINT(1,1,:) = 101325.0 * exp(-G * ZINT(1,1,:) / (287.0 * 285.0))
        T(1,1,1:3) = [283.0, 284.0, 285.0]
        Q(1,1,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,1,1:3,1) = T(1,1,1:3)
        QIN(1,1,1:3,2) = Q(1,1,1:3)
        QIN(1,1,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,1,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,1,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,1,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,1,1,1) = 284.75
        EXP_QFD(1,1,1,2) = 2.97500007E-03
        EXP_QFD(1,1,1,3) = 0.275000006
        EXP_QFD(1,1,1,4) = 2.74999984E-05
        EXP_QFD(1,1,1,5) = 2.74999999E-02
        EXP_QFD(1,1,1,6) = 2.75

        ! Test Case 2: L < LM and QIN(1,2,L,N) == SPVAL
        ZINT(1,2,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,2,1:3) = [225.0, 125.0, 25.0]
        PMID(1,2,:) = 101325.0 * exp(-G * ZMID(1,2,:) / (287.0 * 285.0))
        PINT(1,2,:) = 101325.0 * exp(-G * ZINT(1,2,:) / (287.0 * 285.0))
        T(1,2,1:3) = [283.0, spval, 285.0]
        Q(1,2,1:3) = [0.0028, spval, 0.0030]

        QIN(1,2,1:3,1) = T(1,2,1:3)
        QIN(1,2,1:3,2) = Q(1,2,1:3)
        QIN(1,2,1:3,3) = [0.1, spval, 0.3]
        QIN(1,2,1:3,4) = [0.00001, spval, 0.00003]
        QIN(1,2,1:3,5) = [0.01, spval, 0.03]
        QIN(1,2,1:3,6) = [1.0, spval, 3.0]

        do n=1,NIN
            EXP_QFD(1,2,1,n) = QIN(1,2,3,n)
        end do

        ! Test Case 3: L < LM and QIN(1,3,L,N) < SPVAL and QIN(1,3,L+1,N) == SPVAL
        ZINT(1,3,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,3,1:3) = [225.0, 125.0, 25.0]
        PMID(1,3,:) = 101325.0 * exp(-G * ZMID(1,3,:) / (287.0 * 285.0))
        PINT(1,3,:) = 101325.0 * exp(-G * ZINT(1,3,:) / (287.0 * 285.0))
        T(1,3,1:3) = [283.0, 284.0, spval]
        Q(1,3,1:3) = [0.0028, 0.0029, spval]

        QIN(1,3,1:3,1) = T(1,3,1:3)
        QIN(1,3,1:3,2) = Q(1,3,1:3)
        QIN(1,3,1:3,3) = [0.1, 0.2, spval]
        QIN(1,3,1:3,4) = [0.00001, 0.00002, spval]
        QIN(1,3,1:3,5) = [0.01, 0.02, spval]
        QIN(1,3,1:3,6) = [1.0, 2.0, spval]

        do n=1,NIN
            EXP_QFD(1,3,1,n) = QIN(1,3,2,n)
        end do

        ! Test Case 4: L == LM
        ZINT(1,4,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,4,1:3) = [225.0, 125.0, 60.0]
        PMID(1,4,:) = 101325.0 * exp(-G * ZMID(1,4,:) / (287.0 * 285.0))
        PINT(1,4,:) = 101325.0 * exp(-G * ZINT(1,4,:) / (287.0 * 285.0))
        T(1,4,1:3) = [283.0, 284.0, 285.0]
        Q(1,4,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,4,1:3,1) = T(1,4,1:3)
        QIN(1,4,1:3,2) = Q(1,4,1:3)
        QIN(1,4,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,4,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,4,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,4,1:3,6) = [1.0, 2.0, 3.0]

        do n=1,NIN
            EXP_QFD(1,4,1,n) = QIN(1,4,3,n)
        end do

        ! Test Case 5: L > LM && ZMID(1,5,LM) > zshul && tvd > tvshul && tvu > tvshul
        ZINT(1,5,1:4) = [350.0, 250.0, 150.0, 60.0]
        FIS(1,5) = 60.0 * G
        ZMID(1,5,1:3) = [300.0, 200.0, 100.0]
        PMID(1,5,:) = 101325.0 * exp(-G * ZMID(1,5,:) / (287.0 * 285.0))
        PINT(1,5,:) = 101325.0 * exp(-G * ZINT(1,5,:) / (287.0 * 285.0))
        T(1,5,1:3) = [293.7, 294.35, 295.0]
        Q(1,5,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,5,1:3,1) = T(1,5,1:3)
        QIN(1,5,1:3,2) = Q(1,5,1:3)
        QIN(1,5,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,5,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,5,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,5,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,5,1,1) = 295.335723877
        EXP_QFD(1,5,1,2) = 0.003044101
        EXP_QFD(1,5,1,3) = 0.25
        EXP_QFD(1,5,1,4) = spval
        EXP_QFD(1,5,1,5) = spval
        EXP_QFD(1,5,1,6) = spval

        ! Test Case 6: L > LM && ZMID(1,6,LM) > zshul && tvd > tvshul && tvu <= tvshul
        FIS(1,6) = 60.0 * G
        ZMID(1,6,1:3) = [300.0, 200.0, 100.0]
        ZINT(1,6,1:4) = [350.0, 250.0, 150.0, 60.0]
        PMID(1,6,:) = 101325.0 * exp(-G * ZMID(1,6,:) / (287.0 * 285.0))
        PINT(1,6,:) = 101325.0 * exp(-G * ZINT(1,6,:) / (287.0 * 285.0))
        T(1,6,1:3) = [288.7, 289.35, 290.0]
        Q(1,6,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,6,1:3,1) = T(1,6,1:3)
        QIN(1,6,1:3,2) = Q(1,6,1:3)
        QIN(1,6,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,6,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,6,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,6,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,6,1,1) = 290.331512451
        EXP_QFD(1,6,1,2) = 0.003045653
        EXP_QFD(1,6,1,3) = 0.25
        EXP_QFD(1,6,1,4) = spval
        EXP_QFD(1,6,1,5) = spval
        EXP_QFD(1,6,1,6) = spval

        ! Test Case 7: L > LM && ZMID(1,7,LM) > zshul && tvd <= tvshul
        FIS(1,7) = 60.0 * G
        ZMID(1,7,1:3) = [300.0, 200.0, 100.0]
        ZINT(1,7,1:4) = [350.0, 250.0, 150.0, 60.0]
        PMID(1,7,:) = 101325.0 * exp(-G * ZMID(1,7,:) / (287.0 * 285.0))
        PINT(1,7,:) = 101325.0 * exp(-G * ZINT(1,7,:) / (287.0 * 285.0))
        T(1,7,1:3) = [278.7, 279.35, 280.0]
        Q(1,7,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,7,1:3,1) = T(1,7,1:3)
        QIN(1,7,1:3,2) = Q(1,7,1:3)
        QIN(1,7,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,7,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,7,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,7,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,7,1,1) = 280.320220947
        EXP_QFD(1,7,1,2) = 0.003048447
        EXP_QFD(1,7,1,3) = 0.25
        EXP_QFD(1,7,1,4) = spval
        EXP_QFD(1,7,1,5) = spval
        EXP_QFD(1,7,1,6) = spval
        
        ! Test Case 8: L > LM && ZMID(1,8,LM) <= zshul 
        FIS(1,8) = 60.0 * G
        ZMID(1,8,1:3) = [270.0, 170.0, 70.0]
        ZINT(1,8,1:4) = [320.0, 220.0, 120.0, 60.0]
        PMID(1,8,:) = 101325.0 * exp(-G * ZMID(1,8,:) / (287.0 * 285.0))
        PINT(1,8,:) = 101325.0 * exp(-G * ZINT(1,8,:) / (287.0 * 285.0))
        T(1,8,1:3) = [278.7, 279.35, 280.0]
        Q(1,8,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,8,1:3,1) = T(1,8,1:3)
        QIN(1,8,1:3,2) = Q(1,8,1:3)
        QIN(1,8,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,8,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,8,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,8,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,8,1,1) = 280.128021240
        EXP_QFD(1,8,1,2) = 0.003019294
        EXP_QFD(1,8,1,3) = 0.25
        EXP_QFD(1,8,1,4) = spval
        EXP_QFD(1,8,1,5) = spval
        EXP_QFD(1,8,1,6) = spval

        call FDLVL_MASS(ITYPE,NFD,PTFD,HTFD,NIN,QIN,QTYPE,QFD)

        do j = 1, ntests
            do n = 1, NIN
                if (abs(QFD(1,j,1,n)-EXP_QFD(1,j,1,n)) > tol) then 
                    print *, "Test ", j, " failed for value ", n, ". Expected: ", &
                        EXP_QFD(1,j,1,n), ", but got: ", QFD(1,j,1,n)
                    res = 1
                end if
            end do
        end do

        deallocate(T,Q,ZMID,PMID,PINT,ZINT,FIS,LMH)
    end subroutine test_gridtype_A_gfs_itype1
    
    subroutine test_gridtype_A_gfs_itype2(res)
        use params_mod, only: G
        integer, parameter :: ntests = 4
        integer, parameter :: nlevs = 3
        integer, parameter :: NFD = 1, NIN = 6
        !
        integer, intent(inout) :: res
        integer :: j, n
        integer :: ITYPE(NFD)
        real :: PTFD(NFD), HTFD(NFD), QIN(1,ntests,nlevs,NIN)
        character :: QTYPE(NIN)
        real :: QFD(1, ntests, NFD, NIN)
        real :: EXP_QFD(1, ntests, NFD, NIN)

        ! Tests with modelname == 'GFS', gridtype == 'A', and ITYPE == 2
        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        ista_m = 1
        iend_m = 1
        jsta_m = 1
        jend_m = ntests
        lm = nlevs
        spval = 9.9e10
        modelname = 'GFS'
        gridtype = 'A'

        ! AGL levels are used
        ITYPE = 2

        ! Use all valid QTYPEs + 1 invalid.
        QTYPE(1) = "T"      ! Temperature
        QTYPE(2) = "Q"      ! Specific Humidity
        QTYPE(3) = "K"      ! Turbulent Kinetic Energy
        ! Not checked for in subroutine
        QTYPE(4) = "C"      ! 5 Cloud Species
        QTYPE(5) = "W"      ! Vertical Velocity or Omega
        QTYPE(6) = "?"      ! Invalid

        allocate(T(ista:iend,jsta:jend,lm))
        allocate(Q(ista:iend,jsta:jend,lm))
        allocate(ZMID(ista:iend,jsta:jend,lm))
        allocate(PMID(ista:iend,jsta:jend,lm))
        allocate(PINT(ista:iend,jsta:jend,lm+1))
        allocate(ZINT(ista:iend,jsta:jend,lm+1))
        allocate(FIS(ista:iend,jsta:jend))
        allocate(LMH(ista:iend,jsta:jend))

        LMH = LM
        HTFD = 50.0
        PTFD = 101325.0 * exp(-G * HTFD / (287.0 * 285.0))
        FIS = 0.0

        ! Test Case 1: L < LM and QIN(1,1,L,N) < SPVAL and QIN(1,1,L+1,N) < SPVAL
        ZINT(1,1,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,1,1:3) = [225.0, 125.0, 25.0]
        PMID(1,1,:) = 101325.0 * exp(-G * ZMID(1,1,:) / (287.0 * 285.0))
        PINT(1,1,:) = 101325.0 * exp(-G * ZINT(1,1,:) / (287.0 * 285.0))
        T(1,1,1:3) = [283.0, 284.0, 285.0]
        Q(1,1,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,1,1:3,1) = T(1,1,1:3)
        QIN(1,1,1:3,2) = Q(1,1,1:3)
        QIN(1,1,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,1,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,1,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,1,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,1,1,1) = 284.75
        EXP_QFD(1,1,1,2) = 2.97500007E-03
        EXP_QFD(1,1,1,3) = 0.275000006
        EXP_QFD(1,1,1,4) = 2.74999984E-05
        EXP_QFD(1,1,1,5) = 2.74999999E-02
        EXP_QFD(1,1,1,6) = 2.75

        ! Test Case 2: L < LM and QIN(1,2,L,N) == SPVAL
        ZINT(1,2,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,2,1:3) = [225.0, 125.0, 25.0]
        PMID(1,2,:) = 101325.0 * exp(-G * ZMID(1,2,:) / (287.0 * 285.0))
        PINT(1,2,:) = 101325.0 * exp(-G * ZINT(1,2,:) / (287.0 * 285.0))
        T(1,2,1:3) = [283.0, spval, 285.0]
        Q(1,2,1:3) = [0.0028, spval, 0.0030]

        QIN(1,2,1:3,1) = T(1,2,1:3)
        QIN(1,2,1:3,2) = Q(1,2,1:3)
        QIN(1,2,1:3,3) = [0.1, spval, 0.3]
        QIN(1,2,1:3,4) = [0.00001, spval, 0.00003]
        QIN(1,2,1:3,5) = [0.01, spval, 0.03]
        QIN(1,2,1:3,6) = [1.0, spval, 3.0]

        do n=1,NIN
            EXP_QFD(1,2,1,n) = QIN(1,2,3,n)
        end do

        ! Test Case 3: L < LM and QIN(1,3,L,N) < SPVAL and QIN(1,3,L+1,N) == SPVAL
        ZINT(1,3,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,3,1:3) = [225.0, 125.0, 25.0]
        PMID(1,3,:) = 101325.0 * exp(-G * ZMID(1,3,:) / (287.0 * 285.0))
        PINT(1,3,:) = 101325.0 * exp(-G * ZINT(1,3,:) / (287.0 * 285.0))
        T(1,3,1:3) = [283.0, 284.0, spval]
        Q(1,3,1:3) = [0.0028, 0.0029, spval]

        QIN(1,3,1:3,1) = T(1,3,1:3)
        QIN(1,3,1:3,2) = Q(1,3,1:3)
        QIN(1,3,1:3,3) = [0.1, 0.2, spval]
        QIN(1,3,1:3,4) = [0.00001, 0.00002, spval]
        QIN(1,3,1:3,5) = [0.01, 0.02, spval]
        QIN(1,3,1:3,6) = [1.0, 2.0, spval]

        do n=1,NIN
            EXP_QFD(1,3,1,n) = QIN(1,3,2,n)
        end do

        ! Test Case 4: L == LM
        ZINT(1,4,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,4,1:3) = [225.0, 125.0, 60.0]
        PMID(1,4,:) = 101325.0 * exp(-G * ZMID(1,4,:) / (287.0 * 285.0))
        PINT(1,4,:) = 101325.0 * exp(-G * ZINT(1,4,:) / (287.0 * 285.0))
        T(1,4,1:3) = [283.4, 284.4, 285.4]
        Q(1,4,1:3) = [0.00284, 0.00294, 0.00304]

        QIN(1,4,1:3,1) = T(1,4,1:3)
        QIN(1,4,1:3,2) = Q(1,4,1:3)
        QIN(1,4,1:3,3) = [0.14, 0.24, 0.34]
        QIN(1,4,1:3,4) = [0.000014, 0.000024, 0.000034]
        QIN(1,4,1:3,5) = [0.014, 0.024, 0.034]
        QIN(1,4,1:3,6) = [1.4, 2.4, 3.4]

        do n=1,NIN
            EXP_QFD(1,4,1,n) = QIN(1,4,3,n)
        end do

        call FDLVL_MASS(ITYPE,NFD,PTFD,HTFD,NIN,QIN,QTYPE,QFD)

        do j = 1, ntests
            do n = 1, NIN
                if (abs(QFD(1,j,1,n)-EXP_QFD(1,j,1,n)) > tol) then 
                    print *, "Test ", j, " failed for value ", n, ". Expected: ", &
                        EXP_QFD(1,j,1,n), ", but got: ", QFD(1,j,1,n)
                    res = 1
                end if
            end do
        end do
        
        deallocate(T,Q,ZMID,PMID,PINT,ZINT,FIS,LMH)
    end subroutine test_gridtype_A_gfs_itype2

    subroutine test_gridtype_A_not_gfs_itype1(res)
        use params_mod, only: G
        integer, parameter :: ntests = 7
        integer, parameter :: nlevs = 3
        integer, parameter :: NFD = 1, NIN = 6
        !
        integer, intent(inout) :: res
        integer :: j, n
        integer :: ITYPE(NFD)
        real :: PTFD(NFD), HTFD(NFD), QIN(1,ntests,nlevs,NIN)
        character :: QTYPE(NIN)
        real :: QFD(1, ntests, NFD, NIN)
        real :: EXP_QFD(1, ntests, NFD, NIN)

        ! Tests with modelname != 'GFS', gridtype == 'A', and ITYPE == 1
        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        ista_m = 1
        iend_m = 1
        jsta_m = 1
        jend_m = ntests
        lm = nlevs
        spval = 9.9e10
        modelname = 'RAPR'
        gridtype = 'A'

        ! MSL levels are used
        ITYPE = 1

        ! Use all valid QTYPEs + 1 invalid.
        QTYPE(1) = "T"      ! Temperature
        QTYPE(2) = "Q"      ! Specific Humidity
        QTYPE(3) = "K"      ! Turbulent Kinetic Energy
        ! Not checked for in subroutine
        QTYPE(4) = "C"      ! 5 Cloud Species
        QTYPE(5) = "W"      ! Vertical Velocity or Omega
        QTYPE(6) = "?"      ! Invalid

        allocate(T(ista:iend,jsta:jend,lm))
        allocate(Q(ista:iend,jsta:jend,lm))
        allocate(ZMID(ista:iend,jsta:jend,lm))
        allocate(PMID(ista:iend,jsta:jend,lm))
        allocate(PINT(ista:iend,jsta:jend,lm+1))
        allocate(ZINT(ista:iend,jsta:jend,lm+1))
        allocate(FIS(ista:iend,jsta:jend))
        allocate(LMH(ista:iend,jsta:jend))

        LMH = LM
        HTFD = 50.0
        PTFD = 101325.0 * exp(-G * HTFD / (287.0 * 285.0))
        FIS = 0.0

        ! Test Case 1: L < LM and QIN(1,1,L,N) < SPVAL and QIN(1,1,L+1,N) < SPVAL
        ZINT(1,1,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,1,1:3) = [225.0, 125.0, 25.0]
        PMID(1,1,:) = 101325.0 * exp(-G * ZMID(1,1,:) / (287.0 * 285.0))
        PINT(1,1,:) = 101325.0 * exp(-G * ZINT(1,1,:) / (287.0 * 285.0))
        T(1,1,1:3) = [283.0, 284.0, 285.0]
        Q(1,1,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,1,1:3,1) = T(1,1,1:3)
        QIN(1,1,1:3,2) = Q(1,1,1:3)
        QIN(1,1,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,1,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,1,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,1,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,1,1,1) = 284.75
        EXP_QFD(1,1,1,2) = 2.97500007E-03
        EXP_QFD(1,1,1,3) = 0.275000006
        EXP_QFD(1,1,1,4) = 2.74999984E-05
        EXP_QFD(1,1,1,5) = 2.74999999E-02
        EXP_QFD(1,1,1,6) = 2.75

        ! Test Case 2: L < LM and QIN(1,2,L,N) == SPVAL
        ZINT(1,2,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,2,1:3) = [225.0, 125.0, 25.0]
        PMID(1,2,:) = 101325.0 * exp(-G * ZMID(1,2,:) / (287.0 * 285.0))
        PINT(1,2,:) = 101325.0 * exp(-G * ZINT(1,2,:) / (287.0 * 285.0))
        T(1,2,1:3) = [283.0, spval, 285.0]
        Q(1,2,1:3) = [0.0028, spval, 0.0030]

        QIN(1,2,1:3,1) = T(1,2,1:3)
        QIN(1,2,1:3,2) = Q(1,2,1:3)
        QIN(1,2,1:3,3) = [0.1, spval, 0.3]
        QIN(1,2,1:3,4) = [0.00001, spval, 0.00003]
        QIN(1,2,1:3,5) = [0.01, spval, 0.03]
        QIN(1,2,1:3,6) = [1.0, spval, 3.0]

        do n=1,NIN
            EXP_QFD(1,2,1,n) = QIN(1,2,3,n)
        end do

        ! Test Case 3: L < LM and QIN(1,3,L,N) < SPVAL and QIN(1,3,L+1,N) == SPVAL
        ZINT(1,3,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,3,1:3) = [225.0, 125.0, 25.0]
        PMID(1,3,:) = 101325.0 * exp(-G * ZMID(1,3,:) / (287.0 * 285.0))
        PINT(1,3,:) = 101325.0 * exp(-G * ZINT(1,3,:) / (287.0 * 285.0))
        T(1,3,1:3) = [283.0, 284.0, spval]
        Q(1,3,1:3) = [0.0028, 0.0029, spval]

        QIN(1,3,1:3,1) = T(1,3,1:3)
        QIN(1,3,1:3,2) = Q(1,3,1:3)
        QIN(1,3,1:3,3) = [0.1, 0.2, spval]
        QIN(1,3,1:3,4) = [0.00001, 0.00002, spval]
        QIN(1,3,1:3,5) = [0.01, 0.02, spval]
        QIN(1,3,1:3,6) = [1.0, 2.0, spval]

        do n=1,NIN
            EXP_QFD(1,3,1,n) = QIN(1,3,2,n)
        end do

        ! Test Case 4: L == LM
        ZINT(1,4,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,4,1:3) = [225.0, 125.0, 60.0]
        PMID(1,4,:) = 101325.0 * exp(-G * ZMID(1,4,:) / (287.0 * 285.0))
        PINT(1,4,:) = 101325.0 * exp(-G * ZINT(1,4,:) / (287.0 * 285.0))
        T(1,4,1:3) = [283.0, 284.0, 285.0]
        Q(1,4,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,4,1:3,1) = T(1,4,1:3)
        QIN(1,4,1:3,2) = Q(1,4,1:3)
        QIN(1,4,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,4,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,4,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,4,1:3,6) = [1.0, 2.0, 3.0]

        do n=1,NIN
            EXP_QFD(1,4,1,n) = QIN(1,4,3,n)
        end do

        ! Test Case 5: L > LM && RHL > 1
        FIS(1,5) = 60.0 * G
        ZMID(1,5,1:3) = [300.0, 200.0, 100.0]
        ZINT(1,5,1:4) = [350.0, 250.0, 150.0, 60.0]
        PMID(1,5,:) = 101325.0 * exp(-G * ZMID(1,5,:) / (287.0 * 285.0))
        PINT(1,5,:) = 101325.0 * exp(-G * ZINT(1,5,:) / (287.0 * 285.0))
        T(1,5,1:3) = [283.0, 284.0, 285.0]
        Q(1,5,1:3) = [0.009, 0.009, 0.009]

        QIN(1,5,1:3,1) = T(1,5,1:3)
        QIN(1,5,1:3,2) = Q(1,5,1:3)
        QIN(1,5,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,5,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,5,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,5,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,5,1,1) = 284.796295166
        EXP_QFD(1,5,1,2) = 0.008455578
        EXP_QFD(1,5,1,3) = 0.25
        EXP_QFD(1,5,1,4) = spval
        EXP_QFD(1,5,1,5) = spval
        EXP_QFD(1,5,1,6) = spval

        ! Test Case 6: L > LM && RHL < RHmin
        FIS(1,6) = 60.0 * G
        ZMID(1,6,1:3) = [300.0, 200.0, 100.0]
        ZINT(1,6,1:4) = [350.0, 250.0, 150.0, 60.0]
        PMID(1,6,:) = 101325.0 * exp(-G * ZMID(1,6,:) / (287.0 * 285.0))
        PINT(1,6,:) = 101325.0 * exp(-G * ZINT(1,6,:) / (287.0 * 285.0))
        T(1,6,1:3) = [283.0, 284.0, 285.0]
        Q(1,6,1:3) = [1.0e-9, 1.0e-9, 1.0e-9]

        QIN(1,6,1:3,1) = T(1,6,1:3)
        QIN(1,6,1:3,2) = Q(1,6,1:3)
        QIN(1,6,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,6,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,6,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,6,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,6,1,1) = 284.796295166
        EXP_QFD(1,6,1,2) = 0.0
        EXP_QFD(1,6,1,3) = 0.25
        EXP_QFD(1,6,1,4) = spval
        EXP_QFD(1,6,1,5) = spval
        EXP_QFD(1,6,1,6) = spval

        ! Test Case 7: L > LM && RHmin < RHL < 1
        FIS(1,7) = 60.0 * G
        ZMID(1,7,1:3) = [300.0, 200.0, 100.0]
        ZINT(1,7,1:4) = [350.0, 250.0, 150.0, 60.0]
        PMID(1,7,:) = 101325.0 * exp(-G * ZMID(1,7,:) / (287.0 * 285.0))
        PINT(1,7,:) = 101325.0 * exp(-G * ZINT(1,7,:) / (287.0 * 285.0))
        T(1,7,1:3) = [283.0, 284.0, 285.0]
        Q(1,7,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,7,1:3,1) = T(1,7,1:3)
        QIN(1,7,1:3,2) = Q(1,7,1:3)
        QIN(1,7,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,7,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,7,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,7,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,7,1,1) = 284.796295166
        EXP_QFD(1,7,1,2) = 0.003032856
        EXP_QFD(1,7,1,3) = 0.25
        EXP_QFD(1,7,1,4) = spval
        EXP_QFD(1,7,1,5) = spval
        EXP_QFD(1,7,1,6) = spval

        call FDLVL_MASS(ITYPE,NFD,PTFD,HTFD,NIN,QIN,QTYPE,QFD)

        do j = 1, ntests
            do n = 1, NIN
                if (abs(QFD(1,j,1,n)-EXP_QFD(1,j,1,n)) > tol) then 
                    print *, "Test ", j, " failed for value ", n, ". Expected: ", &
                        EXP_QFD(1,j,1,n), ", but got: ", QFD(1,j,1,n)
                    res = 1
                end if
            end do
        end do

        deallocate(T,Q,ZMID,PMID,PINT,ZINT,FIS,LMH)
    end subroutine test_gridtype_A_not_gfs_itype1

    subroutine test_gridtype_A_not_gfs_itype2(res)
        use params_mod, only: G
        integer, parameter :: ntests = 4
        integer, parameter :: nlevs = 3
        integer, parameter :: NFD = 1, NIN = 6
        !
        integer, intent(inout) :: res
        integer :: j, n
        integer :: ITYPE(NFD)
        real :: PTFD(NFD), HTFD(NFD), QIN(1,ntests,nlevs,NIN)
        character :: QTYPE(NIN)
        real :: QFD(1, ntests, NFD, NIN)
        real :: EXP_QFD(1, ntests, NFD, NIN)

        ! Tests with modelname != 'GFS', gridtype == 'A', and ITYPE == 2
        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        ista_m = 1
        iend_m = 1
        jsta_m = 1
        jend_m = ntests
        lm = nlevs
        spval = 9.9e10
        modelname = 'RAPR'
        gridtype = 'A'

        ! AGL levels are used
        ITYPE = 2

        ! Use all valid QTYPEs + 1 invalid.
        QTYPE(1) = "T"      ! Temperature
        QTYPE(2) = "Q"      ! Specific Humidity
        QTYPE(3) = "K"      ! Turbulent Kinetic Energy
        ! Not checked for in subroutine
        QTYPE(4) = "C"      ! 5 Cloud Species
        QTYPE(5) = "W"      ! Vertical Velocity or Omega
        QTYPE(6) = "?"      ! Invalid

        allocate(T(ista:iend,jsta:jend,lm))
        allocate(Q(ista:iend,jsta:jend,lm))
        allocate(ZMID(ista:iend,jsta:jend,lm))
        allocate(PMID(ista:iend,jsta:jend,lm))
        allocate(PINT(ista:iend,jsta:jend,lm+1))
        allocate(ZINT(ista:iend,jsta:jend,lm+1))
        allocate(FIS(ista:iend,jsta:jend))
        allocate(LMH(ista:iend,jsta:jend))

        LMH = LM
        HTFD = 50.0
        PTFD = 101325.0 * exp(-G * HTFD / (287.0 * 285.0))
        FIS = 0.0

        ! Test Case 1: L < LM and QIN(1,1,L,N) < SPVAL and QIN(1,1,L+1,N) < SPVAL
        ZINT(1,1,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,1,1:3) = [225.0, 125.0, 25.0]
        PMID(1,1,:) = 101325.0 * exp(-G * ZMID(1,1,:) / (287.0 * 285.0))
        PINT(1,1,:) = 101325.0 * exp(-G * ZINT(1,1,:) / (287.0 * 285.0))
        T(1,1,1:3) = [283.0, 284.0, 285.0]
        Q(1,1,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,1,1:3,1) = T(1,1,1:3)
        QIN(1,1,1:3,2) = Q(1,1,1:3)
        QIN(1,1,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,1,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,1,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,1,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,1,1,1) = 284.75
        EXP_QFD(1,1,1,2) = 2.97500007E-03
        EXP_QFD(1,1,1,3) = 0.275000006
        EXP_QFD(1,1,1,4) = 2.74999984E-05
        EXP_QFD(1,1,1,5) = 2.74999999E-02
        EXP_QFD(1,1,1,6) = 2.75

        ! Test Case 2: L < LM and QIN(1,2,L,N) == SPVAL
        ZINT(1,2,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,2,1:3) = [225.0, 125.0, 25.0]
        PMID(1,2,:) = 101325.0 * exp(-G * ZMID(1,2,:) / (287.0 * 285.0))
        PINT(1,2,:) = 101325.0 * exp(-G * ZINT(1,2,:) / (287.0 * 285.0))
        T(1,2,1:3) = [283.0, spval, 285.0]
        Q(1,2,1:3) = [0.0028, spval, 0.0030]

        QIN(1,2,1:3,1) = T(1,2,1:3)
        QIN(1,2,1:3,2) = Q(1,2,1:3)
        QIN(1,2,1:3,3) = [0.1, spval, 0.3]
        QIN(1,2,1:3,4) = [0.00001, spval, 0.00003]
        QIN(1,2,1:3,5) = [0.01, spval, 0.03]
        QIN(1,2,1:3,6) = [1.0, spval, 3.0]

        do n=1,NIN
            EXP_QFD(1,2,1,n) = QIN(1,2,3,n)
        end do

        ! Test Case 3: L < LM and QIN(1,3,L,N) < SPVAL and QIN(1,3,L+1,N) == SPVAL
        ZINT(1,3,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,3,1:3) = [225.0, 125.0, 25.0]
        PMID(1,3,:) = 101325.0 * exp(-G * ZMID(1,3,:) / (287.0 * 285.0))
        PINT(1,3,:) = 101325.0 * exp(-G * ZINT(1,3,:) / (287.0 * 285.0))
        T(1,3,1:3) = [283.0, 284.0, spval]
        Q(1,3,1:3) = [0.0028, 0.0029, spval]

        QIN(1,3,1:3,1) = T(1,3,1:3)
        QIN(1,3,1:3,2) = Q(1,3,1:3)
        QIN(1,3,1:3,3) = [0.1, 0.2, spval]
        QIN(1,3,1:3,4) = [0.00001, 0.00002, spval]
        QIN(1,3,1:3,5) = [0.01, 0.02, spval]
        QIN(1,3,1:3,6) = [1.0, 2.0, spval]

        do n=1,NIN
            EXP_QFD(1,3,1,n) = QIN(1,3,2,n)
        end do

        ! Test Case 4: L == LM
        ZINT(1,4,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,4,1:3) = [225.0, 125.0, 60.0]
        PMID(1,4,:) = 101325.0 * exp(-G * ZMID(1,4,:) / (287.0 * 285.0))
        PINT(1,4,:) = 101325.0 * exp(-G * ZINT(1,4,:) / (287.0 * 285.0))
        T(1,4,1:3) = [283.4, 284.4, 285.4]
        Q(1,4,1:3) = [0.00284, 0.00294, 0.00304]

        QIN(1,4,1:3,1) = T(1,4,1:3)
        QIN(1,4,1:3,2) = Q(1,4,1:3)
        QIN(1,4,1:3,3) = [0.14, 0.24, 0.34]
        QIN(1,4,1:3,4) = [0.000014, 0.000024, 0.000034]
        QIN(1,4,1:3,5) = [0.014, 0.024, 0.034]
        QIN(1,4,1:3,6) = [1.4, 2.4, 3.4]

        do n=1,NIN
            EXP_QFD(1,4,1,n) = QIN(1,4,3,n)
        end do


        call FDLVL_MASS(ITYPE,NFD,PTFD,HTFD,NIN,QIN,QTYPE,QFD)

        do j = 1, ntests
            do n = 1, NIN
                if (abs(QFD(1,j,1,n)-EXP_QFD(1,j,1,n)) > tol) then 
                    print *, "Test ", j, " failed for value ", n, ". Expected: ", &
                        EXP_QFD(1,j,1,n), ", but got: ", QFD(1,j,1,n)
                    res = 1
                end if
            end do
        end do
        
        deallocate(T,Q,ZMID,PMID,PINT,ZINT,FIS,LMH)
    end subroutine test_gridtype_A_not_gfs_itype2

    subroutine test_not_gridtype_A_gfs_itype1(res)
        use params_mod, only: G
        integer, parameter :: ntests = 8
        integer, parameter :: nlevs = 3
        integer, parameter :: NFD = 1, NIN = 6
        !
        integer, intent(inout) :: res
        integer :: j, n
        integer :: ITYPE(NFD)
        real :: PTFD(NFD), HTFD(NFD), QIN(1,ntests,nlevs,NIN)
        character :: QTYPE(NIN)
        real :: QFD(1, ntests, NFD, NIN)
        real :: EXP_QFD(1, ntests, NFD, NIN)

        ! Tests with modelname == 'GFS', gridtype != 'A', and ITYPE == 1
        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        ista_m = 1
        iend_m = 1
        jsta_m = 1
        jend_m = ntests
        lm = nlevs
        spval = 9.9e10
        modelname = 'GFS'
        gridtype = 'B'

        ! MSL levels are used
        ITYPE = 1

        ! Use all valid QTYPEs + 1 invalid.
        QTYPE(1) = "T"      ! Temperature
        QTYPE(2) = "Q"      ! Specific Humidity
        QTYPE(3) = "K"      ! Turbulent Kinetic Energy
        ! Not checked for in subroutine
        QTYPE(4) = "C"      ! 5 Cloud Species
        QTYPE(5) = "W"      ! Vertical Velocity or Omega
        QTYPE(6) = "?"      ! Invalid

        allocate(T(ista:iend,jsta:jend,lm))
        allocate(Q(ista:iend,jsta:jend,lm))
        allocate(ZMID(ista:iend,jsta:jend,lm))
        allocate(PMID(ista:iend,jsta:jend,lm))
        allocate(PINT(ista:iend,jsta:jend,lm+1))
        allocate(ZINT(ista:iend,jsta:jend,lm+1))
        allocate(FIS(ista:iend,jsta:jend))
        allocate(LMH(ista:iend,jsta:jend))

        LMH = LM
        HTFD = 50.0
        PTFD = 101325.0 * exp(-G * HTFD / (287.0 * 285.0))
        FIS = 0.0

        ! Test Case 1: L < LM and QIN(1,1,L,N) < SPVAL and QIN(1,1,L+1,N) < SPVAL
        ZINT(1,1,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,1,1:3) = [225.0, 125.0, 25.0]
        PMID(1,1,:) = 101325.0 * exp(-G * ZMID(1,1,:) / (287.0 * 285.0))
        PINT(1,1,:) = 101325.0 * exp(-G * ZINT(1,1,:) / (287.0 * 285.0))
        T(1,1,1:3) = [283.0, 284.0, 285.0]
        Q(1,1,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,1,1:3,1) = T(1,1,1:3)
        QIN(1,1,1:3,2) = Q(1,1,1:3)
        QIN(1,1,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,1,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,1,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,1,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,1,1,1) = 284.75
        EXP_QFD(1,1,1,2) = 2.97500007E-03
        EXP_QFD(1,1,1,3) = 0.275000006
        EXP_QFD(1,1,1,4) = 2.74999984E-05
        EXP_QFD(1,1,1,5) = 2.74999999E-02
        EXP_QFD(1,1,1,6) = 2.75

        ! Test Case 2: L < LM and QIN(1,2,L,N) == SPVAL
        ZINT(1,2,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,2,1:3) = [225.0, 125.0, 25.0]
        PMID(1,2,:) = 101325.0 * exp(-G * ZMID(1,2,:) / (287.0 * 285.0))
        PINT(1,2,:) = 101325.0 * exp(-G * ZINT(1,2,:) / (287.0 * 285.0))
        T(1,2,1:3) = [283.0, spval, 285.0]
        Q(1,2,1:3) = [0.0028, spval, 0.0030]

        QIN(1,2,1:3,1) = T(1,2,1:3)
        QIN(1,2,1:3,2) = Q(1,2,1:3)
        QIN(1,2,1:3,3) = [0.1, spval, 0.3]
        QIN(1,2,1:3,4) = [0.00001, spval, 0.00003]
        QIN(1,2,1:3,5) = [0.01, spval, 0.03]
        QIN(1,2,1:3,6) = [1.0, spval, 3.0]

        do n=1,NIN
            EXP_QFD(1,2,1,n) = QIN(1,2,3,n)
        end do

        ! Test Case 3: L < LM and QIN(1,3,L,N) < SPVAL and QIN(1,3,L+1,N) == SPVAL
        ZINT(1,3,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,3,1:3) = [225.0, 125.0, 25.0]
        PMID(1,3,:) = 101325.0 * exp(-G * ZMID(1,3,:) / (287.0 * 285.0))
        PINT(1,3,:) = 101325.0 * exp(-G * ZINT(1,3,:) / (287.0 * 285.0))
        T(1,3,1:3) = [283.0, 284.0, spval]
        Q(1,3,1:3) = [0.0028, 0.0029, spval]

        QIN(1,3,1:3,1) = T(1,3,1:3)
        QIN(1,3,1:3,2) = Q(1,3,1:3)
        QIN(1,3,1:3,3) = [0.1, 0.2, spval]
        QIN(1,3,1:3,4) = [0.00001, 0.00002, spval]
        QIN(1,3,1:3,5) = [0.01, 0.02, spval]
        QIN(1,3,1:3,6) = [1.0, 2.0, spval]

        do n=1,NIN
            EXP_QFD(1,3,1,n) = QIN(1,3,2,n)
        end do

        ! Test Case 4: L == LM
        ZINT(1,4,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,4,1:3) = [225.0, 125.0, 60.0]
        PMID(1,4,:) = 101325.0 * exp(-G * ZMID(1,4,:) / (287.0 * 285.0))
        PINT(1,4,:) = 101325.0 * exp(-G * ZINT(1,4,:) / (287.0 * 285.0))
        T(1,4,1:3) = [283.0, 284.0, 285.0]
        Q(1,4,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,4,1:3,1) = T(1,4,1:3)
        QIN(1,4,1:3,2) = Q(1,4,1:3)
        QIN(1,4,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,4,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,4,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,4,1:3,6) = [1.0, 2.0, 3.0]

        do n=1,NIN
            EXP_QFD(1,4,1,n) = QIN(1,4,3,n)
        end do

        ! Test Case 5: L > LM && ZMID(1,5,LM) > zshul && tvd > tvshul && tvu > tvshul
        ZINT(1,5,1:4) = [350.0, 250.0, 150.0, 60.0]
        FIS(1,5) = 60.0 * G
        ZMID(1,5,1:3) = [300.0, 200.0, 100.0]
        PMID(1,5,:) = 101325.0 * exp(-G * ZMID(1,5,:) / (287.0 * 285.0))
        PINT(1,5,:) = 101325.0 * exp(-G * ZINT(1,5,:) / (287.0 * 285.0))
        T(1,5,1:3) = [293.7, 294.35, 295.0]
        Q(1,5,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,5,1:3,1) = T(1,5,1:3)
        QIN(1,5,1:3,2) = Q(1,5,1:3)
        QIN(1,5,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,5,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,5,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,5,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,5,1,1) = 295.335723877
        EXP_QFD(1,5,1,2) = 0.003044101
        EXP_QFD(1,5,1,3) = 0.25
        EXP_QFD(1,5,1,4) = spval
        EXP_QFD(1,5,1,5) = spval
        EXP_QFD(1,5,1,6) = spval

        ! Test Case 6: L > LM && ZMID(1,6,LM) > zshul && tvd > tvshul && tvu <= tvshul
        FIS(1,6) = 60.0 * G
        ZMID(1,6,1:3) = [300.0, 200.0, 100.0]
        ZINT(1,6,1:4) = [350.0, 250.0, 150.0, 60.0]
        PMID(1,6,:) = 101325.0 * exp(-G * ZMID(1,6,:) / (287.0 * 285.0))
        PINT(1,6,:) = 101325.0 * exp(-G * ZINT(1,6,:) / (287.0 * 285.0))
        T(1,6,1:3) = [288.7, 289.35, 290.0]
        Q(1,6,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,6,1:3,1) = T(1,6,1:3)
        QIN(1,6,1:3,2) = Q(1,6,1:3)
        QIN(1,6,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,6,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,6,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,6,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,6,1,1) = 290.331512451
        EXP_QFD(1,6,1,2) = 0.003045653
        EXP_QFD(1,6,1,3) = 0.25
        EXP_QFD(1,6,1,4) = spval
        EXP_QFD(1,6,1,5) = spval
        EXP_QFD(1,6,1,6) = spval

        ! Test Case 7: L > LM && ZMID(1,7,LM) > zshul && tvd <= tvshul
        FIS(1,7) = 60.0 * G
        ZMID(1,7,1:3) = [300.0, 200.0, 100.0]
        ZINT(1,7,1:4) = [350.0, 250.0, 150.0, 60.0]
        PMID(1,7,:) = 101325.0 * exp(-G * ZMID(1,7,:) / (287.0 * 285.0))
        PINT(1,7,:) = 101325.0 * exp(-G * ZINT(1,7,:) / (287.0 * 285.0))
        T(1,7,1:3) = [278.7, 279.35, 280.0]
        Q(1,7,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,7,1:3,1) = T(1,7,1:3)
        QIN(1,7,1:3,2) = Q(1,7,1:3)
        QIN(1,7,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,7,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,7,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,7,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,7,1,1) = 280.320220947
        EXP_QFD(1,7,1,2) = 0.003048447
        EXP_QFD(1,7,1,3) = 0.25
        EXP_QFD(1,7,1,4) = spval
        EXP_QFD(1,7,1,5) = spval
        EXP_QFD(1,7,1,6) = spval
        
        ! Test Case 8: L > LM && ZMID(1,8,LM) <= zshul 
        FIS(1,8) = 60.0 * G
        ZMID(1,8,1:3) = [270.0, 170.0, 70.0]
        ZINT(1,8,1:4) = [320.0, 220.0, 120.0, 60.0]
        PMID(1,8,:) = 101325.0 * exp(-G * ZMID(1,8,:) / (287.0 * 285.0))
        PINT(1,8,:) = 101325.0 * exp(-G * ZINT(1,8,:) / (287.0 * 285.0))
        T(1,8,1:3) = [278.7, 279.35, 280.0]
        Q(1,8,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,8,1:3,1) = T(1,8,1:3)
        QIN(1,8,1:3,2) = Q(1,8,1:3)
        QIN(1,8,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,8,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,8,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,8,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,8,1,1) = 280.128021240
        EXP_QFD(1,8,1,2) = 0.003019294
        EXP_QFD(1,8,1,3) = 0.25
        EXP_QFD(1,8,1,4) = spval
        EXP_QFD(1,8,1,5) = spval
        EXP_QFD(1,8,1,6) = spval

        call FDLVL_MASS(ITYPE,NFD,PTFD,HTFD,NIN,QIN,QTYPE,QFD)

        do j = 1, ntests
            do n = 1, NIN
                if (abs(QFD(1,j,1,n)-EXP_QFD(1,j,1,n)) > tol) then 
                    print *, "Test ", j, " failed for value ", n, ". Expected: ", &
                        EXP_QFD(1,j,1,n), ", but got: ", QFD(1,j,1,n)
                    res = 1
                end if
            end do
        end do

        deallocate(T,Q,ZMID,PMID,PINT,ZINT,FIS,LMH)
    end subroutine test_not_gridtype_A_gfs_itype1
    
    subroutine test_not_gridtype_A_gfs_itype2(res)
        use params_mod, only: G
        integer, parameter :: ntests = 4
        integer, parameter :: nlevs = 3
        integer, parameter :: NFD = 1, NIN = 6
        !
        integer, intent(inout) :: res
        integer :: j, n
        integer :: ITYPE(NFD)
        real :: PTFD(NFD), HTFD(NFD), QIN(1,ntests,nlevs,NIN)
        character :: QTYPE(NIN)
        real :: QFD(1, ntests, NFD, NIN)
        real :: EXP_QFD(1, ntests, NFD, NIN)

        ! Tests with modelname == 'GFS', gridtype != 'A', and ITYPE == 2
        iend = 1
        jsta = 1
        jend = ntests
        ista_m = 1
        iend_m = 1
        jsta_m = 1
        jend_m = ntests
        lm = nlevs
        spval = 9.9e10
        modelname = 'GFS'
        gridtype = 'B'

        ! AGL levels are used
        ITYPE = 2

        ! Use all valid QTYPEs + 1 invalid.
        QTYPE(1) = "T"      ! Temperature
        QTYPE(2) = "Q"      ! Specific Humidity
        QTYPE(3) = "K"      ! Turbulent Kinetic Energy
        ! Not checked for in subroutine
        QTYPE(4) = "C"      ! 5 Cloud Species
        QTYPE(5) = "W"      ! Vertical Velocity or Omega
        QTYPE(6) = "?"      ! Invalid

        allocate(T(ista:iend,jsta:jend,lm))
        allocate(Q(ista:iend,jsta:jend,lm))
        allocate(ZMID(ista:iend,jsta:jend,lm))
        allocate(PMID(ista:iend,jsta:jend,lm))
        allocate(PINT(ista:iend,jsta:jend,lm+1))
        allocate(ZINT(ista:iend,jsta:jend,lm+1))
        allocate(FIS(ista:iend,jsta:jend))
        allocate(LMH(ista:iend,jsta:jend))

        LMH = LM
        HTFD = 50.0
        PTFD = 101325.0 * exp(-G * HTFD / (287.0 * 285.0))
        FIS = 0.0

        ! Test Case 1: L < LM and QIN(1,1,L,N) < SPVAL and QIN(1,1,L+1,N) < SPVAL
        ZINT(1,1,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,1,1:3) = [225.0, 125.0, 25.0]
        PMID(1,1,:) = 101325.0 * exp(-G * ZMID(1,1,:) / (287.0 * 285.0))
        PINT(1,1,:) = 101325.0 * exp(-G * ZINT(1,1,:) / (287.0 * 285.0))
        T(1,1,1:3) = [283.0, 284.0, 285.0]
        Q(1,1,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,1,1:3,1) = T(1,1,1:3)
        QIN(1,1,1:3,2) = Q(1,1,1:3)
        QIN(1,1,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,1,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,1,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,1,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,1,1,1) = 284.75
        EXP_QFD(1,1,1,2) = 2.97500007E-03
        EXP_QFD(1,1,1,3) = 0.275000006
        EXP_QFD(1,1,1,4) = 2.74999984E-05
        EXP_QFD(1,1,1,5) = 2.74999999E-02
        EXP_QFD(1,1,1,6) = 2.75

        ! Test Case 2: L < LM and QIN(1,2,L,N) == SPVAL
        ZINT(1,2,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,2,1:3) = [225.0, 125.0, 25.0]
        PMID(1,2,:) = 101325.0 * exp(-G * ZMID(1,2,:) / (287.0 * 285.0))
        PINT(1,2,:) = 101325.0 * exp(-G * ZINT(1,2,:) / (287.0 * 285.0))
        T(1,2,1:3) = [283.0, spval, 285.0]
        Q(1,2,1:3) = [0.0028, spval, 0.0030]

        QIN(1,2,1:3,1) = T(1,2,1:3)
        QIN(1,2,1:3,2) = Q(1,2,1:3)
        QIN(1,2,1:3,3) = [0.1, spval, 0.3]
        QIN(1,2,1:3,4) = [0.00001, spval, 0.00003]
        QIN(1,2,1:3,5) = [0.01, spval, 0.03]
        QIN(1,2,1:3,6) = [1.0, spval, 3.0]

        do n=1,NIN
            EXP_QFD(1,2,1,n) = QIN(1,2,3,n)
        end do

        ! Test Case 3: L < LM and QIN(1,3,L,N) < SPVAL and QIN(1,3,L+1,N) == SPVAL
        ZINT(1,3,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,3,1:3) = [225.0, 125.0, 25.0]
        PMID(1,3,:) = 101325.0 * exp(-G * ZMID(1,3,:) / (287.0 * 285.0))
        PINT(1,3,:) = 101325.0 * exp(-G * ZINT(1,3,:) / (287.0 * 285.0))
        T(1,3,1:3) = [283.0, 284.0, spval]
        Q(1,3,1:3) = [0.0028, 0.0029, spval]

        QIN(1,3,1:3,1) = T(1,3,1:3)
        QIN(1,3,1:3,2) = Q(1,3,1:3)
        QIN(1,3,1:3,3) = [0.1, 0.2, spval]
        QIN(1,3,1:3,4) = [0.00001, 0.00002, spval]
        QIN(1,3,1:3,5) = [0.01, 0.02, spval]
        QIN(1,3,1:3,6) = [1.0, 2.0, spval]

        do n=1,NIN
            EXP_QFD(1,3,1,n) = QIN(1,3,2,n)
        end do

        ! Test Case 4: L == LM
        ZINT(1,4,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,4,1:3) = [225.0, 125.0, 60.0]
        PMID(1,4,:) = 101325.0 * exp(-G * ZMID(1,4,:) / (287.0 * 285.0))
        PINT(1,4,:) = 101325.0 * exp(-G * ZINT(1,4,:) / (287.0 * 285.0))
        T(1,4,1:3) = [283.4, 284.4, 285.4]
        Q(1,4,1:3) = [0.00284, 0.00294, 0.00304]

        QIN(1,4,1:3,1) = T(1,4,1:3)
        QIN(1,4,1:3,2) = Q(1,4,1:3)
        QIN(1,4,1:3,3) = [0.14, 0.24, 0.34]
        QIN(1,4,1:3,4) = [0.000014, 0.000024, 0.000034]
        QIN(1,4,1:3,5) = [0.014, 0.024, 0.034]
        QIN(1,4,1:3,6) = [1.4, 2.4, 3.4]

        do n=1,NIN
            EXP_QFD(1,4,1,n) = QIN(1,4,3,n)
        end do

        call FDLVL_MASS(ITYPE,NFD,PTFD,HTFD,NIN,QIN,QTYPE,QFD)

        do j = 1, ntests
            do n = 1, NIN
                if (abs(QFD(1,j,1,n)-EXP_QFD(1,j,1,n)) > tol) then 
                    print *, "Test ", j, " failed for value ", n, ". Expected: ", &
                        EXP_QFD(1,j,1,n), ", but got: ", QFD(1,j,1,n)
                    res = 1
                end if
            end do
        end do
        
        deallocate(T,Q,ZMID,PMID,PINT,ZINT,FIS,LMH)
    end subroutine test_not_gridtype_A_gfs_itype2

    subroutine test_not_gridtype_A_not_gfs_itype1(res)
        use params_mod, only: G
        integer, parameter :: ntests = 7
        integer, parameter :: nlevs = 3
        integer, parameter :: NFD = 1, NIN = 6
        !
        integer, intent(inout) :: res
        integer :: j, n
        integer :: ITYPE(NFD)
        real :: PTFD(NFD), HTFD(NFD), QIN(1,ntests,nlevs,NIN)
        character :: QTYPE(NIN)
        real :: QFD(1, ntests, NFD, NIN)
        real :: EXP_QFD(1, ntests, NFD, NIN)

        ! Tests with modelname != 'GFS', gridtype != 'A', and ITYPE == 1
        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        ista_m = 1
        iend_m = 1
        jsta_m = 1
        jend_m = ntests
        lm = nlevs
        spval = 9.9e10
        modelname = 'RAPR'
        gridtype = 'B'

        ! MSL levels are used
        ITYPE = 1

        ! Use all valid QTYPEs + 1 invalid.
        QTYPE(1) = "T"      ! Temperature
        QTYPE(2) = "Q"      ! Specific Humidity
        QTYPE(3) = "K"      ! Turbulent Kinetic Energy
        ! Not checked for in subroutine
        QTYPE(4) = "C"      ! 5 Cloud Species
        QTYPE(5) = "W"      ! Vertical Velocity or Omega
        QTYPE(6) = "?"      ! Invalid

        allocate(T(ista:iend,jsta:jend,lm))
        allocate(Q(ista:iend,jsta:jend,lm))
        allocate(ZMID(ista:iend,jsta:jend,lm))
        allocate(PMID(ista:iend,jsta:jend,lm))
        allocate(PINT(ista:iend,jsta:jend,lm+1))
        allocate(ZINT(ista:iend,jsta:jend,lm+1))
        allocate(FIS(ista:iend,jsta:jend))
        allocate(LMH(ista:iend,jsta:jend))

        LMH = LM
        HTFD = 50.0
        PTFD = 101325.0 * exp(-G * HTFD / (287.0 * 285.0))
        FIS = 0.0

        ! Test Case 1: L < LM and QIN(1,1,L,N) < SPVAL and QIN(1,1,L+1,N) < SPVAL
        ZINT(1,1,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,1,1:3) = [225.0, 125.0, 25.0]
        PMID(1,1,:) = 101325.0 * exp(-G * ZMID(1,1,:) / (287.0 * 285.0))
        PINT(1,1,:) = 101325.0 * exp(-G * ZINT(1,1,:) / (287.0 * 285.0))
        T(1,1,1:3) = [283.0, 284.0, 285.0]
        Q(1,1,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,1,1:3,1) = T(1,1,1:3)
        QIN(1,1,1:3,2) = Q(1,1,1:3)
        QIN(1,1,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,1,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,1,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,1,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,1,1,1) = 284.75
        EXP_QFD(1,1,1,2) = 2.97500007E-03
        EXP_QFD(1,1,1,3) = 0.275000006
        EXP_QFD(1,1,1,4) = 2.74999984E-05
        EXP_QFD(1,1,1,5) = 2.74999999E-02
        EXP_QFD(1,1,1,6) = 2.75

        ! Test Case 2: L < LM and QIN(1,2,L,N) == SPVAL
        ZINT(1,2,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,2,1:3) = [225.0, 125.0, 25.0]
        PMID(1,2,:) = 101325.0 * exp(-G * ZMID(1,2,:) / (287.0 * 285.0))
        PINT(1,2,:) = 101325.0 * exp(-G * ZINT(1,2,:) / (287.0 * 285.0))
        T(1,2,1:3) = [283.0, spval, 285.0]
        Q(1,2,1:3) = [0.0028, spval, 0.0030]

        QIN(1,2,1:3,1) = T(1,2,1:3)
        QIN(1,2,1:3,2) = Q(1,2,1:3)
        QIN(1,2,1:3,3) = [0.1, spval, 0.3]
        QIN(1,2,1:3,4) = [0.00001, spval, 0.00003]
        QIN(1,2,1:3,5) = [0.01, spval, 0.03]
        QIN(1,2,1:3,6) = [1.0, spval, 3.0]

        do n=1,NIN
            EXP_QFD(1,2,1,n) = QIN(1,2,3,n)
        end do

        ! Test Case 3: L < LM and QIN(1,3,L,N) < SPVAL and QIN(1,3,L+1,N) == SPVAL
        ZINT(1,3,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,3,1:3) = [225.0, 125.0, 25.0]
        PMID(1,3,:) = 101325.0 * exp(-G * ZMID(1,3,:) / (287.0 * 285.0))
        PINT(1,3,:) = 101325.0 * exp(-G * ZINT(1,3,:) / (287.0 * 285.0))
        T(1,3,1:3) = [283.0, 284.0, spval]
        Q(1,3,1:3) = [0.0028, 0.0029, spval]

        QIN(1,3,1:3,1) = T(1,3,1:3)
        QIN(1,3,1:3,2) = Q(1,3,1:3)
        QIN(1,3,1:3,3) = [0.1, 0.2, spval]
        QIN(1,3,1:3,4) = [0.00001, 0.00002, spval]
        QIN(1,3,1:3,5) = [0.01, 0.02, spval]
        QIN(1,3,1:3,6) = [1.0, 2.0, spval]

        do n=1,NIN
            EXP_QFD(1,3,1,n) = QIN(1,3,2,n)
        end do

        ! Test Case 4: L == LM
        ZINT(1,4,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,4,1:3) = [225.0, 125.0, 60.0]
        PMID(1,4,:) = 101325.0 * exp(-G * ZMID(1,4,:) / (287.0 * 285.0))
        PINT(1,4,:) = 101325.0 * exp(-G * ZINT(1,4,:) / (287.0 * 285.0))
        T(1,4,1:3) = [283.0, 284.0, 285.0]
        Q(1,4,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,4,1:3,1) = T(1,4,1:3)
        QIN(1,4,1:3,2) = Q(1,4,1:3)
        QIN(1,4,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,4,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,4,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,4,1:3,6) = [1.0, 2.0, 3.0]

        do n=1,NIN
            EXP_QFD(1,4,1,n) = QIN(1,4,3,n)
        end do

        ! Test Case 5: L > LM && RHL > 1
        FIS(1,5) = 60.0 * G
        ZMID(1,5,1:3) = [300.0, 200.0, 100.0]
        ZINT(1,5,1:4) = [350.0, 250.0, 150.0, 60.0]
        PMID(1,5,:) = 101325.0 * exp(-G * ZMID(1,5,:) / (287.0 * 285.0))
        PINT(1,5,:) = 101325.0 * exp(-G * ZINT(1,5,:) / (287.0 * 285.0))
        T(1,5,1:3) = [283.0, 284.0, 285.0]
        Q(1,5,1:3) = [0.009, 0.009, 0.009]

        QIN(1,5,1:3,1) = T(1,5,1:3)
        QIN(1,5,1:3,2) = Q(1,5,1:3)
        QIN(1,5,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,5,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,5,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,5,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,5,1,1) = 284.796295166
        EXP_QFD(1,5,1,2) = 0.008455578
        EXP_QFD(1,5,1,3) = 0.25
        EXP_QFD(1,5,1,4) = spval
        EXP_QFD(1,5,1,5) = spval
        EXP_QFD(1,5,1,6) = spval

        ! Test Case 6: L > LM && RHL < RHmin
        FIS(1,6) = 60.0 * G
        ZMID(1,6,1:3) = [300.0, 200.0, 100.0]
        ZINT(1,6,1:4) = [350.0, 250.0, 150.0, 60.0]
        PMID(1,6,:) = 101325.0 * exp(-G * ZMID(1,6,:) / (287.0 * 285.0))
        PINT(1,6,:) = 101325.0 * exp(-G * ZINT(1,6,:) / (287.0 * 285.0))
        T(1,6,1:3) = [283.0, 284.0, 285.0]
        Q(1,6,1:3) = [1.0e-9, 1.0e-9, 1.0e-9]

        QIN(1,6,1:3,1) = T(1,6,1:3)
        QIN(1,6,1:3,2) = Q(1,6,1:3)
        QIN(1,6,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,6,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,6,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,6,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,6,1,1) = 284.796295166
        EXP_QFD(1,6,1,2) = 0.0
        EXP_QFD(1,6,1,3) = 0.25
        EXP_QFD(1,6,1,4) = spval
        EXP_QFD(1,6,1,5) = spval
        EXP_QFD(1,6,1,6) = spval

        ! Test Case 7: L > LM && RHmin < RHL < 1
        FIS(1,7) = 60.0 * G
        ZMID(1,7,1:3) = [300.0, 200.0, 100.0]
        ZINT(1,7,1:4) = [350.0, 250.0, 150.0, 60.0]
        PMID(1,7,:) = 101325.0 * exp(-G * ZMID(1,7,:) / (287.0 * 285.0))
        PINT(1,7,:) = 101325.0 * exp(-G * ZINT(1,7,:) / (287.0 * 285.0))
        T(1,7,1:3) = [283.0, 284.0, 285.0]
        Q(1,7,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,7,1:3,1) = T(1,7,1:3)
        QIN(1,7,1:3,2) = Q(1,7,1:3)
        QIN(1,7,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,7,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,7,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,7,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,7,1,1) = 284.796295166
        EXP_QFD(1,7,1,2) = 0.003032856
        EXP_QFD(1,7,1,3) = 0.25
        EXP_QFD(1,7,1,4) = spval
        EXP_QFD(1,7,1,5) = spval
        EXP_QFD(1,7,1,6) = spval

        call FDLVL_MASS(ITYPE,NFD,PTFD,HTFD,NIN,QIN,QTYPE,QFD)

        do j = 1, ntests
            do n = 1, NIN
                if (abs(QFD(1,j,1,n)-EXP_QFD(1,j,1,n)) > tol) then 
                    print *, "Test ", j, " failed for value ", n, ". Expected: ", &
                        EXP_QFD(1,j,1,n), ", but got: ", QFD(1,j,1,n)
                    res = 1
                end if
            end do
        end do

        deallocate(T,Q,ZMID,PMID,PINT,ZINT,FIS,LMH)
    end subroutine test_not_gridtype_A_not_gfs_itype1

    subroutine test_not_gridtype_A_not_gfs_itype2(res)
        use params_mod, only: G
        integer, parameter :: ntests = 4
        integer, parameter :: nlevs = 3
        integer, parameter :: NFD = 1, NIN = 6
        !
        integer, intent(inout) :: res
        integer :: j, n
        integer :: ITYPE(NFD)
        real :: PTFD(NFD), HTFD(NFD), QIN(1,ntests,nlevs,NIN)
        character :: QTYPE(NIN)
        real :: QFD(1, ntests, NFD, NIN)
        real :: EXP_QFD(1, ntests, NFD, NIN)

        ! Tests with modelname != 'GFS', gridtype != 'A', and ITYPE == 2
        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        ista_m = 1
        iend_m = 1
        jsta_m = 1
        jend_m = ntests
        lm = nlevs
        spval = 9.9e10
        modelname = 'GFS'
        gridtype = 'B'

        ! AGL levels are used
        ITYPE = 2

        ! Use all valid QTYPEs + 1 invalid.
        QTYPE(1) = "T"      ! Temperature
        QTYPE(2) = "Q"      ! Specific Humidity
        QTYPE(3) = "K"      ! Turbulent Kinetic Energy
        ! Not checked for in subroutine
        QTYPE(4) = "C"      ! 5 Cloud Species
        QTYPE(5) = "W"      ! Vertical Velocity or Omega
        QTYPE(6) = "?"      ! Invalid

        allocate(T(ista:iend,jsta:jend,lm))
        allocate(Q(ista:iend,jsta:jend,lm))
        allocate(ZMID(ista:iend,jsta:jend,lm))
        allocate(PMID(ista:iend,jsta:jend,lm))
        allocate(PINT(ista:iend,jsta:jend,lm+1))
        allocate(ZINT(ista:iend,jsta:jend,lm+1))
        allocate(FIS(ista:iend,jsta:jend))
        allocate(LMH(ista:iend,jsta:jend))

        LMH = LM
        HTFD = 50.0
        PTFD = 101325.0 * exp(-G * HTFD / (287.0 * 285.0))
        FIS = 0.0

        ! Test Case 1: L < LM and QIN(1,1,L,N) < SPVAL and QIN(1,1,L+1,N) < SPVAL
        ZINT(1,1,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,1,1:3) = [225.0, 125.0, 25.0]
        PMID(1,1,:) = 101325.0 * exp(-G * ZMID(1,1,:) / (287.0 * 285.0))
        PINT(1,1,:) = 101325.0 * exp(-G * ZINT(1,1,:) / (287.0 * 285.0))
        T(1,1,1:3) = [283.0, 284.0, 285.0]
        Q(1,1,1:3) = [0.0028, 0.0029, 0.0030]

        QIN(1,1,1:3,1) = T(1,1,1:3)
        QIN(1,1,1:3,2) = Q(1,1,1:3)
        QIN(1,1,1:3,3) = [0.1, 0.2, 0.3]
        QIN(1,1,1:3,4) = [0.00001, 0.00002, 0.00003]
        QIN(1,1,1:3,5) = [0.01, 0.02, 0.03]
        QIN(1,1,1:3,6) = [1.0, 2.0, 3.0]

        EXP_QFD(1,1,1,1) = 284.75
        EXP_QFD(1,1,1,2) = 2.97500007E-03
        EXP_QFD(1,1,1,3) = 0.275000006
        EXP_QFD(1,1,1,4) = 2.74999984E-05
        EXP_QFD(1,1,1,5) = 2.74999999E-02
        EXP_QFD(1,1,1,6) = 2.75

        ! Test Case 2: L < LM and QIN(1,2,L,N) == SPVAL
        ZINT(1,2,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,2,1:3) = [225.0, 125.0, 25.0]
        PMID(1,2,:) = 101325.0 * exp(-G * ZMID(1,2,:) / (287.0 * 285.0))
        PINT(1,2,:) = 101325.0 * exp(-G * ZINT(1,2,:) / (287.0 * 285.0))
        T(1,2,1:3) = [283.0, spval, 285.0]
        Q(1,2,1:3) = [0.0028, spval, 0.0030]

        QIN(1,2,1:3,1) = T(1,2,1:3)
        QIN(1,2,1:3,2) = Q(1,2,1:3)
        QIN(1,2,1:3,3) = [0.1, spval, 0.3]
        QIN(1,2,1:3,4) = [0.00001, spval, 0.00003]
        QIN(1,2,1:3,5) = [0.01, spval, 0.03]
        QIN(1,2,1:3,6) = [1.0, spval, 3.0]

        do n=1,NIN
            EXP_QFD(1,2,1,n) = QIN(1,2,3,n)
        end do

        ! Test Case 3: L < LM and QIN(1,3,L,N) < SPVAL and QIN(1,3,L+1,N) == SPVAL
        ZINT(1,3,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,3,1:3) = [225.0, 125.0, 25.0]
        PMID(1,3,:) = 101325.0 * exp(-G * ZMID(1,3,:) / (287.0 * 285.0))
        PINT(1,3,:) = 101325.0 * exp(-G * ZINT(1,3,:) / (287.0 * 285.0))
        T(1,3,1:3) = [283.0, 284.0, spval]
        Q(1,3,1:3) = [0.0028, 0.0029, spval]

        QIN(1,3,1:3,1) = T(1,3,1:3)
        QIN(1,3,1:3,2) = Q(1,3,1:3)
        QIN(1,3,1:3,3) = [0.1, 0.2, spval]
        QIN(1,3,1:3,4) = [0.00001, 0.00002, spval]
        QIN(1,3,1:3,5) = [0.01, 0.02, spval]
        QIN(1,3,1:3,6) = [1.0, 2.0, spval]

        do n=1,NIN
            EXP_QFD(1,3,1,n) = QIN(1,3,2,n)
        end do

        ! Test Case 4: L == LM
        ZINT(1,4,1:4) = [275.0, 175.0, 75.0, 0.0]
        ZMID(1,4,1:3) = [225.0, 125.0, 60.0]
        PMID(1,4,:) = 101325.0 * exp(-G * ZMID(1,4,:) / (287.0 * 285.0))
        PINT(1,4,:) = 101325.0 * exp(-G * ZINT(1,4,:) / (287.0 * 285.0))
        T(1,4,1:3) = [283.4, 284.4, 285.4]
        Q(1,4,1:3) = [0.00284, 0.00294, 0.00304]

        QIN(1,4,1:3,1) = T(1,4,1:3)
        QIN(1,4,1:3,2) = Q(1,4,1:3)
        QIN(1,4,1:3,3) = [0.14, 0.24, 0.34]
        QIN(1,4,1:3,4) = [0.000014, 0.000024, 0.000034]
        QIN(1,4,1:3,5) = [0.014, 0.024, 0.034]
        QIN(1,4,1:3,6) = [1.4, 2.4, 3.4]

        do n=1,NIN
            EXP_QFD(1,4,1,n) = QIN(1,4,3,n)
        end do


        call FDLVL_MASS(ITYPE,NFD,PTFD,HTFD,NIN,QIN,QTYPE,QFD)

        do j = 1, ntests
            do n = 1, NIN
                if (abs(QFD(1,j,1,n)-EXP_QFD(1,j,1,n)) > tol) then 
                    print *, "Test ", j, " failed for value ", n, ". Expected: ", &
                        EXP_QFD(1,j,1,n), ", but got: ", QFD(1,j,1,n)
                    res = 1
                end if
            end do
        end do
        
        deallocate(T,Q,ZMID,PMID,PINT,ZINT,FIS,LMH)
    end subroutine test_not_gridtype_A_not_gfs_itype2
end program test_fdlvl_mass


