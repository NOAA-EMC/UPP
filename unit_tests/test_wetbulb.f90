! This is a test program for UPP.
!
! This program tests the WETBULB() subroutine
!
! Alyson Stahl, 12/2026
program test_wetbulb
    use lookup_mod, only: thl, rdth, jtb, qs0, sqs, rdq, itb, ptbl, plq, ttbl, &
                            pl, rdp, the0, sthe, rdthe, ttblq, itbq, jtbq,  & 
                            rdpq, the0q, stheq, rdtheq
    use ctlblk_mod, only: jsta, jend, im, jsta_2l, jend_2u, lm, spval, ista, iend, &
                            ista_2l, iend_2u
    use table_upp_mod, only: TABLE
    use tableq_upp_mod, only: TABLEQ
    implicit none

    real, parameter :: tol = 1.0e-6
    !
    integer :: res = 0
    real :: pt
    
    interface 
        subroutine WETBULB(T,Q,PMID,HTM,KARR,TWET)
            use ctlblk_mod, only: jsta, jend, im, jsta_2l, jend_2u, lm, spval, ista, &
                                    iend, ista_2l, iend_2u
            real, dimension(ista_2l:iend_2u,jsta_2l:jend_2u,LM), intent(in) :: T, Q, &
                                                                            PMID,HTM
            integer,dimension(ista:iend,jsta:jend), intent(in)  :: KARR
            real, dimension(ista_2l:iend_2u,jsta_2l:jend_2u,LM), intent(out) :: TWET                                 
        end subroutine
    end interface

    ! Generate lookup tables used by all tests
    thl = 280.0
    pt = 69000.0
    plq = 70000.0

    call TABLE(ptbl, ttbl, pt, rdq, rdth, rdp, rdthe, pl, thl, qs0, sqs, sthe, the0)
    call TABLEQ(ttblq, rdpq, rdtheq, plq, thl, stheq, the0q)

    call test_low_pressure_only(res)
    if (res .ne. 0) stop 10

    call test_high_pressure_only(res)
    if (res .ne. 0) stop 20

    call test_mixed_pressure(res)
    if (res .ne. 0) stop 30

    print *, "SUCCESS!"
contains 
    subroutine test_low_pressure_only(res)
        integer, intent(inout) :: res
        !
        integer, parameter :: ntests = 5
        integer, parameter :: npts = 5
        !
        real :: T(1,npts,ntests), Q(1,npts,ntests), PMID(1,npts,ntests), HTM(1,npts,ntests)
        integer :: KARR(1,npts) ! No longer used in subroutine
        real :: TWET(1,npts,ntests), EXP_TWET(1,npts,ntests)
        !
        real :: pt
        integer :: J, L

        ! Tests cases where KNUML > 0 and KNUMH = 0

        ! Grid dimensions
        ista_2l = 1
        iend_2u = 1
        ista = 1
        iend = 1
        jsta_2l = 1
        jend_2u = npts
        jsta = 1
        jend = npts
        lm = ntests
        spval = 9.9e10

        TWET = 0.0 
        KARR = 0.0 ! No longer used in the subroutine

        ! Test Case 1: Happy path 
        PMID(:,:,1) = 69500.0
        HTM(:,:,1) = 1.0
        T(:,:,1) = (thl + 20.0 / rdth) * (69500.0 / 100000.0)**0.28589641
        Q(:,:,1) = QS0(21) + 0.03 * SQS(21)
        EXP_TWET(:,:,1) = 264.470001221

        ! Test Case 2: Table indices (ITTB1 and IQTBK) clamped at boundaries 
        !   - (1,1,2): clips ITTB1 = 1
        !   - (1,2,2): clips ITTB1 = JTB-1
        !   - (1,3,2): clips IQTBK = 1
        !   - (1,4,2): clips IQTBK = ITB-1
        PMID(:,:,2) = 69500.0
        HTM(:,:,2) = 1.0

        T(:,:,2) = (thl + 20.0 / rdth) * (69500.0 / 100000.0)**0.28589641
        T(1,1,2) = 278.0 * (69500.0 / 100000.0)**0.28589641
        T(1,2,2) = 367.0 * (69500.0 / 100000.0)**0.28589641

        Q(:,:,2) = QS0(21) + 0.03 * SQS(21)
        Q(1,1,2) = QS0(1) + 0.03 * SQS(1)
        Q(1,2,2) = QS0(JTB-1) + 0.03 * SQS(JTB-1)
        Q(1,3,2) = 0.0
        Q(1,4,2) = QS0(21) + 1.02 * SQS(21)
        
        EXP_TWET(1,1,2) = 251.313568115
        EXP_TWET(1,2,2) = 328.856811523
        EXP_TWET(1,3,2) = 258.911773682
        EXP_TWET(1,4,2) = 281.858123779
        EXP_TWET(1,5,2) = 264.470001221

        ! Test Case 3: One grid point has HTM < 1.0
        PMID(:,:,3) = 69500.0
        HTM(:,:,3) = 1.0
        HTM(1,1,3) = 0.0
        T(:,:,3) = (thl + 20.0 / rdth) * (69500.0 / 100000.0)**0.28589641
        Q(:,:,3) = QS0(21) + 0.03 * SQS(21)

        EXP_TWET(:,:,3) = 264.470001221
        EXP_TWET(1,1,3) = 252.353271484

        ! Test Case 4: T contains SPVAL at one grid point
        PMID(:,:,4) = 69500.0
        HTM(:,:,4) = 1.0
        T(:,:,4) = (thl + 20.0 / rdth) * (69500.0 / 100000.0)**0.28589641
        T(1,1,4) = spval
        Q(:,:,4) = QS0(21) + 0.03 * SQS(21)
        
        EXP_TWET(:,:,4) = 264.470001221
        EXP_TWET(1,1,4) = 328.856811523

        ! Test Case 5: PMID contains SPVAL at one grid point
        PMID(:,:,5) = 69500.0
        PMID(1,1,5) = spval
        HTM(:,:,5) = 1.0
        T(:,:,5) = (thl + 20.0 / rdth) * (69500.0 / 100000.0)**0.28589641
        Q(:,:,5) = QS0(21) + 0.03 * SQS(21)

        EXP_TWET(:,:,5) = 264.470001221
        EXP_TWET(1,1,5) = 0.0
        
        call WETBULB(T,Q,PMID,HTM,KARR,TWET)

        do L=1,ntests
            do J=1,npts
                if (abs(TWET(1,J,L) - EXP_TWET(1,J,L)) > tol) then
                    print *, "Test ", L, " failed at point ", J, ". Expected: ", &
                        EXP_TWET(1,J,L), ", but got: ", TWET(1,J,L)
                    res = 1
                end if
            end do
        end do
    end subroutine test_low_pressure_only

    subroutine test_high_pressure_only(res)
        integer, intent(inout) :: res
        !
        integer, parameter :: ntests = 5
        integer, parameter :: npts = 5
        !
        real :: T(1,npts,ntests), Q(1,npts,ntests), PMID(1,npts,ntests), HTM(1,npts,ntests)
        integer :: KARR(1,npts) ! No longer used in subroutine
        real :: TWET(1,npts,ntests), EXP_TWET(1,npts,ntests)
        !
        real :: pt
        integer :: J, L

        ! Tests cases where KNUML = 0 and KNUMH > 0

        ! Grid dimensions
        ista_2l = 1
        iend_2u = 1
        ista = 1
        iend = 1
        jsta_2l = 1
        jend_2u = npts
        jsta = 1
        jend = npts
        lm = ntests
        spval = 9.9e10

        TWET = 0.0 
        KARR = 0.0 ! No longer used in the subroutine

        ! Test Case 1: Happy path 
        PMID(:,:,1) = 70500.0
        HTM(:,:,1) = 1.0
        T(:,:,1) = (thl + 20.0 / rdth) * (70500.0 / 100000.0)**0.28589641
        Q(:,:,1) = QS0(21) + 0.03 * SQS(21)
        EXP_TWET(:,:,1) = 265.263702393

        ! Test Case 2: Table indices (ITTB1 and IQTBK) clamped at boundaries 
        !   - (1,1,2): clips ITTB1 = 1
        !   - (1,2,2): clips ITTB1 = JTB-1
        !   - (1,3,2): clips IQTBK = 1
        !   - (1,4,2): clips IQTBK = ITB-1
        PMID(:,:,2) = 70500.0
        HTM(:,:,2) = 1.0

        T(:,:,2) = (thl + 20.0 / rdth) * (70500.0 / 100000.0)**0.28589641
        T(1,1,2) = 278.0 * (70500.0 / 100000.0)**0.28589641
        T(1,2,2) = 367.0 * (70500.0 / 100000.0)**0.28589641

        Q(:,:,2) = QS0(21) + 0.03 * SQS(21)
        Q(1,1,2) = QS0(1) + 0.03 * SQS(1)
        Q(1,2,2) = QS0(JTB-1) + 0.03 * SQS(JTB-1)
        Q(1,3,2) = 0.0
        Q(1,4,2) = QS0(21) + 1.02 * SQS(21)
        
        EXP_TWET(1,1,2) = 253.385467529
        EXP_TWET(1,2,2) = 294.065734863
        EXP_TWET(1,3,2) = 259.775238037
        EXP_TWET(1,4,2) = 282.431671143
        EXP_TWET(1,5,2) = 265.263702393

        ! Test Case 3: One grid point has HTM < 1.0
        PMID(:,:,3) = 70500.0
        HTM(:,:,3) = 1.0
        HTM(1,1,3) = 0.0
        T(:,:,3) = (thl + 20.0 / rdth) * (70500.0 / 100000.0)**0.28589641
        Q(:,:,3) = QS0(21) + 0.03 * SQS(21)

        EXP_TWET(:,:,3) = 265.263702393
        EXP_TWET(1,1,3) = 253.385467529

        ! Test Case 4: T contains SPVAL at one grid point
        PMID(:,:,4) = 70500.0
        HTM(:,:,4) = 1.0
        T(:,:,4) = (thl + 20.0 / rdth) * (70500.0 / 100000.0)**0.28589641
        T(1,1,4) = spval
        Q(:,:,4) = QS0(21) + 0.03 * SQS(21)
        
        EXP_TWET(:,:,4) = 265.263702393
        EXP_TWET(1,1,4) = 294.065734863 

        ! Test Case 5: PMID contains SPVAL at one grid point
        PMID(:,:,5) = 70500.0
        PMID(1,1,5) = spval
        HTM(:,:,5) = 1.0
        T(:,:,5) = (thl + 20.0 / rdth) * (70500.0 / 100000.0)**0.28589641
        Q(:,:,5) = QS0(21) + 0.03 * SQS(21)

        EXP_TWET(:,:,5) = 265.263702393
        EXP_TWET(1,1,5) = 0.0
        
        call WETBULB(T,Q,PMID,HTM,KARR,TWET)

        do L=1,ntests
            do J=1,npts
                if (abs(TWET(1,J,L) - EXP_TWET(1,J,L)) > tol) then
                    print *, "Test ", L, " failed at point ", J, ". Expected: ", &
                        EXP_TWET(1,J,L), ", but got: ", TWET(1,J,L)
                    res = 1
                end if
            end do
        end do
    end subroutine test_high_pressure_only

    subroutine test_mixed_pressure(res)
        integer, intent(inout) :: res
        !
        integer, parameter :: ntests = 2
        integer, parameter :: npts = 5
        !
        real :: T(1,npts,ntests), Q(1,npts,ntests), PMID(1,npts,ntests), HTM(1,npts,ntests)
        integer :: KARR(1,npts) ! No longer used in subroutine
        real :: TWET(1,npts,ntests), EXP_TWET(1,npts,ntests)
        !
        integer :: J, L

        ! Tests cases where KNUML > 0 and KNUMH > 0

        ! Grid dimensions
        ista_2l = 1
        iend_2u = 1
        ista = 1
        iend = 1
        jsta_2l = 1
        jend_2u = npts
        jsta = 1
        jend = npts
        lm = ntests
        spval = 9.9e10

        TWET = 0.0 
        KARR = 0.0 ! No longer used in the subroutine

        ! Test Case 1: Happy path 
        PMID(:,:,1) = 70500.0
        PMID(1,1,1) = 69500.0
        HTM(:,:,1) = 1.0
        T(:,:,1) = (thl + 20.0 / rdth) * (PMID(:,:,1) / 100000.0)**0.28589641
        Q(:,:,1) = QS0(21) + 0.03 * SQS(21)
        EXP_TWET(:,:,1) = 265.263702393
        EXP_TWET(1,1,1) = 264.470001221

        ! Test Case 2: Table indices (ITTB1 and IQTBK) clamped at boundaries 
        !   - (1,1,2): clips ITTB1 = 1
        !   - (1,2,2): clips ITTB1 = JTB-1
        !   - (1,3,2): clips IQTBK = 1
        !   - (1,4,2): clips IQTBK = ITB-1
        PMID(:,:,2) = 70500.0
        PMID(1,1,2) = 69500.0
        HTM(:,:,2) = 1.0

        T(:,:,2) = (thl + 20.0 / rdth) * (PMID(:,:,2) / 100000.0)**0.28589641
        T(1,1,2) = 278.0 * (69500.0 / 100000.0)**0.28589641
        T(1,2,2) = 367.0 * (70500.0 / 100000.0)**0.28589641

        Q(:,:,2) = QS0(21) + 0.03 * SQS(21)
        Q(1,1,2) = QS0(1) + 0.03 * SQS(1)
        Q(1,2,2) = QS0(JTB-1) + 0.03 * SQS(JTB-1)
        Q(1,3,2) = 0.0
        Q(1,4,2) = QS0(21) + 1.02 * SQS(21)

        EXP_TWET(1,1,2) = 251.313568115
        EXP_TWET(1,2,2) = 294.065734863
        EXP_TWET(1,3,2) = 259.775238037
        EXP_TWET(1,4,2) = 282.431671143
        EXP_TWET(1,5,2) = 265.263702393
        
        call WETBULB(T,Q,PMID,HTM,KARR,TWET)

        do L=1,ntests
            do J=1,npts
                if (abs(TWET(1,J,L) - EXP_TWET(1,J,L)) > tol) then
                    print *, "Test ", L, " failed at point ", J, ". Expected: ", &
                        EXP_TWET(1,J,L), ", but got: ", TWET(1,J,L)
                    res = 1
                end if
            end do
        end do
    end subroutine test_mixed_pressure
end program test_wetbulb

