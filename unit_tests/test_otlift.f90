! This is a test program for UPP.
!
! This program tests the OTLIFT() subroutine.
!
! Alyson Stahl, 11/2026
program test_otlift
    use vrbls3d,    only: PMID, T, Q
    use vrbls2d,    only: T500
    use masks,      only: LMH
    use lookup_mod, only: THL, RDTH, QS0, SQS, RDQ,PTBL, PL, &
                        RDP, THE0, STHE, RDTHE, TTBL
    use ctlblk_mod, only: JSTA, JEND, SPVAL, ISTA, IEND
    use table_upp_mod, only: TABLE
    implicit none

    real, parameter :: tol = 1.0e-6
    !
    integer :: res = 0

    interface
        subroutine OTLIFT(SLINDX)
            use ctlblk_mod, only: ista, iend, jsta, jend
            real,intent(out) :: SLINDX(ista:iend,jsta:jend)
        end subroutine OTLIFT
    end interface

    call test_indices_within_table(res)
    if (res .ne. 0) stop 10
    
    call test_itb_below_table(res)
    if (res .ne. 0) stop 20

    call test_jtb_below_table(res)
    if (res .ne. 0) stop 30
    
    call test_itb_above_table(res)
    if (res .ne. 0) stop 40

    call test_jtb_above_table(res)
    if (res .ne. 0) stop 50

    print *, "SUCCESS!"
contains
    subroutine test_indices_within_table(res)
        integer, intent(inout) :: res
        integer, parameter :: ntests = 2
        integer, parameter :: nlevs = 3
        !
        integer :: i
        real :: SLINDX(1, 1:ntests)
        real :: EXP_SLINDX(1, 1:ntests)
        !

        ! This tests the case where the calculated table indices stay within the table 
        ! boundaries and do not need to be adjusted.
        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        spval = 9.9e10
        
        allocate(pmid(ista:iend, jsta:jend, nlevs))
        allocate(t(ista:iend, jsta:jend, nlevs))
        allocate(q(ista:iend, jsta:jend, nlevs))
        allocate(t500(ista:iend, jsta:jend))
        allocate(lmh(ista:iend, jsta:jend))

        lmh = nlevs
        t500 = 255.0

        pmid(1,:,1) = 30000.0
        pmid(1,:,2) = 70000.0
        pmid(1,:,3) = 100000.0

        t(1,:,1) = 240.0
        t(1,:,2) = 270.0
        t(1,:,3) = 288.0

        ! Test Case 1: TPSP >= H5E4 (500 hPa)
        q(1,1,1) = 0.0005
        q(1,1,2) = 0.004
        q(1,1,3) = 0.008
        EXP_SLINDX(1,1) = 3.432281494

        ! Test Case 2: TPSP < H5E4 (500 hPa)
        q(1,2,1) = 0.0005
        q(1,2,2) = 0.004
        q(1,2,3) = 0.00005
        EXP_SLINDX(1,2) = 18.741165161

        ! Set up the lookup tables that are used in OTLIFT.
        thl = 210.0
        call TABLE(ptbl, ttbl, 10000.0, rdq, rdth, rdp, rdthe, pl, thl, qs0, sqs, sthe, the0)

        call OTLIFT(SLINDX)

        do i = 1, ntests
            if (abs(SLINDX(1,i)-EXP_SLINDX(1,i)) > tol) then
                print *, "Test Case ", i, " failed. Expected: ", EXP_SLINDX(1,i), &
                            " but got: ", SLINDX(1,i)
                res = 1
            end if
        end do

        deallocate(pmid, t, q, t500, lmh)
    end subroutine test_indices_within_table

    subroutine test_itb_below_table(res)
        integer, intent(inout) :: res
        integer, parameter :: ntests = 1
        integer, parameter :: nlevs = 3
        !
        integer :: i
        real :: SLINDX(1, 1:ntests)
        real :: EXP_SLINDX(1, 1:ntests)
        !

        ! This tests the case where the calculated table indices fall below the table 
        ! boundaries for ITB and need to be adjusted.
        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        spval = 9.9e10
        
        allocate(pmid(ista:iend, jsta:jend, nlevs))
        allocate(t(ista:iend, jsta:jend, nlevs))
        allocate(q(ista:iend, jsta:jend, nlevs))
        allocate(t500(ista:iend, jsta:jend))
        allocate(lmh(ista:iend, jsta:jend))

        lmh = nlevs
        t500 = 255.0

        pmid(1,:,1) = 30000.0
        pmid(1,:,2) = 70000.0
        pmid(1,:,3) = 100000.0

        t(1,:,1) = 240.0
        t(1,:,2) = 270.0
        t(1,:,3) = 300.0

        q(1,:,1) = 0.0005
        q(1,:,2) = 0.004
        q(1,:,3) = 0.0

        EXP_SLINDX(1,1) = -21.815917969

        thl = 210.0
        call TABLE(ptbl, ttbl, 90000.0, rdq, rdth, rdp, rdthe, pl, thl, qs0, sqs, sthe, the0)

        call OTLIFT(SLINDX)

        do i = 1, ntests
            if (abs(SLINDX(1,i)-EXP_SLINDX(1,i)) > tol) then
                print *, "Test Case ", i, " failed. Expected: ", EXP_SLINDX(1,i), &
                            " but got: ", SLINDX(1,i)
                res = 1
            end if
        end do

        deallocate(pmid, t, q, t500, lmh)
    end subroutine test_itb_below_table

    subroutine test_jtb_below_table(res)
        integer, intent(inout) :: res
        integer, parameter :: ntests = 1
        integer, parameter :: nlevs = 3
        !
        integer :: i
        real :: SLINDX(1, 1:ntests)
        real :: EXP_SLINDX(1, 1:ntests)
        !

        ! This tests the case where the calculated table indices fall below the table 
        ! boundaries for JTB and need to be adjusted.
        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        spval = 9.9e10
        
        allocate(pmid(ista:iend, jsta:jend, nlevs))
        allocate(t(ista:iend, jsta:jend, nlevs))
        allocate(q(ista:iend, jsta:jend, nlevs))
        allocate(t500(ista:iend, jsta:jend))
        allocate(lmh(ista:iend, jsta:jend))

        lmh = nlevs
        t500 = 255.0

        pmid(1,:,1) = 30000.0
        pmid(1,:,2) = 70000.0
        pmid(1,:,3) = 100000.0

        t(1,:,1) = 240.0
        t(1,:,2) = 270.0
        t(1,:,3) = 180.0

        q(1,:,1) = 0.0005
        q(1,:,2) = 0.004
        q(1,:,3) = 5.0e-6

        EXP_SLINDX(1,1) = 82.730926514

        thl = 210.0
        call TABLE(ptbl, ttbl, 50000.0, rdq, rdth, rdp, rdthe, pl, thl, qs0, sqs, sthe, the0)

        call OTLIFT(SLINDX)

        do i = 1, ntests
            if (abs(SLINDX(1,i)-EXP_SLINDX(1,i)) > tol) then
                print *, "Test Case ", i, " failed. Expected: ", EXP_SLINDX(1,i), &
                            " but got: ", SLINDX(1,i)
                res = 1
            end if
        end do

        deallocate(pmid, t, q, t500, lmh)
    end subroutine test_jtb_below_table

    subroutine test_itb_above_table(res)
        integer, intent(inout) :: res
        integer, parameter :: ntests = 1
        integer, parameter :: nlevs = 3
        !
        integer :: i
        real :: SLINDX(1, 1:ntests)
        real :: EXP_SLINDX(1, 1:ntests)
        !

        ! This tests the case where the calculated table indices exceed the table 
        ! boundaries for ITB and need to be adjusted.
        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        spval = 9.9e10
        
        allocate(pmid(ista:iend, jsta:jend, nlevs))
        allocate(t(ista:iend, jsta:jend, nlevs))
        allocate(q(ista:iend, jsta:jend, nlevs))
        allocate(t500(ista:iend, jsta:jend))
        allocate(lmh(ista:iend, jsta:jend))

        lmh = nlevs
        t500 = 255.0

        pmid(1,:,1) = 30000.0
        pmid(1,:,2) = 70000.0
        pmid(1,:,3) = 100000.0

        t(1,:,1) = 240.0
        t(1,:,2) = 270.0
        t(1,:,3) = 300.0

        q(1,:,1) = 0.0005
        q(1,:,2) = 0.004
        q(1,:,3) = 0.0

        EXP_SLINDX(1,1) = -14.853332520  

        thl = 210.0
        call TABLE(ptbl, ttbl, 110000.0, rdq, rdth, rdp, rdthe, pl, thl, qs0, sqs, sthe, the0)

        call OTLIFT(SLINDX)

        do i = 1, ntests
            if (abs(SLINDX(1,i)-EXP_SLINDX(1,i)) > tol) then
                print *, "Test Case ", i, " failed. Expected: ", EXP_SLINDX(1,i), &
                            " but got: ", SLINDX(1,i)
                res = 1
            end if
        end do

        deallocate(pmid, t, q, t500, lmh)
    end subroutine test_itb_above_table

    subroutine test_jtb_above_table(res)
        integer, intent(inout) :: res
        integer, parameter :: ntests = 1
        integer, parameter :: nlevs = 3
        !
        integer :: i
        real :: SLINDX(1, 1:ntests)
        real :: EXP_SLINDX(1, 1:ntests)
        !

        ! This tests the case where the calculated table indices exceed the table 
        ! boundaries for JTB and need to be adjusted.
        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        spval = 9.9e10
        
        allocate(pmid(ista:iend, jsta:jend, nlevs))
        allocate(t(ista:iend, jsta:jend, nlevs))
        allocate(q(ista:iend, jsta:jend, nlevs))
        allocate(t500(ista:iend, jsta:jend))
        allocate(lmh(ista:iend, jsta:jend))

        lmh = nlevs
        t500 = 255.0

        pmid(1,:,1) = 30000.0
        pmid(1,:,2) = 70000.0
        pmid(1,:,3) = 100000.0

        t(1,:,1) = 240.0
        t(1,:,2) = 270.0
        t(1,:,3) = 370.0

        q(1,:,1) = 0.0005
        q(1,:,2) = 0.004
        q(1,:,3) = 1.0

        EXP_SLINDX(1,1) = -170.020629883  

        thl = 210.0
        call TABLE(ptbl, ttbl, 110000.0, rdq, rdth, rdp, rdthe, pl, thl, qs0, sqs, sthe, the0)
        
        call OTLIFT(SLINDX)

        do i = 1, ntests
            if (abs(SLINDX(1,i)-EXP_SLINDX(1,i)) > tol) then
                print *, "Test Case ", i, " failed. Expected: ", EXP_SLINDX(1,i), &
                            " but got: ", SLINDX(1,i)
                res = 1
            end if
        end do

        deallocate(pmid, t, q, t500, lmh)
    end subroutine test_jtb_above_table

end program test_otlift
