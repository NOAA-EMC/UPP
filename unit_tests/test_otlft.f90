! This is a test program for UPP.
!
! This program tests the OTLFT() subroutine
!
! Alyson Stahl, 12/2026
program test_otlft
    use vrbls2d,    only: T500
    use lookup_mod, only: THL, RDTH, JTB, QS0, SQS, RDQ, ITB, PTBL, &
                            PL, RDP, THE0, STHE, RDTHE, TTBL
    use ctlblk_mod, only: JSTA, JEND, spval, ISTA, IEND
    use table_upp_mod, only: TABLE
    implicit none

    real, parameter :: tol = 1.0e-6
    !
    integer :: res = 0

    interface
        subroutine OTLFT(PBND,TBND,QBND,SLINDX)
            use ctlblk_mod, only: ista, iend, jsta, jend
            real, dimension(ista:iend,jsta:jend), intent(in)  :: PBND, TBND, QBND
            real, intent(out) :: SLINDX(ista:iend,jsta:jend)
        end subroutine OTLFT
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
        integer, parameter :: ntests = 3
        !
        integer :: i
        real :: PBND(1, 1:ntests), QBND(1, 1:ntests), TBND(1, 1:ntests)
        real :: SLINDX(1, 1:ntests)
        real :: EXP_SLINDX(1, 1:ntests)
        
        ! This tests the case where the calculated table indices stay within the table 
        ! boundaries and do not need to be adjusted.
        ! - 1 <= IQTB < ITB
        ! - 1 <= IPTB < ITB
        ! - 1 <= ITTB < JTB
        ! - 1 <= ITHTB < JTB

        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        spval = 9.9e10
        
        allocate(T500(ista:iend, jsta:jend))
        T500 = 255.0

        ! Test Case 1: TPSP >= H5E4
        PBND(1,1) = 100000.0
        TBND(1,1) = 288.0
        QBND(1,1) = 0.008
        EXP_SLINDX(1,1) = 3.432281494
        
        ! Test Case 2: 0 < TPSP < H5E4
        PBND(1,2) = 100000.0
        TBND(1,2) = 288.0
        QBND(1,2) = 0.00025
        EXP_SLINDX(1,2) = 18.741165161
        
        ! Test Case 3: TBND == SPVAL
        PBND(1,3) = 100000.0
        TBND(1,3) = SPVAL
        QBND(1,3) = 0.008
        EXP_SLINDX(1,3) = SPVAL
        
        ! Set up the lookup tables that are used in OTLFT.
        thl = 210.0
        call TABLE(ptbl, ttbl, 10000.0, rdq, rdth, rdp, rdthe, pl, thl, qs0, sqs, sthe, the0)

        call OTLFT(PBND,TBND,QBND,SLINDX)

        do i = 1, ntests
            if (abs(SLINDX(1,i)-EXP_SLINDX(1,i)) > tol) then
                print *, "Test Case ", i, " failed. Expected: ", EXP_SLINDX(1,i), &
                            " but got: ", SLINDX(1,i)
                res = 1
            end if
        end do

        deallocate(t500)
    end subroutine test_indices_within_table

    subroutine test_itb_below_table(res)
        integer, intent(inout) :: res
        integer, parameter :: ntests = 1
        !
        integer :: i
        real :: PBND(1, 1:ntests), QBND(1, 1:ntests), TBND(1, 1:ntests)
        real :: SLINDX(1, 1:ntests)
        real :: EXP_SLINDX(1, 1:ntests)
        
        ! This tests the case where the calculated table indices fall below the table 
        ! boundaries for ITB and need to be adjusted.
        ! - IQTB < 1
        ! - IPTB < 1
        ! - 1 <= ITTB < JTB
        ! - 1 <= ITHTB < JTB

        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        spval = 9.9e10
        
        allocate(T500(ista:iend, jsta:jend))
        T500 = 255.0

        ! Test Case 1: TPSP >= H5E4
        PBND(1,1) = 100000.0
        TBND(1,1) = 300.0
        QBND(1,1) = 0.0005
        EXP_SLINDX(1,1) = -22.600982666

        ! Set up the lookup tables that are used in OTLFT.
        thl = 210.0
        call TABLE(ptbl, ttbl, 90000.0, rdq, rdth, rdp, rdthe, pl, thl, qs0, sqs, sthe, the0)

        call OTLFT(PBND,TBND,QBND,SLINDX)

        do i = 1, ntests
            if (abs(SLINDX(1,i)-EXP_SLINDX(1,i)) > tol) then
                print *, "Test Case ", i, " failed. Expected: ", EXP_SLINDX(1,i), &
                            " but got: ", SLINDX(1,i)
                res = 1
            end if
        end do

        deallocate(t500)
    end subroutine test_itb_below_table

    subroutine test_jtb_below_table(res)
        integer, intent(inout) :: res
        integer, parameter :: ntests = 1
        !
        integer :: i
        real :: PBND(1, 1:ntests), QBND(1, 1:ntests), TBND(1, 1:ntests)
        real :: SLINDX(1, 1:ntests)
        real :: EXP_SLINDX(1, 1:ntests)
        
        ! This tests the case where the calculated table indices fall below the table 
        ! boundaries for JTB and need to be adjusted.
        ! - 1 <= IQTB < ITB
        ! - 1 <= IPTB < ITB
        ! - ITTB < 1
        ! - ITHTB < 1

        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        spval = 9.9e10
        
        allocate(T500(ista:iend, jsta:jend))
        T500 = 255.0

        ! Test Case 1: TPSP <= 0
        PBND(1,1) = 100000.0
        TBND(1,1) = 280.0
        QBND(1,1) = 0.0
        EXP_SLINDX(1,1) = 8.809677124

        ! Set up the lookup tables that are used in OTLFT.    
        thl = 300.0
        call TABLE(ptbl, ttbl, 0.0, rdq, rdth, rdp, rdthe, pl, thl, qs0, sqs, sthe, the0)

        call OTLFT(PBND,TBND,QBND,SLINDX)

        do i = 1, ntests
            if (abs(SLINDX(1,i)-EXP_SLINDX(1,i)) > tol) then
                print *, "Test Case ", i, " failed. Expected: ", EXP_SLINDX(1,i), &
                            " but got: ", SLINDX(1,i)
                res = 1
            end if
        end do

        deallocate(t500)
    end subroutine test_jtb_below_table

    subroutine test_itb_above_table(res)
        integer, intent(inout) :: res
        integer, parameter :: ntests = 1
        !
        integer :: i
        real :: PBND(1, 1:ntests), QBND(1, 1:ntests), TBND(1, 1:ntests)
        real :: SLINDX(1, 1:ntests)
        real :: EXP_SLINDX(1, 1:ntests)
        
        ! This tests the case where the calculated table indices exceed the table 
        ! boundaries for ITB and need to be adjusted.
        ! - IQTB >= ITB
        ! - IPTB >= ITB
        ! - 1 <= ITTB < JTB
        ! - 1 <= ITHTB < JTB

        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        spval = 9.9e10
        
        allocate(T500(ista:iend, jsta:jend))
        T500 = 255.0

        ! Test Case 1: TPSP >= H5E4
        PBND(1,1) = 100000.0
        TBND(1,1) = 288.0
        QBND(1,1) = 0.008
        EXP_SLINDX(1,1) = -21.760467529
        
        ! Set up the lookup tables that are used in OTLFT.
        thl = 210.0
        call TABLE(ptbl, ttbl, 110000.0, rdq, rdth, rdp, rdthe, pl, thl, qs0, sqs, sthe, the0)

        call OTLFT(PBND,TBND,QBND,SLINDX)

        do i = 1, ntests
            if (abs(SLINDX(1,i)-EXP_SLINDX(1,i)) > tol) then
                print *, "Test Case ", i, " failed. Expected: ", EXP_SLINDX(1,i), &
                            " but got: ", SLINDX(1,i)
                res = 1
            end if
        end do

        deallocate(t500)
    end subroutine test_itb_above_table

    subroutine test_jtb_above_table(res)
        integer, intent(inout) :: res
        integer, parameter :: ntests = 1
        !
        integer :: i
        real :: PBND(1, 1:ntests), QBND(1, 1:ntests), TBND(1, 1:ntests)
        real :: SLINDX(1, 1:ntests)
        real :: EXP_SLINDX(1, 1:ntests)
        
        ! This tests the case where the calculated table indices exceed the table 
        ! boundaries for JTB and need to be adjusted.
        ! - 1 <= IQTB < ITB
        ! - 1 <= IPTB < ITB
        ! - ITTB >= JTB
        ! - ITHTB >= JTB

        ista = 1
        iend = 1
        jsta = 1
        jend = ntests
        spval = 9.9e10
        
        allocate(T500(ista:iend, jsta:jend))
        T500 = 255.0

        ! Test Case 1: TPSP >= H5E4
        PBND(1,1) = 50000.0
        TBND(1,1) = 305.0
        QBND(1,1) = 0.06

        EXP_SLINDX(1,1) = -52.050079346
        
        ! Set up the lookup tables that are used in OTLFT.
        thl = 210.0
        call TABLE(ptbl, ttbl, 46000.0, rdq, rdth, rdp, rdthe, pl, thl, qs0, sqs, sthe, the0)

        call OTLFT(PBND,TBND,QBND,SLINDX)

        do i = 1, ntests
            if (abs(SLINDX(1,i)-EXP_SLINDX(1,i)) > tol) then
                print *, "Test Case ", i, " failed. Expected: ", EXP_SLINDX(1,i), &
                            " but got: ", SLINDX(1,i)
                res = 1
            end if
        end do

        deallocate(t500)
    end subroutine test_jtb_above_table
end program test_otlft