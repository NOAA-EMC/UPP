! This is a test program for UPP.
!
! This program tests the rsearch1() subroutine.
!
! Alyson Stahl, 12/2026

program test_rsearch1
    implicit none

    integer :: res = 0

    interface
        subroutine rsearch1(km1,z1,km2,z2,l2)
            integer, intent(in):: km1, km2
            real, intent(in):: z1(km1), z2(km2)
            integer, intent(out):: l2(km2)
        end subroutine 
    end interface

    call test_ascending(res)
    if (res .ne. 0) stop 10

    call test_descending(res)
    if (res .ne. 0) stop 20

    print *, "SUCCESS!"
contains
    subroutine test_ascending(res)
        integer, intent(inout) :: res
        !
        integer, parameter :: ntests = 6
        integer, parameter :: km1 = 10, km2 = ntests
        !
        integer :: i
        real :: z1(km1), z2(km2)
        integer :: l2(km2), exp_l2(km2)

        ! Tests cases where z1 is monotonically ascending.
        ! Exercises sub-branches of the z1(1) <= z1(km1) branch.
        z1(1) = 1.0
        do i = 2, km1
            z1(i) = z1(i-1) + 0.5
        end do

        l2 = 0
        exp_l2 = 0

        ! Test Case 1: Search value within the sequence. z1(1) < z2 < z1(km1)
        z2(1) = z1(6) - 0.15
        exp_l2(1) = 5

        ! Test Case 2: Search value is equal to a value in z1.
        z2(2) = z1(8)
        exp_l2(2) = 8

        ! Test Case 3: Search value is equal to starting value of sequence.
        z2(3) = z1(1)
        exp_l2(3) = 1

        ! Test Case 4: Search value is below the range of the sequence.
        z2(4) = z1(1) - 0.4
        exp_l2(4) = 1

        ! Test Case 5: Search value is equal to end value of sequence.
        z2(5) = z1(km1)
        exp_l2(5) = km1

        ! Test Case 6: Search value is above the range of the sequence.
        z2(6) = z1(km1) + 0.1
        exp_l2(6) = km1

        call rsearch1(km1, z1, km2, z2, l2)

        do i = 1, ntests
            if (l2(i) .ne. exp_l2(i)) then
                print *, "Test Case ", i, " failed. Expected: ", exp_l2(i), " but got: ", l2(i)
                res = 1
            end if
        end do
        
    end subroutine test_ascending

    subroutine test_descending(res)
        integer, intent(inout) :: res
        !
        integer, parameter :: ntests = 6
        integer, parameter :: km1 = 10, km2 = ntests
        !
        integer :: i
        real :: z1(km1), z2(km2)
        integer :: l2(km2), exp_l2(km2)

        ! Tests cases where z1 is monotonically descending.
        ! Exercises sub-branches of the z1(1) > z1(km1) branch.
        z1(1) = 15.0
        do i = 2, km1
            z1(i) = z1(i-1) - 0.5
        end do
        ! Test Case 1: Search value within the sequence. z1(km1) < z2 < z1(1)
        z2(1) = z1(6) - 0.15
        exp_l2(1) = 6

        ! Test Case 2: Search value is equal to a value in z1.
        z2(2) = z1(8)
        exp_l2(2) = 7

        ! Test Case 3: Search value is equal to starting value of sequence.
        z2(3) = z1(1)
        exp_l2(3) = 1

        ! Test Case 4: Search value is below the range of the sequence.
        z2(4) = z1(1) - 0.4
        exp_l2(4) = 1

        ! Test Case 5: Search value is equal to end value of sequence.
        z2(5) = z1(km1)
        exp_l2(5) = km1-1

        ! Test Case 6: Search value is above the range of the sequence.
        z2(6) = z1(km1) + 0.1
        exp_l2(6) = km1-1
        
        call rsearch1(km1, z1, km2, z2, l2)

        do i = 1, ntests
            if (l2(i) .ne. exp_l2(i)) then
                print *, "Test Case ", i, " failed. Expected: ", exp_l2(i), " but got: ", l2(i)
                res = 1
            end if
        end do
    end subroutine test_descending
end program test_rsearch1