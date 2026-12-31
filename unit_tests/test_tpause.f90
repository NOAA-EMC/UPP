! This is a test program for UPP.
!
! This program tests the tpause() subroutine.
!
! Alyson Stahl, 12/2026
program test_tpause
    implicit none

    real, parameter :: tol = 1.0e-6
    integer, parameter :: ntests = 2
    integer, parameter :: km = 5
    ! 
    real :: p(km), u(km), v(km), t(km), h(km)
    real :: ptp, utp, vtp, ttp, htp, shrtp
    real, dimension(ntests) :: exp_ptp, exp_utp, exp_vtp, exp_ttp, exp_htp, exp_shrtp
    !
    integer :: i, res

    interface
        subroutine tpause(km,p,u,v,t,h,ptp,utp,vtp,ttp,htp,shrtp)
            integer, intent(in):: km
            real, intent(in), dimension(km):: p,u,v,t,h
            real, intent(out):: ptp,utp,vtp,ttp,htp,shrtp
        end subroutine tpause
    end interface

    res = 0

    ! Test Case 1: Tropopause level found.
    p = (/ 1.0e3, 3.0e3, 1.0e4, 2.0e4, 5.0e4 /)
    u = (/ 10.0, 15.0, 20.0, 25.0, 30.0 /)
    v = (/ -5.0, -3.0, 0.0, 4.0, 8.0 /)
    t = (/ 225.0, 220.0, 220.0, 232.0, 240.0 /)
    h = (/ 30000.0, 22000.0, 16000.0, 11000.0, 5500.0 /)
    
    exp_ptp(1) = 19784.482421875
    exp_utp(1) = 24.504505157
    exp_vtp(1) = 3.603603363
    exp_ttp(1) = 230.810806274
    exp_htp(1) = 11495.496093750
    exp_shrtp(1) = -0.001063596

    call tpause(km, p, u, v, t, h, ptp, utp, vtp, ttp, htp, shrtp)

    if (abs(ptp - exp_ptp(1)) > tol) then
        print *, "Test Case 1 Failed: ptp = ", ptp, " expected = ", exp_ptp(1)
        res = 1
    end if
    if (abs(utp - exp_utp(1)) > tol) then
        print *, "Test Case 1 Failed: utp = ", utp, " expected = ", exp_utp(1)
        res = 1
    end if
    if (abs(vtp - exp_vtp(1)) > tol) then
        print *, "Test Case 1 Failed: vtp = ", vtp, " expected = ", exp_vtp(1)
        res = 1
    end if
    if (abs(ttp - exp_ttp(1)) > tol) then
        print *, "Test Case 1 Failed: ttp = ", ttp, " expected = ", exp_ttp(1)
        res = 1
    end if
    if (abs(htp - exp_htp(1)) > tol) then
        print *, "Test Case 1 Failed: htp = ", htp, " expected = ", exp_htp(1)
        res = 1
    end if
    if (abs(shrtp - exp_shrtp(1)) > tol) then
        print *, "Test Case 1 Failed: shrtp = ", shrtp, " expected = ", exp_shrtp(1)
        res = 1
    end if

    if (res .ne. 0) stop 10

    ! Test Case 2: Tropopause level not found within the search range.
    p = (/ 1.0e3, 3.0e3, 1.0e4, 5.0e4, 9.0e4 /)
    u = (/ 10.0, 15.0, 20.0, 25.0, 30.0 /)
    v = (/ -5.0, -3.0, 0.0, 4.0, 8.0 /)
    t = (/ 230.0, 220.0, 244.0, 275.0, 288.0 /)
    h = (/ 30000.0, 22000.0, 16000.0, 5500.0, 1000.0 /)
    
    exp_ptp(2) = 10000.0
    exp_utp(2) = 20.0
    exp_vtp(2) = 0.0
    exp_ttp(2) = 244.0
    exp_htp(2) = 16000.0
    exp_shrtp(2) = -0.000506474

    call tpause(km, p, u, v, t, h, ptp, utp, vtp, ttp, htp, shrtp)
    
    if (abs(ptp - exp_ptp(2)) > tol) then
        print *, "Test Case 2 Failed: ptp = ", ptp, " expected = ", exp_ptp(2)
        res = 1
    end if
    if (abs(utp - exp_utp(2)) > tol) then
        print *, "Test Case 2 Failed: utp = ", utp, " expected = ", exp_utp(2)
        res = 1
    end if
    if (abs(vtp - exp_vtp(2)) > tol) then
        print *, "Test Case 2 Failed: vtp = ", vtp, " expected = ", exp_vtp(2)
        res = 1
    end if
    if (abs(ttp - exp_ttp(2)) > tol) then
        print *, "Test Case 2 Failed: ttp = ", ttp, " expected = ", exp_ttp(2)
        res = 1
    end if
    if (abs(htp - exp_htp(2)) > tol) then
        print *, "Test Case 2 Failed: htp = ", htp, " expected = ", exp_htp(2)
        res = 1
    end if
    if (abs(shrtp - exp_shrtp(2)) > tol) then
        print *, "Test Case 2 Failed: shrtp = ", shrtp, " expected = ", exp_shrtp(2)
        res = 1
    end if

    if (res .ne. 0) stop 20

    print *, "SUCCESS!"
end program test_tpause