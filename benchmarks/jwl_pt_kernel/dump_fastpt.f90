!> Fast PT (s_fast_pt) from the CW start on each cell: products volume fraction, pressure, temperature, steps, ok.
!! Usage: dump_fastpt cells_air.txt > fastpt_air.txt
program dump_fastpt

    use m_precision_select, only: wp
    use m_jwl_pt

    implicit none

    type(jwl_pt_parameters) :: mat
    real(wp)                :: c(6), pres, temp, aj, aa, c2
    integer                 :: ncell, i, u, nit
    logical                 :: ok
    character(len=256)      :: fin

    call get_command_argument(1, fin)
    open (newunit=u, file=trim(fin), status='old', action='read')
    read (u, *) mat%a, mat%b, mat%r1, mat%r2, mat%omega, mat%rho0, mat%t0, mat%cv_j, mat%cv_a, mat%gamma_a, mat%pi_a, mat%air
    mat%qv_j = 0._wp; mat%qv_a = 0._wp
    read (u, *) ncell
    do i = 1, ncell
        read (u, *) c
        call s_fast_pt(c(1), c(2), c(3), 0._wp, pt_rule_cw, mat, pres, temp, aj, aa, c2, ok, nit)
        print '(3ES25.16,I5,L2)', aj, pres, temp, nit, ok
    end do

end program dump_fastpt
