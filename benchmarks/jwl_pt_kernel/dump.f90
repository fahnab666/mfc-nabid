!> Rule outputs per cell for the cross-check against the paper's Python: CW (p, T), products fraction of each rule.
program dump
    use m_precision_select, only: wp
    use m_jwl_pt
    implicit none
    type(jwl_pt_parameters) :: mat
    real(wp) :: c(6), p, t, aj, aa
    integer :: n, i, k, u
    logical :: ok
    integer, parameter :: rules(5) = [pt_rule_cw, pt_rule_cws, pt_rule_tsg_rho, pt_rule_tsg_cw, pt_rule_sg]
    character(len=256) :: fin
    call get_command_argument(1, fin)
    open (newunit=u, file=trim(fin), status='old', action='read')
    read (u, *) mat%a, mat%b, mat%r1, mat%r2, mat%omega, mat%rho0, mat%t0, mat%cv_j, mat%cv_a, mat%gamma_a, mat%pi_a, mat%air
    mat%qv_j = 0._wp; mat%qv_a = 0._wp
    read (u, *) n
    do i = 1, n
        read (u, *) c
        call s_pt_closed_form(pt_law_cw, c(1), c(2), c(3), mat, p, t, ok)
        write (*, '(2ES25.16E3)', advance='no') merge(p, -1._wp, ok), merge(t, -1._wp, ok)
        do k = 1, 5
            call s_pt_rule_fraction(rules(k), c(1), c(2), c(3), mat, aj, aa, ok)
            write (*, '(ES25.16E3)', advance='no') merge(aj, -1._wp, ok)
        end do
        write (*, *)
    end do
end program dump
