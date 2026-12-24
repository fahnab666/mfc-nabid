!>
!! @file
!! @brief Contains module m_phase_change

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief Liquid-vapor phase transition and JWL/ambient pressure-temperature relaxation solvers.
module m_phase_change

    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy
    use m_variables_conversion
    use m_eos
    use m_jwl_pt, only: jwl_pt_parameters, s_fast_pt_relax, s_jwl_pt_equilibrium_matrix, s_pt_diag_eval
    use m_mpi_common, only: s_prohibit_abort, s_mpi_allreduce_sum, s_mpi_allreduce_min, s_mpi_allreduce_max
    use ieee_arithmetic
    use m_helper_basic
    use m_constants, only: model_eqns_5eq, model_eqns_6eq, eos_jwl, eos_ideal_gas, eos_stiffened_gas

    implicit none

    private
    public :: s_initialize_phasechange_module, s_relaxation_solver, s_infinite_relaxation_k, s_finalize_relaxation_solver_module

    !> @name Parameters for the first order transition phase change
    !> @{
    integer, parameter  :: max_iter = 100000            !< max Newton iterations before accepting the last iterate
    real(wp), parameter :: pCr = 4.94e7_wp              !< Critical pressure of water [Pa]
    real(wp), parameter :: TCr = 385.05_wp + 273.15_wp  !< Critical temperature of water [K]
    integer, parameter  :: ptg_ls_max = 30              !< max backtracking-line-search halvings in the pTg solver
    real(wp), parameter :: mixM = 1.0e-8_wp             !< Mixture mass fraction threshold for triggering phase change
    integer, parameter  :: lp = 1                       !< index for the liquid phase of the reacting fluid
    integer, parameter  :: vp = 2                       !< index for the vapor phase of the reacting fluid
    !> @}

    integer                 :: pt_jwl = 0, pt_ambient = 0
    type(jwl_pt_parameters) :: pt_material
    $:GPU_DECLARE(create='[pt_jwl, pt_ambient, pt_material]')

    !> Rank-local JWL PT cost: mixed-cell solves, their Newton updates, the largest count, and wall time of the relaxation loop.
    real(wp) :: pt_solves = 0._wp, pt_updates = 0._wp, pt_update_max = 0._wp, pt_seconds = 0._wp, pt_cells = 0._wp, &
         & pt_cold_mix = 0._wp, pt_hot_mix = 0._wp, pt_hot_rej = 0._wp, pt_above_root = 0._wp, pt_restored = 0._wp, &
         & pt_changed = 0._wp, pt_sound_count = 0._wp, pt_sound_sum = 0._wp, pt_sound_min = huge(1._wp), pt_sound_max = 0._wp, &
         & pt_band_cold = 0._wp, pt_band_hot = 0._wp, pt_scan_fb = 0._wp, pt_min_p_1e6 = huge(1._wp), pt_min_p_001 = huge(1._wp), &
         & pt_diag_seconds = 0._wp, pt_enter_001 = 0._wp, pt_above_001 = 0._wp, pt_rest_001 = 0._wp, pt_snd_max_001 = 0._wp, &
         & pt_snd_max_1e6 = 0._wp, pt_pure = 0._wp
    !> Below this mass fraction of either fluid a cell with no equilibrium takes the pure limit of the fluid present (Sec. 2.10).
    real(wp), parameter                     :: pt_pure_y = 1.e-8_wp, pt_pure_alpha = 1.e-8_wp
    real(wp), allocatable, dimension(:,:,:) :: pt_y_prev
    real(wp), dimension(6)                  :: pt_fail
    $:GPU_DECLARE(create='[pt_fail, pt_y_prev]')
    integer :: pt_call_unit = 0, pt_call_idx = 0
    integer :: pt_ym = -1, pt_yn = -1, pt_yp = -1

contains

    !> Dispatch to the correct relaxation solver. Replaces the procedure pointer, which CCE is breaking on.
    impure subroutine s_relaxation_solver(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        ! This is empty because in current master the procedure pointer was never assigned

        @:ASSERT(.false., "s_relaxation_solver called but it currently does nothing")

    end subroutine s_relaxation_solver

    !> Resolve the optional JWL PT constituent data; the stiffened-gas relaxation path keeps its existing inputs.
    impure subroutine s_initialize_phasechange_module

        integer :: i

        pt_jwl = 0; pt_ambient = 0
        if (.not. any_state_dependent_eos) return
        @:PROHIBIT(num_fluids /= 2 .or. model_eqns /= model_eqns_5eq .or. (relax_model /= 5 .and. relax_model /= 7), &
                   & 'State-dependent PT relaxation requires two fluids, model_eqns = 2 and relax_model = 5 (fast) or 7 (matrix).')
        do i = 1, num_fluids
            if (eoss(i) == eos_jwl) pt_jwl = i
        end do
        @:PROHIBIT(pt_jwl == 0, 'State-dependent PT relaxation requires one JWL fluid.')
        pt_ambient = 3 - pt_jwl
        @:PROHIBIT(eoss(pt_ambient) /= eos_ideal_gas .and. eoss(pt_ambient) /= eos_stiffened_gas, &
                   & 'JWL PT relaxation requires an ideal or stiffened ambient.')
        @:PROHIBIT(any(cvs <= 0._wp), 'JWL PT relaxation requires positive phase heat capacities.')
        @:PROHIBIT(eos_coeffs(pt_jwl)%t0 < 0._wp .or. eos_coeffs(pt_jwl)%b < 0._wp, &
                   & 'JWL PT relaxation requires nonnegative jwl_t0 and jwl_b.')
        @:PROHIBIT(euler_lagrange .or. hypoelasticity .or. heat_conduction, &
                   & 'JWL PT relaxation does not support EL coupling, elasticity or heat conduction.')
        call s_jwl_pt_material(pt_jwl, pt_ambient, pt_material)
        @:PROHIBIT(pt_material%pi_a < 0._wp, 'JWL PT relaxation requires nonnegative ambient stiffness.')
        $:GPU_UPDATE(device='[pt_jwl, pt_ambient, pt_material]')
        if (jwl_pt_diagnostics) then
            if (allocated(pt_y_prev)) then
                @:DEALLOCATE(pt_y_prev)
            end if
            @:ALLOCATE(pt_y_prev(0:m, 0:n, 0:p))
            pt_y_prev = -1._wp
            $:GPU_UPDATE(device='[pt_y_prev]')
            pt_ym = m; pt_yn = n; pt_yp = p
        end if

    end subroutine s_initialize_phasechange_module

    !> Project the volume fractions onto PT equilibrium, leaving both masses, momenta and total energy unchanged. With ib_markers,
    !! cells inside an immersed body (solid interior and ghost points) hold ghost-derived state and are left to the IBM correction.
    subroutine s_relax_jwl_pt(q_cons_vf, ib_markers)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        type(integer_field), optional, intent(in)              :: ib_markers
        real(wp)                                               :: mj, ma, rho, rhoe, aj, aa, pres, temp, c2, guess
        real(wp)                                               :: solves, updates, update_max, cold_mix, hot_mix, hot_rej_cnt, yj
        real(wp)                                               :: band_cold, band_hot, scan_fb_cnt, min_p_1e6, min_p_001, pres_pr
        real(wp)                                               :: enter_001, above_001, rest_001, snd_max_001, snd_max_1e6, yprev
        real(wp)                                               :: above_cnt, rest_cnt, chg_cnt, snd_cnt, snd_sum, snd_min, snd_max
        real(wp)                                               :: snd_ratio
        real(wp)                                               :: g_sum(14), g_max(4), g_min(2)
        integer                                                :: j, k, l, i, failures, nit, fail_at, pure_cnt
        integer(kind=8)                                        :: clock0, clock1, clock2, rate
        logical                                                :: converged, mask_ib, solid_cell, hot_rej, used_scan
        logical                                                :: do_diag, split_diag, do_yprev
        logical                                                :: above_root, restored, changed, ratio_ok, pres_ok

        failures = 0; fail_at = 0; pure_cnt = 0
        solves = 0._wp; updates = 0._wp; update_max = 0._wp
        cold_mix = 0._wp; hot_mix = 0._wp; hot_rej_cnt = 0._wp
        band_cold = 0._wp; band_hot = 0._wp; scan_fb_cnt = 0._wp; enter_001 = 0._wp
        above_001 = 0._wp; rest_001 = 0._wp; snd_max_001 = 0._wp; snd_max_1e6 = 0._wp
        min_p_1e6 = huge(1._wp); min_p_001 = huge(1._wp)
        above_cnt = 0._wp; rest_cnt = 0._wp; chg_cnt = 0._wp
        snd_cnt = 0._wp; snd_sum = 0._wp; snd_min = huge(1._wp); snd_max = 0._wp
        do_diag = (jwl_pt_diagnostics .or. jwl_pt_restore)
        split_diag = (jwl_pt_diagnostics .and. .not. jwl_pt_restore)
        do_yprev = allocated(pt_y_prev) .and. m == pt_ym .and. n == pt_yn .and. p == pt_yp
        mask_ib = present(ib_markers)
        call system_clock(clock0, rate)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[mj, ma, rho, rhoe, aj, aa, pres, temp, c2, guess, yj, yprev, snd_ratio, &
                            & pres_pr, i, nit, converged, solid_cell, hot_rej, used_scan, above_root, restored, changed, &
                            & ratio_ok, pres_ok]', firstprivate='[mask_ib, do_diag, split_diag, do_yprev]', &
                            & reduction='[[failures, pure_cnt], [solves, updates, cold_mix, hot_mix, hot_rej_cnt, band_cold, &
                            & band_hot, scan_fb_cnt, enter_001, above_cnt, rest_cnt, chg_cnt, snd_cnt, snd_sum, above_001, &
                            & rest_001], [update_max, snd_max, snd_max_001, snd_max_1e6], [snd_min, min_p_1e6, &
                            & min_p_001], [fail_at]]', reductionOp='[+, +, MAX, MIN, MAX]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    solid_cell = .false.
                    if (mask_ib) solid_cell = (ib_markers%sf(j, k, l) /= 0)
                    if (.not. solid_cell) then
                        mj = q_cons_vf(eqn_idx%cont%beg + pt_jwl - 1)%sf(j, k, l)
                        ma = q_cons_vf(eqn_idx%cont%beg + pt_ambient - 1)%sf(j, k, l)
                        rho = mj + ma
                        rhoe = q_cons_vf(eqn_idx%E)%sf(j, k, l)
                        if (rho > 0._wp) then
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = eqn_idx%mom%beg, eqn_idx%mom%end
                                rhoe = rhoe - 0.5_wp*q_cons_vf(i)%sf(j, k, l)**2/rho
                            end do
                        end if
                        ! Advection can leave a trace phase with a mass slightly below zero, for which no equilibrium exists. Such a
                        ! phase is absent for the solve, and its conserved mass is left as it is.
                        mj = max(mj, 0._wp); ma = max(ma, 0._wp)
                        guess = q_cons_vf(eqn_idx%adv%beg + pt_jwl - 1)%sf(j, k, l)
                        hot_rej = .false.; used_scan = .false.; yj = 0._wp
                        if (relax_model == 7) then
                            call s_jwl_pt_equilibrium_matrix(mj, ma, rhoe, guess, jwl_pt_start, pt_material, pres, temp, aj, aa, &
                                                             & c2, converged, nit, jwl_matrix_tol)
                        else
                            call s_fast_pt_relax(mj, ma, rhoe, guess, jwl_pt_start, pt_material, aj, aa, converged, nit, hot_rej, &
                                                 & jwl_pt_tol, used_scan)
                        end if
                        if (mj > 0._wp .and. ma > 0._wp) then
                            solves = solves + 1._wp
                            updates = updates + real(nit, wp)
                            update_max = max(update_max, real(nit, wp))
                            if (used_scan) scan_fb_cnt = scan_fb_cnt + 1._wp
                            yj = mj/(mj + ma)
                            if (yj > 1.e-6_wp .and. yj < 1._wp - 1.e-6_wp) then
                                if (guess > 1.e-6_wp .and. guess < 1._wp - 1.e-6_wp) then
                                    hot_mix = hot_mix + 1._wp
                                    if (hot_rej) hot_rej_cnt = hot_rej_cnt + 1._wp
                                else
                                    cold_mix = cold_mix + 1._wp
                                end if
                            end if
                            if (yj > 0.01_wp .and. yj < 0.99_wp) then
                                if (guess > 1.e-6_wp .and. guess < 1._wp - 1.e-6_wp) then
                                    band_hot = band_hot + 1._wp
                                else
                                    band_cold = band_cold + 1._wp
                                end if
                                if (do_yprev) then
                                    yprev = pt_y_prev(j, k, l)
                                    if (yprev >= 0._wp .and. (yprev <= 0.01_wp .or. yprev >= 0.99_wp)) then
                                        enter_001 = enter_001 + 1._wp
                                    end if
                                end if
                            end if
                        end if
                        if (do_yprev) pt_y_prev(j, k, l) = yj
                        if (converged) then
                            if (do_diag .and. .not. split_diag .and. mj > 0._wp .and. ma > 0._wp) then
                                call s_pt_diag_eval(mj, ma, rhoe, pt_material, aj, aa, jwl_pt_restore, above_root, restored, &
                                                    & changed, snd_ratio, ratio_ok, pres_pr, pres_ok)
                                if (above_root) then
                                    above_cnt = above_cnt + 1._wp
                                    if (yj > 0.01_wp .and. yj < 0.99_wp) above_001 = above_001 + 1._wp
                                end if
                                if (restored) then
                                    rest_cnt = rest_cnt + 1._wp
                                    if (yj > 0.01_wp .and. yj < 0.99_wp) rest_001 = rest_001 + 1._wp
                                end if
                                if (changed) chg_cnt = chg_cnt + 1._wp
                                if (ratio_ok) then
                                    snd_cnt = snd_cnt + 1._wp
                                    snd_sum = snd_sum + snd_ratio
                                    snd_min = min(snd_min, snd_ratio)
                                    snd_max = max(snd_max, snd_ratio)
                                    if (yj > 1.e-6_wp .and. yj < 1._wp - 1.e-6_wp) snd_max_1e6 = max(snd_max_1e6, snd_ratio)
                                    if (yj > 0.01_wp .and. yj < 0.99_wp) snd_max_001 = max(snd_max_001, snd_ratio)
                                end if
                                if (pres_ok) then
                                    if (yj > 1.e-6_wp .and. yj < 1._wp - 1.e-6_wp) min_p_1e6 = min(min_p_1e6, pres_pr)
                                    if (yj > 0.01_wp .and. yj < 0.99_wp) min_p_001 = min(min_p_001, pres_pr)
                                end if
                            end if
                            q_cons_vf(eqn_idx%adv%beg + pt_jwl - 1)%sf(j, k, l) = aj
                            q_cons_vf(eqn_idx%adv%beg + pt_ambient - 1)%sf(j, k, l) = aa
                        else if (mj + ma > 0._wp .and. mj <= pt_pure_y*(mj + ma)) then
                            ! Pure ambient by mass: no two-phase equilibrium is needed, the trace products keep a trace volume
                            q_cons_vf(eqn_idx%adv%beg + pt_jwl - 1)%sf(j, k, l) = pt_pure_alpha
                            q_cons_vf(eqn_idx%adv%beg + pt_ambient - 1)%sf(j, k, l) = 1._wp - pt_pure_alpha
                            pure_cnt = pure_cnt + 1
                        else if (mj + ma > 0._wp .and. ma <= pt_pure_y*(mj + ma)) then
                            q_cons_vf(eqn_idx%adv%beg + pt_jwl - 1)%sf(j, k, l) = 1._wp - pt_pure_alpha
                            q_cons_vf(eqn_idx%adv%beg + pt_ambient - 1)%sf(j, k, l) = pt_pure_alpha
                            pure_cnt = pure_cnt + 1
                        else
                            failures = failures + 1
                            fail_at = max(fail_at, 1 + j + (m + 1)*(k + (n + 1)*l))
                        end if
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        call system_clock(clock1)
        pt_seconds = pt_seconds + real(clock1 - clock0, wp)/real(rate, wp)
        if (split_diag .and. failures == 0) then
            $:GPU_PARALLEL_LOOP(collapse=3, private='[mj, ma, rho, rhoe, aj, aa, yj, snd_ratio, pres_pr, i, solid_cell, &
                                & above_root, restored, changed, ratio_ok, pres_ok]', firstprivate='[mask_ib]', &
                                & reduction='[[above_cnt, rest_cnt, chg_cnt, snd_cnt, snd_sum, above_001, rest_001], [snd_max, &
                                & snd_max_001, snd_max_1e6], [snd_min, min_p_1e6, min_p_001]]', reductionOp='[+, MAX, MIN]')
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        solid_cell = .false.
                        if (mask_ib) solid_cell = (ib_markers%sf(j, k, l) /= 0)
                        if (.not. solid_cell) then
                            mj = max(q_cons_vf(eqn_idx%cont%beg + pt_jwl - 1)%sf(j, k, l), 0._wp)
                            ma = max(q_cons_vf(eqn_idx%cont%beg + pt_ambient - 1)%sf(j, k, l), 0._wp)
                            if (mj > 0._wp .and. ma > 0._wp) then
                                rho = mj + ma
                                rhoe = q_cons_vf(eqn_idx%E)%sf(j, k, l)
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = eqn_idx%mom%beg, eqn_idx%mom%end
                                    rhoe = rhoe - 0.5_wp*q_cons_vf(i)%sf(j, k, l)**2/rho
                                end do
                                aj = q_cons_vf(eqn_idx%adv%beg + pt_jwl - 1)%sf(j, k, l)
                                aa = q_cons_vf(eqn_idx%adv%beg + pt_ambient - 1)%sf(j, k, l)
                                yj = mj/rho
                                call s_pt_diag_eval(mj, ma, rhoe, pt_material, aj, aa, .false., above_root, restored, changed, &
                                                    & snd_ratio, ratio_ok, pres_pr, pres_ok)
                                if (above_root) then
                                    above_cnt = above_cnt + 1._wp
                                    if (yj > 0.01_wp .and. yj < 0.99_wp) above_001 = above_001 + 1._wp
                                end if
                                if (ratio_ok) then
                                    snd_cnt = snd_cnt + 1._wp
                                    snd_sum = snd_sum + snd_ratio
                                    snd_min = min(snd_min, snd_ratio)
                                    snd_max = max(snd_max, snd_ratio)
                                    if (yj > 1.e-6_wp .and. yj < 1._wp - 1.e-6_wp) snd_max_1e6 = max(snd_max_1e6, snd_ratio)
                                    if (yj > 0.01_wp .and. yj < 0.99_wp) snd_max_001 = max(snd_max_001, snd_ratio)
                                end if
                                if (pres_ok) then
                                    if (yj > 1.e-6_wp .and. yj < 1._wp - 1.e-6_wp) min_p_1e6 = min(min_p_1e6, pres_pr)
                                    if (yj > 0.01_wp .and. yj < 0.99_wp) min_p_001 = min(min_p_001, pres_pr)
                                end if
                            end if
                        end if
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
            call system_clock(clock2)
            pt_diag_seconds = pt_diag_seconds + real(clock2 - clock1, wp)/real(rate, wp)
        end if
        pt_cells = pt_cells + real((m + 1)*(n + 1)*(p + 1), wp)
        pt_solves = pt_solves + solves; pt_updates = pt_updates + updates; pt_update_max = max(pt_update_max, update_max)
        pt_cold_mix = pt_cold_mix + cold_mix; pt_hot_mix = pt_hot_mix + hot_mix; pt_hot_rej = pt_hot_rej + hot_rej_cnt
        pt_band_cold = pt_band_cold + band_cold; pt_band_hot = pt_band_hot + band_hot; pt_scan_fb = pt_scan_fb + scan_fb_cnt
        pt_pure = pt_pure + real(pure_cnt, wp)
        pt_enter_001 = pt_enter_001 + enter_001
        if (do_diag) then
            pt_above_root = pt_above_root + above_cnt
            pt_above_001 = pt_above_001 + above_001
            pt_restored = pt_restored + rest_cnt
            pt_rest_001 = pt_rest_001 + rest_001
            pt_changed = pt_changed + chg_cnt
            pt_sound_count = pt_sound_count + snd_cnt
            pt_sound_sum = pt_sound_sum + snd_sum
            pt_sound_min = min(pt_sound_min, snd_min)
            pt_sound_max = max(pt_sound_max, snd_max)
            pt_snd_max_001 = max(pt_snd_max_001, snd_max_001)
            pt_snd_max_1e6 = max(pt_snd_max_1e6, snd_max_1e6)
            pt_min_p_1e6 = min(pt_min_p_1e6, min_p_1e6)
            pt_min_p_001 = min(pt_min_p_001, min_p_001)
        end if
        if (jwl_pt_diagnostics) then
            call s_mpi_allreduce_sum(solves, g_sum(1))
            call s_mpi_allreduce_sum(updates, g_sum(2))
            call s_mpi_allreduce_sum(cold_mix, g_sum(3))
            call s_mpi_allreduce_sum(hot_mix, g_sum(4))
            call s_mpi_allreduce_sum(hot_rej_cnt, g_sum(5))
            call s_mpi_allreduce_sum(scan_fb_cnt, g_sum(6))
            call s_mpi_allreduce_sum(real(failures, wp), g_sum(7))
            call s_mpi_allreduce_sum(band_cold, g_sum(8))
            call s_mpi_allreduce_sum(band_hot, g_sum(9))
            call s_mpi_allreduce_sum(above_cnt, g_sum(10))
            call s_mpi_allreduce_sum(rest_cnt, g_sum(11))
            call s_mpi_allreduce_sum(enter_001, g_sum(12))
            call s_mpi_allreduce_sum(above_001, g_sum(13))
            call s_mpi_allreduce_sum(rest_001, g_sum(14))
            call s_mpi_allreduce_max(update_max, g_max(1))
            call s_mpi_allreduce_max(snd_max, g_max(2))
            call s_mpi_allreduce_max(snd_max_1e6, g_max(3))
            call s_mpi_allreduce_max(snd_max_001, g_max(4))
            call s_mpi_allreduce_min(min_p_1e6, g_min(1))
            call s_mpi_allreduce_min(min_p_001, g_min(2))
            if (proc_rank == 0) then
                if (pt_call_unit == 0) then
                    open (newunit=pt_call_unit, file='pt_calls.dat', status='replace')
                    write (pt_call_unit, &
                           & '(A)') &
                           & '# call solves updates update_max cold_1e6 hot_1e6 hot_rej scan_fb failures cold_001 hot_001 above_root restored snd_max min_p_1e6 min_p_001 enter_001 above_001 rest_001 snd_max_1e6 snd_max_001'
                end if
                pt_call_idx = pt_call_idx + 1
                write (pt_call_unit, '(I8,20(1X,ES14.6))') pt_call_idx, g_sum(1), g_sum(2), g_max(1), g_sum(3), g_sum(4), &
                       & g_sum(5), g_sum(6), g_sum(7), g_sum(8), g_sum(9), g_sum(10), g_sum(11), g_max(2), g_min(1), g_min(2), &
                       & g_sum(12), g_sum(13), g_sum(14), g_max(3), g_max(4)
                flush (pt_call_unit)
            end if
        end if
        if (failures > 0) call s_report_pt_failure(q_cons_vf, failures, fail_at)
        @:PROHIBIT(failures > 0, 'JWL PT relaxation failed: no converged positive, hyperbolic equilibrium in one or more cells.')

    end subroutine s_relax_jwl_pt

    !> Print the location and input state of the last failing cell (linear index fail_at, from 1), and retry it on the host with
    !! every start rule and both solvers.
    impure subroutine s_report_pt_failure(q_cons_vf, failures, fail_at)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        integer, intent(in)                                 :: failures, fail_at
        integer                                             :: j, k, l, i, ii, st, nit
        real(wp)                                            :: mj, ma, rhoe, guess, aj, aa, pres, temp, c2, ec, pc, dpc
        logical                                             :: ok, hot_rej

        l = (fail_at - 1)/((m + 1)*(n + 1))
        k = (fail_at - 1 - l*(m + 1)*(n + 1))/(m + 1)
        j = fail_at - 1 - (m + 1)*(k + (n + 1)*l)
        $:GPU_PARALLEL_LOOP(private='[i]')
        do ii = 1, 1
            pt_fail(1) = q_cons_vf(eqn_idx%cont%beg + pt_jwl - 1)%sf(j, k, l)
            pt_fail(2) = q_cons_vf(eqn_idx%cont%beg + pt_ambient - 1)%sf(j, k, l)
            pt_fail(3) = q_cons_vf(eqn_idx%E)%sf(j, k, l)
            pt_fail(4) = 0._wp
            $:GPU_LOOP(parallelism='[seq]')
            do i = eqn_idx%mom%beg, eqn_idx%mom%end
                pt_fail(4) = pt_fail(4) + q_cons_vf(i)%sf(j, k, l)**2
            end do
            pt_fail(5) = q_cons_vf(eqn_idx%adv%beg + pt_jwl - 1)%sf(j, k, l)
            pt_fail(6) = q_cons_vf(eqn_idx%adv%beg + pt_ambient - 1)%sf(j, k, l)
        end do
        $:END_GPU_PARALLEL_LOOP()
        $:GPU_UPDATE(host='[pt_fail]')
        mj = max(pt_fail(1), 0._wp); ma = max(pt_fail(2), 0._wp); guess = pt_fail(5)
        rhoe = pt_fail(3)
        if (mj + ma > 0._wp) rhoe = rhoe - 0.5_wp*pt_fail(4)/(mj + ma)
        ec = (pt_material%a/pt_material%r1 + pt_material%b/pt_material%r2)/pt_material%rho0
        print '(A,I0,A,I0,A,3(I0,1X))', ' JWL PT failure on rank ', proc_rank, ': ', failures, ' cells; last at local j k l ', j, &
            & k, l
        if (p > 0) then
            print '(A,3ES14.6)', '   x y z ', x_cc(j), y_cc(k), z_cc(l)
        else if (n > 0) then
            print '(A,2ES14.6)', '   x y ', x_cc(j), y_cc(k)
        end if
        print '(A,6ES14.6)', '   rho_j rho_a E |rho u|^2 alpha_j alpha_a ', pt_fail
        print '(A,3ES14.6)', '   internal energy rho e, mj*ec_max, Y_j ', rhoe, mj*ec, mj/max(mj + ma, tiny(1._wp))
        do st = 0, 7
            call s_fast_pt_relax(mj, ma, rhoe, guess, st, pt_material, aj, aa, ok, nit, hot_rej, jwl_pt_tol)
            print '(A,I0,A,L1,A,I0,A,ES14.6)', '   host retry fast start ', st, ': converged ', ok, ', updates ', nit, &
                & ', alpha_j ', aj
            call s_jwl_pt_equilibrium_matrix(mj, ma, rhoe, guess, st, pt_material, pres, temp, aj, aa, c2, ok, nit, jwl_matrix_tol)
            print '(A,I0,A,L1,A,I0,A,3ES14.6)', '   host retry 4x4 start ', st, ': converged ', ok, ', updates ', nit, &
                & ', p T alpha_j ', pres, temp, aj
        end do
        flush (6)

    end subroutine s_report_pt_failure

    !> Apply pT- or pTg-equilibrium relaxation with mass depletion based on the incoming state conditions.
    subroutine s_infinite_relaxation_k(q_cons_vf, ib_markers)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        type(integer_field), optional, intent(in) :: ib_markers
        real(wp) :: pS                    !< equilibrium pressure
        real(wp) :: TS                    !< equilibrium temperature
        real(wp) :: rhoe, dynE, rhos      !< total internal energy, kinetic energy, and total entropy
        real(wp) :: rho, rM, m1, m2, MCT  !< total density, total reacting mass, individual reacting masses
        real(wp) :: TvF                   !< total volume fraction
        logical :: ptg_conv               !< pTg Newton solver converged

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(amd_num_fluids_max) :: p_infpT, sk, hk, gk, ek, rhok
        #:else
            real(wp), dimension(num_fluids) :: p_infpT, sk, hk, gk, ek, rhok
        #:endif

        !> Generic loop iterators
        integer :: i, j, k, l

        if (pt_jwl > 0) then
            call s_relax_jwl_pt(q_cons_vf, ib_markers)
            return
        end if

#ifdef MFC_OpenACC
        ! CCE 19 IPA workaround: prevent bring_routine_resident SIGSEGV
        $:CRAY_DIR('NOINLINE s_infinite_pt_relaxation_k')
        $:CRAY_DIR('NOINLINE s_infinite_ptg_relaxation_k')
        $:CRAY_DIR('NOINLINE s_correct_partial_densities')
#endif

        ! starting equilibrium solver

        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, p_infpT, sk, hk, gk, ek, rhok, pS, TS, rhoe, dynE, rhos, rho, rM, &
                            & m1, m2, MCT, TvF, ptg_conv]')
        do j = 0, m
            do k = 0, n
                do l = 0, p
                    rho = 0.0_wp; TvF = 0.0_wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, num_fluids
                        ! Mixture density
                        rho = rho + q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, l)

                        ! Total Volume Fraction
                        TvF = TvF + q_cons_vf(i + eqn_idx%adv%beg - 1)%sf(j, k, l)
                    end do

                    ! calculating the total reacting mass for the phase change process. By hypothesis, this should not change
                    ! throughout the phase-change process.
                    rM = q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, l) + q_cons_vf(vp + eqn_idx%cont%beg - 1)%sf(j, k, l)

                    ! correcting negative (reacting) mass fraction values in case they happen
                    call s_correct_partial_densities(MCT, q_cons_vf, rM, j, k, l)

                    ! fixing m1 and m2 AFTER correcting the partial densities. Note that these values must be stored for the phase
                    ! change process that will happen a posteriori
                    m1 = q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, l)

                    m2 = q_cons_vf(vp + eqn_idx%cont%beg - 1)%sf(j, k, l)

                    ! kinetic energy as an auxiliary variable to the calculation of the total internal energy
                    dynE = 0.0_wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        dynE = dynE + 5.0e-1_wp*q_cons_vf(i)%sf(j, k, l)**2/rho
                    end do

                    ! calculating the total energy that MUST be preserved throughout the pT- and pTg-relaxation procedures at each
                    ! of the cells. The internal energy is calculated as the total energy minus the kinetic energy to preserved its
                    ! value at sharp interfaces
                    rhoe = q_cons_vf(eqn_idx%E)%sf(j, k, l) - dynE

                    ! Calling pT-equilibrium for either finishing phase-change module, or as an IC for the pTg-equilibrium for this
                    ! case, MFL cannot be either 0 or 1, so I chose it to be 2
                    call s_infinite_pt_relaxation_k(j, k, l, 2, pS, p_infpT, q_cons_vf, rhoe, TS)

                    ! Check if pTg-equilibrium needed; only partial densities require updating
                    if ((relax_model == 6) .and. ((q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, &
                        & l) > mixM*rM) .and. (q_cons_vf(vp + eqn_idx%cont%beg - 1)%sf(j, k, &
                        & l) > mixM*rM)) .and. (pS < pCr) .and. (TS < TCr)) then
                        ! Solve pTg-equilibrium directly on the actual reacting masses. The Newton solver projects
                        ! the liquid mass onto [0, mT], so it recovers the single-phase limits itself (ml -> 0 for
                        ! all-vapor, ml -> mT for all-liquid). The former overheated-vapor / subcooled-liquid pT
                        ! shortcuts were removed: their pT states differ O(1) from the pTg equilibrium, so the
                        ! sub-ULP shortcut/pTg branch decision flipped across backends (CPU vs GPU) near a phase
                        ! boundary and destroyed cross-backend reproducibility.
                        q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, l) = m1
                        q_cons_vf(vp + eqn_idx%cont%beg - 1)%sf(j, k, l) = m2

                        call s_infinite_ptg_relaxation_k(j, k, l, pS, rhoe, q_cons_vf, TS, ptg_conv)

                        ! Unconverged pTg; solve pT equilibrium again for the final masses
                        if (.not. ptg_conv) call s_infinite_pt_relaxation_k(j, k, l, 2, pS, p_infpT, q_cons_vf, rhoe, TS)
                    end if

                    ! Calculations AFTER equilibrium

                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, num_fluids
                        ! entropy
                        sk(i) = cvs(i)*log((TS**isentrope_n(i))/((pS + isentrope_B(i))**(isentrope_n(i) - 1.0_wp))) + qvps(i)

                        ! enthalpy
                        hk(i) = isentrope_n(i)*cvs(i)*TS + qvs(i)

                        ! Gibbs-free energy
                        gk(i) = hk(i) - TS*sk(i)

                        ! densities
                        rhok(i) = f_sg_thermal(pS, TS, isentrope_n(i), isentrope_B(i), cvs(i))

                        ! internal energy
                        ek(i) = (pS + isentrope_n(i)*isentrope_B(i))/(pS + isentrope_B(i))*cvs(i)*TS + qvs(i)
                    end do

                    ! calculating volume fractions, internal energies, and total entropy
                    rhos = 0.0_wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, num_fluids
                        ! volume fractions
                        q_cons_vf(i + eqn_idx%adv%beg - 1)%sf(j, k, l) = q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, l)/rhok(i)

                        ! alpha*rho*e
                        if (model_eqns == model_eqns_6eq) then
                            q_cons_vf(i + eqn_idx%int_en%beg - 1)%sf(j, k, l) = q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, &
                                      & l)*ek(i)
                        end if

                        ! Total entropy
                        rhos = rhos + q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, l)*sk(i)
                    end do
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_infinite_relaxation_k

    !> Apply pT-equilibrium relaxation for N fluids
    !! @param MFL flag: 0=gas, 1=liquid, 2=mixture
    subroutine s_infinite_pt_relaxation_k(j, k, l, MFL, pS, p_infpT, q_cons_vf, rhoe, TS)

        $:GPU_ROUTINE(function_name='s_infinite_pt_relaxation_k', parallelism='[seq]', cray_noinline=True)

        ! initializing variables
        integer, intent(in)                                 :: j, k, l, MFL
        real(wp), intent(out)                               :: pS
        real(wp), dimension(1:), intent(out)                :: p_infpT
        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp), intent(in)                                :: rhoe
        real(wp), intent(out)                               :: TS
        real(wp)                                            :: gp, gpp, hp, pO, mCP, mQ  !< variables for the Newton Solver
        real(wp)                                            :: p_infpT_sum
        integer                                             :: i, ns                     !< generic loop iterators
        ! auxiliary variables for the pT-equilibrium solver
        mCP = 0.0_wp; mQ = 0.0_wp; p_infpT_sum = 0._wp
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, num_fluids
            p_infpT(i) = isentrope_B(i)
            p_infpT_sum = p_infpT_sum + abs(p_infpT(i))
        end do
        ! Performing tests before initializing the pT-equilibrium
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, num_fluids
            ! sum of the total alpha*rho*cp of the system
            mCP = mCP + q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, l)*cvs(i)*isentrope_n(i)

            ! sum of the total alpha*rho*q of the system
            mQ = mQ + q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, l)*qvs(i)
        end do

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            if (num_fluids < 3) then
                $:GPU_LOOP(parallelism='[seq]')
                do i = num_fluids + 1, 3
                    p_infpT(i) = p_infpT_sum
                end do
            end if
        #:endif

        ! Checking energy constraint
        if ((rhoe - mQ - minval(p_infpT)) < 0.0_wp) then
            if ((MFL == 0) .or. (MFL == 1)) then
                ! Assigning zero values for mass depletion cases pressure
                pS = 0.0_wp

                ! temperature
                TS = 0.0_wp

                return
            end if
        end if

        ! calculating initial estimate for pressure in the pT-relaxation procedure. I will also use this variable to iterate over
        ! the Newton's solver
        pO = 0.0_wp

        ! Maybe improve this condition afterwards. As long as the initial guess is in between -min(isentrope_B) and infinity, a
        ! solution
        ! should be able to be found.
        pS = 1.0e4_wp

        ! Newton Solver for the pT-equilibrium
        ns = 0
        ! change this relative error metric. 1.e4_wp is just arbitrary
        ! Relative criterion written in multiply form to avoid dividing by pO (pO = 0 on the first pass).
        do while ((abs(pS - pO) > palpha_eps) .and. (abs(pS - pO) > (palpha_eps/1.e4_wp)*abs(pO)) .or. (ns == 0))
            ! increasing counter
            ns = ns + 1
            ! guard against non-convergence: accept the last iterate rather than looping forever
            if (ns >= max_iter) exit

            ! updating old pressure
            pO = pS

            ! updating functions used in the Newton's solver
            gpp = 0.0_wp; gp = 0.0_wp; hp = 0.0_wp
            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, num_fluids
                gp = gp + (isentrope_n(i) - 1.0_wp)*q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, &
                           & l)*cvs(i)*(rhoe + pS - mQ)/(mCP*(pS + p_infpT(i)))

                gpp = gpp + (isentrope_n(i) - 1.0_wp)*q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, &
                             & l)*cvs(i)*(p_infpT(i) - rhoe + mQ)/(mCP*(pS + p_infpT(i))**2)
            end do

            hp = 1.0_wp/(rhoe + pS - mQ) + 1.0_wp/(pS + minval(p_infpT))

            ! updating common pressure for the newton solver
            pS = pO + ((1.0_wp - gp)/gpp)/(1.0_wp - (1.0_wp - gp + abs(1.0_wp - gp))/(2.0_wp*gpp)*hp)
        end do

        ! common temperature; same closure as f_mixture_temperature in m_eos, written in conservative variables
        TS = (rhoe + pS - mQ)/mCP

    end subroutine s_infinite_pt_relaxation_k

    !> Evaluate the pTg-equilibrium residual R2D and temperature TS at a trial state (ml, pS) WITHOUT mutating q_cons_vf, so the
    !! Newton driver can line-search. The total reacting mass mT is conserved, so the reacting masses are (ml, mT - ml) and only the
    !! inert fluids are read from q_cons_vf. Also returns the mixture sums the Jacobian and the final temperature need.
    subroutine s_compute_ptg_residual(ml, mT, pS, j, k, l, q_cons_vf, rhoe, R2D, TS, mCP, mQ, mCVGP, mCVGP2, mCPD)

        $:GPU_ROUTINE(function_name='s_compute_ptg_residual', parallelism='[seq]')

        real(wp), intent(in)                                :: ml, mT, pS, rhoe
        integer, intent(in)                                 :: j, k, l
        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp), dimension(2), intent(out)                 :: R2D
        real(wp), intent(out)                               :: TS, mCP, mQ, mCVGP, mCVGP2, mCPD
        real(wp)                                            :: mQD
        integer                                             :: i

        ! reacting fluids contribute via (ml, mT - ml); inert fluids are summed from q_cons_vf
        mCP = ml*cvs(lp)*isentrope_n(lp) + (mT - ml)*cvs(vp)*isentrope_n(vp)
        mQ = ml*qvs(lp) + (mT - ml)*qvs(vp)
        mCVGP = 0.0_wp; mCVGP2 = 0.0_wp; mCPD = 0.0_wp; mQD = 0.0_wp
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, num_fluids
            if ((i /= lp) .and. (i /= vp)) then
                mCP = mCP + q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, l)*cvs(i)*isentrope_n(i)
                mQ = mQ + q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, l)*qvs(i)
                mCVGP = mCVGP + q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, l)*cvs(i)*(isentrope_n(i) - 1)/(pS + isentrope_B(i))
                mCVGP2 = mCVGP2 + q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, &
                                            & l)*cvs(i)*(isentrope_n(i) - 1)/((pS + isentrope_B(i))**2)
                mQD = mQD + q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, l)*qvs(i)
                mCPD = mCPD + q_cons_vf(i + eqn_idx%cont%beg - 1)%sf(j, k, l)*cvs(i)*isentrope_n(i)
            end if
        end do

        TS = 1.0_wp/(mT*cvs(vp)*(isentrope_n(vp) - 1)/(pS + isentrope_B(vp)) + ml*(cvs(lp)*(isentrope_n(lp) - 1)/(pS &
                     & + isentrope_B(lp)) - cvs(vp)*(isentrope_n(vp) - 1)/(pS + isentrope_B(vp))) + mCVGP)

        ! (i) Gibbs free-energy equality
        R2D(1) = TS*((cvs(lp)*isentrope_n(lp) - cvs(vp)*isentrope_n(vp))*(1 - log(TS)) - (qvps(lp) - qvps(vp)) + cvs(lp) &
            & *(isentrope_n(lp) - 1)*log(pS + isentrope_B(lp)) - cvs(vp)*(isentrope_n(vp) - 1)*log(pS + isentrope_B(vp))) &
            & + qvs(lp) - qvs(vp)

        ! (ii) constant-energy condition
        R2D(2) = rhoe + pS + ml*(qvs(vp) - qvs(lp)) - mT*qvs(vp) - mQD + (ml*(isentrope_n(vp)*cvs(vp) - isentrope_n(lp)*cvs(lp)) &
            & - mT*isentrope_n(vp)*cvs(vp) - mCPD)/(ml*(cvs(lp)*(isentrope_n(lp) - 1)/(pS + isentrope_B(lp)) - cvs(vp) &
            & *(isentrope_n(vp) - 1)/(pS + isentrope_B(vp))) + mT*cvs(vp)*(isentrope_n(vp) - 1)/(pS + isentrope_B(vp)) + mCVGP)

    end subroutine s_compute_ptg_residual

    !> Apply pTg-equilibrium relaxation: a damped (backtracking line search) Newton solve for the reacting liquid mass ml and
    !! pressure pS enforcing Gibbs equality and energy conservation, converging on the residual norm (absolute ptgalpha_eps, or the
    !! rhoe-relative branch). Every step is projected onto the physical bounds 0 <= ml <= mT, pS > pmin. This converges in a handful
    !! of iterations with a bounded, uniform count (no GPU warp divergence), unlike the former fixed 1e-3 underrelaxation that
    !! stalled far from the root.
    subroutine s_infinite_ptg_relaxation_k(j, k, l, pS, rhoe, q_cons_vf, TS, ptg_conv)

        $:GPU_ROUTINE(function_name='s_infinite_ptg_relaxation_k', parallelism='[seq]', cray_noinline=True)

        integer, intent(in)                                    :: j, k, l
        real(wp), intent(inout)                                :: pS
        real(wp), intent(in)                                   :: rhoe
        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(inout)                                :: TS
        logical, intent(out)                                   :: ptg_conv
        real(wp), dimension(2, 2)                              :: Jac, InvJac
        real(wp), dimension(2)                                 :: R2D, R2D_try, DeltamP
        real(wp)                                               :: mCP, mCPD, mCVGP, mCVGP2, mQ
        real(wp)                                               :: TS_try, mCP_try, mCPD_try, mCVGP_try, mCVGP2_try, mQ_try
        real(wp)                                               :: ml, ml_try, mT, pS_try, pmin, lambda, resnorm, resnorm_try
        real(wp)                                               :: dFdT, dTdm, dTdp, detJ
        integer                                                :: ns, ls

        ! total reacting mass is conserved; the liquid mass ml is the primary unknown, vapor mass = mT - ml
        mT = q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, l) + q_cons_vf(vp + eqn_idx%cont%beg - 1)%sf(j, k, l)
        ml = q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, l)

        ! recover a physical pressure guess when the incoming pS is non-physical
        if (((pS < 0.0_wp) .and. ((q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, l) + q_cons_vf(vp + eqn_idx%cont%beg - 1)%sf(j, &
            & k, &
            & l)) > ((rhoe - isentrope_n(lp)*isentrope_B(lp)/(isentrope_n(lp) - 1))/qvs(lp)))) .or. ((pS >= 0.0_wp) &
            & .and. (pS < 1.0e-1_wp))) then
            pS = 1.0e4_wp
        end if

        ! pressure floor (stiffened gas requires pS + isentrope_B > 0 for both phases)
        pmin = -min(isentrope_B(lp), isentrope_B(vp)) + 1.0_wp

        call s_compute_ptg_residual(ml, mT, pS, j, k, l, q_cons_vf, rhoe, R2D, TS, mCP, mQ, mCVGP, mCVGP2, mCPD)
        resnorm = sqrt(R2D(1)**2 + R2D(2)**2)

        do ns = 1, max_iter
            ! converged on the absolute residual, or on the rhoe-relative residual (multiply form, rhoe > 0)
            ptg_conv = (resnorm <= ptgalpha_eps) .or. (resnorm <= (ptgalpha_eps/1.e6_wp)*rhoe)
            if (ptg_conv .or. (ns == max_iter)) exit

            ! 2x2 Jacobian of (Gibbs equality, energy) with respect to (ml, pS) at the current state
            dFdT = -(cvs(lp)*isentrope_n(lp) - cvs(vp)*isentrope_n(vp))*log(TS) - (qvps(lp) - qvps(vp)) + cvs(lp)*(isentrope_n(lp) &
                     & - 1)*log(pS + isentrope_B(lp)) - cvs(vp)*(isentrope_n(vp) - 1)*log(pS + isentrope_B(vp))
            dTdm = -(cvs(lp)*(isentrope_n(lp) - 1)/(pS + isentrope_B(lp)) - cvs(vp)*(isentrope_n(vp) - 1)/(pS + isentrope_B(vp))) &
                     & *TS**2
            dTdp = (mT*cvs(vp)*(isentrope_n(vp) - 1)/(pS + isentrope_B(vp))**2 + ml*(cvs(lp)*(isentrope_n(lp) - 1)/(pS &
                    & + isentrope_B(lp))**2 - cvs(vp)*(isentrope_n(vp) - 1)/(pS + isentrope_B(vp))**2) + mCVGP2)*TS**2

            Jac(1, 1) = dFdT*dTdm
            Jac(1, &
                & 2) = dFdT*dTdp + TS*(cvs(lp)*(isentrope_n(lp) - 1)/(pS + isentrope_B(lp)) - cvs(vp)*(isentrope_n(vp) - 1)/(pS &
                & + isentrope_B(vp)))
            Jac(2, &
                & 1) = qvs(vp) - qvs(lp) + (cvs(vp)*isentrope_n(vp) - cvs(lp)*isentrope_n(lp))/(ml*(cvs(lp)*(isentrope_n(lp) - 1) &
                & /(pS + isentrope_B(lp)) - cvs(vp)*(isentrope_n(vp) - 1)/(pS + isentrope_B(vp))) + mT*cvs(vp)*(isentrope_n(vp) &
                & - 1)/(pS + isentrope_B(vp)) + mCVGP) - (ml*(cvs(vp)*isentrope_n(vp) - cvs(lp)*isentrope_n(lp)) - mT*cvs(vp) &
                & *isentrope_n(vp) - mCPD)*(cvs(lp)*(isentrope_n(lp) - 1)/(pS + isentrope_B(lp)) - cvs(vp)*(isentrope_n(vp) - 1) &
                & /(pS + isentrope_B(vp)))/((ml*(cvs(lp)*(isentrope_n(lp) - 1)/(pS + isentrope_B(lp)) - cvs(vp)*(isentrope_n(vp) &
                & - 1)/(pS + isentrope_B(vp))) + mT*cvs(vp)*(isentrope_n(vp) - 1)/(pS + isentrope_B(vp)) + mCVGP)**2)
            Jac(2, &
                & 2) = 1 + (ml*(cvs(vp)*isentrope_n(vp) - cvs(lp)*isentrope_n(lp)) - mT*cvs(vp)*isentrope_n(vp) - mCPD) &
                & *(ml*(cvs(lp)*(isentrope_n(lp) - 1)/(pS + isentrope_B(lp))**2 - cvs(vp)*(isentrope_n(vp) - 1)/(pS &
                & + isentrope_B(vp))**2) + mT*cvs(vp)*(isentrope_n(vp) - 1)/(pS + isentrope_B(vp))**2 + mCVGP2)/(ml*(cvs(lp) &
                & *(isentrope_n(lp) - 1)/(pS + isentrope_B(lp)) - cvs(vp)*(isentrope_n(vp) - 1)/(pS + isentrope_B(vp))) &
                & + mT*cvs(vp)*(isentrope_n(vp) - 1)/(pS + isentrope_B(vp)) + mCVGP)**2

            detJ = Jac(1, 1)*Jac(2, 2) - Jac(1, 2)*Jac(2, 1)
            ! singular Jacobian: no usable Newton direction, accept the current (best) state
            if (detJ == 0.0_wp) exit

            InvJac(1, 1) = Jac(2, 2)/detJ
            InvJac(1, 2) = -Jac(1, 2)/detJ
            InvJac(2, 1) = -Jac(2, 1)/detJ
            InvJac(2, 2) = Jac(1, 1)/detJ

            DeltamP(1) = -(InvJac(1, 1)*R2D(1) + InvJac(1, 2)*R2D(2))
            DeltamP(2) = -(InvJac(2, 1)*R2D(1) + InvJac(2, 2)*R2D(2))

            ! backtracking line search: halve the step until the residual decreases, keeping the state
            ! physical (0 <= ml <= mT, pS above the stiffened-gas floor)
            lambda = 1.0_wp
            do ls = 1, ptg_ls_max
                ml_try = min(max(ml + lambda*DeltamP(1), 0.0_wp), mT)
                pS_try = max(pS + lambda*DeltamP(2), pmin)
                call s_compute_ptg_residual(ml_try, mT, pS_try, j, k, l, q_cons_vf, rhoe, R2D_try, TS_try, mCP_try, mQ_try, &
                                            & mCVGP_try, mCVGP2_try, mCPD_try)
                resnorm_try = sqrt(R2D_try(1)**2 + R2D_try(2)**2)
                if ((resnorm_try < resnorm) .or. (ls == ptg_ls_max)) exit
                lambda = 0.5_wp*lambda
            end do

            ! Stop when no backtracking step reduces the residual (e.g. clamped at single-phase boundary
            ! ml = 0 or ml = mT, at round-off, or NaN), preserving the last accepted state for pT fallback.
            if (.not. (resnorm_try < resnorm)) exit

            ! accept the trial state
            ml = ml_try; pS = pS_try; R2D = R2D_try; resnorm = resnorm_try
            TS = TS_try; mCP = mCP_try; mQ = mQ_try
            mCVGP = mCVGP_try; mCVGP2 = mCVGP2_try; mCPD = mCPD_try
        end do

        ! commit the reacting masses (mT conserved) and set the common temperature
        q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, l) = ml
        q_cons_vf(vp + eqn_idx%cont%beg - 1)%sf(j, k, l) = mT - ml

        TS = (rhoe + pS - mQ)/mCP

    end subroutine s_infinite_ptg_relaxation_k

    !> Correct the partial densities of the reacting fluids in case one of them is negative but their sum is positive. Inert phases
    !! are not corrected at this moment
    subroutine s_correct_partial_densities(MCT, q_cons_vf, rM, j, k, l)

        $:GPU_ROUTINE(function_name='s_correct_partial_densities', parallelism='[seq]', cray_noinline=True)

        !> @name variables for the correction of the reacting partial densities
        !> @{
        real(wp), intent(out)                                  :: MCT
        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(inout)                                :: rM
        integer, intent(in)                                    :: j, k, l
        !> @}
        if (rM < 0.0_wp) then
            if ((q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, &
                & l) >= -1.0_wp*mixM) .and. (q_cons_vf(vp + eqn_idx%cont%beg - 1)%sf(j, k, l) >= -1.0_wp*mixM)) then
                q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, l) = 0.0_wp

                q_cons_vf(vp + eqn_idx%cont%beg - 1)%sf(j, k, l) = 0.0_wp

                rM = q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, l) + q_cons_vf(vp + eqn_idx%cont%beg - 1)%sf(j, k, l)
            end if
        end if

        ! TODO: Consider partitioning partial densities instead of absolute-value correction
        MCT = 2*mixM

        ! correcting the partial densities of the reacting fluids. What to do for the nonreacting ones?
        if (q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, l) < 0.0_wp) then
            q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, l) = MCT*rM

            q_cons_vf(vp + eqn_idx%cont%beg - 1)%sf(j, k, l) = (1.0_wp - MCT)*rM
        else if (q_cons_vf(vp + eqn_idx%cont%beg - 1)%sf(j, k, l) < 0.0_wp) then
            q_cons_vf(lp + eqn_idx%cont%beg - 1)%sf(j, k, l) = (1.0_wp - MCT)*rM

            q_cons_vf(vp + eqn_idx%cont%beg - 1)%sf(j, k, l) = MCT*rM
        end if

    end subroutine s_correct_partial_densities

    !> Finalize the phase change module
    impure subroutine s_finalize_relaxation_solver_module

        real(wp) :: solves, updates, update_max, seconds, cells, cold_mix, hot_mix, hot_rej, tot_mix
        real(wp) :: band_cold, band_hot, band_tot, scan_fb, min_p_1e6, min_p_001, pure_fb
        real(wp) :: enter_001, above_001, rest_001, snd_max_001, snd_max_1e6, diag_seconds
        real(wp) :: above_root, restored, changed, snd_cnt, snd_sum, snd_min, snd_max

        if (pt_jwl == 0) return
        call s_mpi_allreduce_sum(pt_solves, solves)
        call s_mpi_allreduce_sum(pt_updates, updates)
        call s_mpi_allreduce_sum(pt_cells, cells)
        call s_mpi_allreduce_sum(pt_cold_mix, cold_mix)
        call s_mpi_allreduce_sum(pt_hot_mix, hot_mix)
        call s_mpi_allreduce_sum(pt_hot_rej, hot_rej)
        call s_mpi_allreduce_sum(pt_band_cold, band_cold)
        call s_mpi_allreduce_sum(pt_band_hot, band_hot)
        call s_mpi_allreduce_sum(pt_scan_fb, scan_fb)
        call s_mpi_allreduce_sum(pt_pure, pure_fb)
        call s_mpi_allreduce_sum(pt_enter_001, enter_001)
        call s_mpi_allreduce_max(pt_update_max, update_max)
        call s_mpi_allreduce_max(pt_seconds, seconds)
        call s_mpi_allreduce_max(pt_diag_seconds, diag_seconds)
        if (jwl_pt_diagnostics .or. jwl_pt_restore) then
            call s_mpi_allreduce_sum(pt_above_root, above_root)
            call s_mpi_allreduce_sum(pt_restored, restored)
            call s_mpi_allreduce_sum(pt_changed, changed)
            call s_mpi_allreduce_sum(pt_sound_count, snd_cnt)
            call s_mpi_allreduce_sum(pt_sound_sum, snd_sum)
            call s_mpi_allreduce_min(pt_sound_min, snd_min)
            call s_mpi_allreduce_max(pt_sound_max, snd_max)
            call s_mpi_allreduce_sum(pt_above_001, above_001)
            call s_mpi_allreduce_sum(pt_rest_001, rest_001)
            call s_mpi_allreduce_max(pt_snd_max_1e6, snd_max_1e6)
            call s_mpi_allreduce_max(pt_snd_max_001, snd_max_001)
            call s_mpi_allreduce_min(pt_min_p_1e6, min_p_1e6)
            call s_mpi_allreduce_min(pt_min_p_001, min_p_001)
        end if
        if (allocated(pt_y_prev)) then
            @:DEALLOCATE(pt_y_prev)
        end if
        if (proc_rank == 0 .and. pt_call_unit /= 0) then
            close (pt_call_unit)
            pt_call_unit = 0
        end if
        if (proc_rank == 0) then
            print '(A,I0,A,I0)', ' JWL PT relaxation: relax_model ', relax_model, ', jwl_pt_start ', jwl_pt_start
            print '(A,ES12.5,A,ES12.5)', '   cells visited ', cells, ', mixed-cell solves ', solves
            if (solves > 0._wp) print '(A,F10.4,A,I0)', '   Newton updates per solve: mean ', updates/solves, ', max ', &
                & nint(update_max)
            tot_mix = cold_mix + hot_mix
            if (tot_mix > 0._wp) print '(A,ES12.5,A,ES12.5,A,F7.3,A,ES12.5,A,F7.3,A)', &
                & '   mixing zone (1e-6 < Y < 1-1e-6): newly mixed ', cold_mix, ', persistently mixed ', hot_mix, ' (f_cold=', &
                & 100._wp*cold_mix/tot_mix, '%), hot rejected ', hot_rej, ' (f_rej=', 100._wp*hot_rej/max(hot_mix, 1._wp), '%)'
            band_tot = band_cold + band_hot
            if (band_tot > 0._wp) print '(A,ES12.5,A,ES12.5,A,F7.3,A)', '   interface band (0.01 < Y < 0.99): newly mixed ', &
                & band_cold, ', persistently mixed ', band_hot, ' (f_cold=', 100._wp*band_cold/band_tot, '%)'
            if (band_tot > 0._wp) print '(A,ES12.5,A,F7.3,A)', '   interface band entries (0.01 < Y < 0.99): ', enter_001, &
                & ' (f_enter=', 100._wp*enter_001/band_tot, '%)'
            print '(A,ES12.5)', '   scan fallbacks (ns > 0) ', scan_fb
            print '(A,ES12.5)', '   pure-limit cells (no equilibrium, Y or 1-Y <= 1e-8) ', pure_fb
            if (jwl_pt_diagnostics .or. jwl_pt_restore) then
                print '(A,ES12.5)', '   above-root returns ', above_root
                print '(A,ES12.5)', '   above-root corrections ', restored
                print '(A,ES12.5)', '   above-root changes ', changed
                print '(A,ES12.5)', '   sound-speed ratio count ', snd_cnt
                if (snd_cnt > 0._wp) then
                    print '(A,ES12.5)', '   sound-speed ratio min ', snd_min
                    print '(A,ES12.5)', '   sound-speed ratio mean ', snd_sum/snd_cnt
                    print '(A,ES12.5)', '   sound-speed ratio max ', snd_max
                end if
                print '(A,ES12.5)', '   above-root returns (0.01 < Y < 0.99) ', above_001
                print '(A,ES12.5)', '   above-root corrections (0.01 < Y < 0.99) ', rest_001
                print '(A,ES12.5)', '   sound-speed ratio max (1e-6 < Y < 1-1e-6) ', snd_max_1e6
                print '(A,ES12.5)', '   sound-speed ratio max (0.01 < Y < 0.99) ', snd_max_001
                print '(A,ES12.5)', '   min products pressure (1e-6 < Y < 1-1e-6) ', min_p_1e6
                print '(A,ES12.5)', '   min products pressure (0.01 < Y < 0.99) ', min_p_001
                if (diag_seconds > 0._wp) print '(A,ES12.5,A)', '   wall time in separate diag loop (slowest rank) ', &
                    & diag_seconds, ' s'
            end if
            print '(A,ES12.5,A)', '   wall time in the relaxation loop (slowest rank) ', seconds, ' s'
            if (cells > 0._wp) print '(A,ES12.5,A)', '   per cell visited (all ranks) ', seconds*real(num_procs, &
                & wp)/cells*1.e9_wp, ' ns rank-time'
        end if

    end subroutine s_finalize_relaxation_solver_module

end module m_phase_change
