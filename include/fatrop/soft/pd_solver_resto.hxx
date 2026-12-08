//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_pd_solver_resto_hxx__
#define __fatrop_soft_pd_solver_resto_hxx__

#include "fatrop/linear_algebra/linear_solver.hxx"
#include "fatrop/soft/pd_solver_orig.hxx"
#include "fatrop/soft/pd_solver_resto.hpp"
#include "fatrop/soft/pd_system_resto.hxx"
#include "fatrop/soft/slack_elimination.hpp"

namespace fatrop
{
    template <typename Base>
    PdSolverResto<SoftType<Base>>::PdSolverResto(
        const ProblemInfo<SoftType<Base>> &info,
        const std::shared_ptr<PdSolverOrig<SoftType<Base>>> &orig_solver)
        : LinearSolver<PdSolverResto<SoftType<Base>>, PdSystemResto<SoftType<Base>>>(
              LinearSystem<PdSystemResto<SoftType<Base>>>::m(info)),
          orig_solver_(orig_solver), sigma_inverse_(2 * info.number_of_eq_constraints),
          ss_(2 * info.number_of_eq_constraints), D_e_orig_(info.number_of_eq_constraints),
          rhs_g_orig_(info.number_of_eq_constraints)
    {
    }

    //    [ K_soft   [+I -I]^T ] [ x_soft   ] = [ -rhs_soft ]
    //    [ [+I -I]    D_pn    ] [ pn, z_pn ] = [ -rhs_pn   ]
    //
    // p and n are eliminated like the soft slacks, see slack_elimination.hpp. They are only
    // used in the constraints that allow dual damping, elsewhere they are zero.
    template <typename Base>
    void PdSolverResto<SoftType<Base>>::reduce(LinearSystem<PdSystemResto<SoftType<Base>>> &ls)
    {
        const ProblemInfo<SoftType<Base>> &info = ls.info_;
        const Index n_eq = info.number_of_eq_constraints;
        const Index n_pn = 2 * n_eq;
        internal::slack_reduce(
            ls.D_x_.block(n_pn, info.offset_slack_p), ls.Sl_i_.block(n_pn, info.offset_p),
            ls.Su_i_.block(n_pn, info.offset_p), ls.Zl_i_.block(n_pn, info.offset_p),
            ls.Zu_i_.block(n_pn, info.offset_p), ls.rhs_f_s_.block(n_pn, info.offset_p),
            ls.rhs_cl_.block(n_pn, info.offset_p), ls.rhs_cu_.block(n_pn, info.offset_p),
            sigma_inverse_, ss_);
        VecRealView sigma_inverse_p = sigma_inverse_.block(n_eq, 0);
        VecRealView sigma_inverse_n = sigma_inverse_.block(n_eq, n_eq);
        const VecRealScalar zero(n_eq, 0.);
        sigma_inverse_p = if_else(info.constraint_allows_dual_damping, sigma_inverse_p, zero);
        sigma_inverse_n = if_else(info.constraint_allows_dual_damping, sigma_inverse_n, zero);
        D_e_orig_ = ls.D_e_ + sigma_inverse_p + sigma_inverse_n;
        rhs_g_orig_ = ls.rhs_g_ - sigma_inverse_p * ss_.block(n_eq, 0) +
                      sigma_inverse_n * ss_.block(n_eq, n_eq);
    }

    template <typename Base>
    void PdSolverResto<SoftType<Base>>::dereduce(LinearSystem<PdSystemResto<SoftType<Base>>> &ls,
                                                 VecRealView &x)
    {
        const ProblemInfo<SoftType<Base>> &info = ls.info_;
        const Index n_eq = info.number_of_eq_constraints;
        const Index n_pn = 2 * n_eq;
        const VecRealView mult = x.block(n_eq, info.base.pd_orig_offset_mult);
        VecRealView pn = x.block(n_pn, info.pd_resto_offset_pn);
        VecRealView zl = x.block(n_pn, info.pd_resto_offset_zl_pn);
        VecRealView zu = x.block(n_pn, info.pd_resto_offset_zu_pn);
        pn.block(n_eq, 0) = mult;
        pn.block(n_eq, n_eq) = -1. * mult;
        internal::slack_dereduce(
            sigma_inverse_, ss_, ls.Sl_i_.block(n_pn, info.offset_p),
            ls.Su_i_.block(n_pn, info.offset_p), ls.Zl_i_.block(n_pn, info.offset_p),
            ls.Zu_i_.block(n_pn, info.offset_p), ls.rhs_cl_.block(n_pn, info.offset_p),
            ls.rhs_cu_.block(n_pn, info.offset_p), pn, zl, zu);
    }

    template <typename Base>
    LinsolReturnFlag PdSolverResto<SoftType<Base>>::solve_once_impl(
        LinearSystem<PdSystemResto<SoftType<Base>>> &ls, VecRealView &x)
    {
        reduce(ls);
        LinearSystem<PdSystemType<SoftType<Base>>> ls_orig =
            ls.soft_system(false, D_e_orig_, rhs_g_orig_);
        VecRealView x_orig = x.block(ls.info_.pd_resto_offset_pn, 0);
        LinsolReturnFlag ret = orig_solver_->solve_once(ls_orig, x_orig);
        dereduce(ls, x);
        return ret;
    }

    template <typename Base>
    void PdSolverResto<SoftType<Base>>::solve_rhs_impl(
        LinearSystem<PdSystemResto<SoftType<Base>>> &ls, VecRealView &x)
    {
        reduce(ls);
        LinearSystem<PdSystemType<SoftType<Base>>> ls_orig =
            ls.soft_system(false, D_e_orig_, rhs_g_orig_);
        VecRealView x_orig = x.block(ls.info_.pd_resto_offset_pn, 0);
        orig_solver_->solve_rhs(ls_orig, x_orig);
        dereduce(ls, x);
    }
} // namespace fatrop

#endif // __fatrop_soft_pd_solver_resto_hxx__
