//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_pd_solver_resto_hxx__
#define __fatrop_soft_pd_solver_resto_hxx__

#include "fatrop/linear_algebra/linear_solver.hxx"
#include "fatrop/soft/pd_solver_orig.hxx"
#include "fatrop/soft/pd_solver_resto.hpp"
#include "fatrop/soft/pd_system_resto.hxx"
#include "fatrop/ip_algorithm/pd_solver_resto.hxx"

namespace fatrop
{
    template <typename Base>
    PdSolverResto<SoftType<Base>>::PdSolverResto(
        const ProblemInfo<RestoType<SoftType<Base>>> &info,
        const std::shared_ptr<PdSolverOrig<SoftType<Base>>> &orig_solver)
        : LinearSolver<PdSolverResto<SoftType<Base>>, PdSystemResto<SoftType<Base>>>(
              LinearSystem<PdSystemResto<SoftType<Base>>>::m(info)),
          orig_solver_(orig_solver), X_inverse_(2 * info.number_of_eq_constraints),
          ss_(2 * info.number_of_eq_constraints), D_e_orig_(info.number_of_eq_constraints),
          rhs_g_orig_(info.number_of_eq_constraints)
    {
    }

    //    [ K_soft   [+I -I]^T ] [ x_soft   ] = [ -rhs_soft ]
    //    [ [+I -I]    D_pn    ] [ pn, z_pn ] = [ -rhs_pn   ]
    //
    // p and n are eliminated as in PdSolverResto<ProblemType>, see
    // fatrop/ip_algorithm/pd_solver_resto.hxx.
    template <typename Base>
    void PdSolverResto<SoftType<Base>>::reduce(LinearSystem<PdSystemResto<SoftType<Base>>> &ls)
    {
        const ProblemInfo<RestoType<SoftType<Base>>> &info = ls.info_;
        internal::resto_reduce(info, info.slack_pn(info.spn(ls.D_x_)), info.slack_pn(ls.Sl_i_),
                               info.slack_pn(ls.Zl_i_), info.slack_pn(ls.rhs_f_s_),
                               info.slack_pn(ls.rhs_cl_), ls.D_e_, ls.rhs_g_, X_inverse_, ss_,
                               D_e_orig_, rhs_g_orig_);
    }

    template <typename Base>
    void PdSolverResto<SoftType<Base>>::dereduce(LinearSystem<PdSystemResto<SoftType<Base>>> &ls,
                                                 VecRealView &x)
    {
        const ProblemInfo<RestoType<SoftType<Base>>> &info = ls.info_;
        VecRealView pn = info.pd_resto_pn(x);
        VecRealView zl = info.pd_resto_zl_pn(x);
        VecRealView zu = info.pd_resto_zu_pn(x);
        internal::resto_dereduce(info, X_inverse_, ss_, info.slack_pn(ls.Sl_i_),
                                 info.slack_pn(ls.Zl_i_), info.slack_pn(ls.rhs_cl_),
                                 info.pd_orig_mult(x), pn, zl);
        zu = 0.;
    }

    template <typename Base>
    LinsolReturnFlag PdSolverResto<SoftType<Base>>::solve_once_impl(
        LinearSystem<PdSystemResto<SoftType<Base>>> &ls, VecRealView &x)
    {
        reduce(ls);
        LinearSystem<PdSystemType<SoftType<Base>>> ls_orig =
            ls.soft_system(false, D_e_orig_, rhs_g_orig_);
        VecRealView x_orig = ls.info_.pd_resto_soft(x);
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
        VecRealView x_orig = ls.info_.pd_resto_soft(x);
        orig_solver_->solve_rhs(ls_orig, x_orig);
        dereduce(ls, x);
    }
} // namespace fatrop

#endif // __fatrop_soft_pd_solver_resto_hxx__
