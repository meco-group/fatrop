//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_pd_solver_orig_hxx__
#define __fatrop_soft_pd_solver_orig_hxx__

#include "fatrop/linear_algebra/linear_solver.hxx"
#include "fatrop/soft/aug_system_solver.hpp"
#include "fatrop/soft/pd_solver_orig.hpp"
#include "fatrop/soft/pd_system_orig.hxx"
#include "fatrop/soft/slack_elimination.hpp"

namespace fatrop
{
    template <typename Base>
    PdSolverOrig<SoftType<Base>>::PdSolverOrig(
        const ProblemInfo<SoftType<Base>> &info,
        const std::shared_ptr<AugSystemSolver<SoftType<Base>>> &aug_system_solver)
        : LinearSolver<PdSolverOrig<SoftType<Base>>, PdSystemType<SoftType<Base>>>(
              LinearSystem<PdSystemType<SoftType<Base>>>::m(info)),
          base_solver_(std::make_shared<PdSolverOrig<Base>>(info.base, aug_system_solver)),
          sigma_inverse_(info.number_of_soft_slack_variables),
          ss_(info.number_of_soft_slack_variables), D_e_base_(info.number_of_eq_constraints),
          rhs_g_base_(info.number_of_eq_constraints)
    {
    }

    //    [ K_base    T^T  ] [ x_base ] = [ -rhs_base ]
    //    [ T        D_t   ] [ t, z_t ] = [ -rhs_t    ]
    //
    // Eliminating t, zl_t and zu_t adds 1/Sigma_t to D_e and -sign ss_t/Sigma_t to g of the
    // constraint each soft slack relaxes, see slack_elimination.hpp. What remains is the system
    // of the base problem.
    template <typename Base>
    void PdSolverOrig<SoftType<Base>>::reduce(LinearSystem<PdSystemType<SoftType<Base>>> &ls)
    {
        const ProblemInfo<SoftType<Base>> &info = ls.info_;
        const Index n_t = info.number_of_soft_slack_variables;
        const Index o_t = info.offset_soft_slack;
        internal::slack_reduce(ls.D_x_.block(n_t, info.offset_slack + o_t),
                               ls.Sl_i_.block(n_t, o_t), ls.Su_i_.block(n_t, o_t),
                               ls.Zl_i_.block(n_t, o_t), ls.Zu_i_.block(n_t, o_t),
                               ls.rhs_f_s_.block(n_t, o_t), ls.rhs_cl_.block(n_t, o_t),
                               ls.rhs_cu_.block(n_t, o_t), sigma_inverse_, ss_);
        D_e_base_ = ls.D_e_;
        rhs_g_base_ = ls.rhs_g_;
        for (Index j = 0; j < n_t; j++)
        {
            const Index r = info.soft_slack_row[j];
            D_e_base_(r) += sigma_inverse_(j);
            rhs_g_base_(r) -= info.soft_slack_sign[j] * sigma_inverse_(j) * ss_(j);
        }
    }

    template <typename Base>
    void PdSolverOrig<SoftType<Base>>::dereduce(LinearSystem<PdSystemType<SoftType<Base>>> &ls,
                                                VecRealView &x)
    {
        const ProblemInfo<SoftType<Base>> &info = ls.info_;
        const Index n_t = info.number_of_soft_slack_variables;
        const Index o_t = info.offset_soft_slack;
        VecRealView t = x.block(n_t, info.pd_orig_offset_soft_slack);
        VecRealView zl = x.block(n_t, info.pd_orig_offset_soft_zl);
        VecRealView zu = x.block(n_t, info.pd_orig_offset_soft_zu);
        t = 0.;
        info.soft_slack_gather(
            x.block(info.number_of_eq_constraints, info.base.pd_orig_offset_mult), 1.0, t);
        internal::slack_dereduce(sigma_inverse_, ss_, ls.Sl_i_.block(n_t, o_t),
                                 ls.Su_i_.block(n_t, o_t), ls.Zl_i_.block(n_t, o_t),
                                 ls.Zu_i_.block(n_t, o_t), ls.rhs_cl_.block(n_t, o_t),
                                 ls.rhs_cu_.block(n_t, o_t), t, zl, zu);
    }

    template <typename Base>
    LinsolReturnFlag
    PdSolverOrig<SoftType<Base>>::solve_once_impl(LinearSystem<PdSystemType<SoftType<Base>>> &ls,
                                                  VecRealView &x)
    {
        reduce(ls);
        LinearSystem<PdSystemType<Base>> ls_base = ls.base_system(D_e_base_, rhs_g_base_);
        VecRealView x_base = x.block(ls.info_.pd_orig_offset_soft_slack, 0);
        LinsolReturnFlag ret = base_solver_->solve_once(ls_base, x_base);
        dereduce(ls, x);
        return ret;
    }

    template <typename Base>
    void
    PdSolverOrig<SoftType<Base>>::solve_rhs_impl(LinearSystem<PdSystemType<SoftType<Base>>> &ls,
                                                 VecRealView &x)
    {
        reduce(ls);
        LinearSystem<PdSystemType<Base>> ls_base = ls.base_system(D_e_base_, rhs_g_base_);
        VecRealView x_base = x.block(ls.info_.pd_orig_offset_soft_slack, 0);
        base_solver_->solve_rhs(ls_base, x_base);
        dereduce(ls, x);
    }
} // namespace fatrop

#endif // __fatrop_soft_pd_solver_orig_hxx__
