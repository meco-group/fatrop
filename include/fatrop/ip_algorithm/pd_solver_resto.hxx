//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_ip_algorithm_pd_solver_resto_hxx__
#define __fatrop_ip_algorithm_pd_solver_resto_hxx__

#include "fatrop/ip_algorithm/pd_solver_resto.hpp"
#include "fatrop/ip_algorithm/slack_elimination.hpp"
#include "fatrop/linear_algebra/linear_solver.hxx"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/resto/problem_info.hpp"

namespace fatrop
{
    namespace internal
    {
        /// Eliminate p and n: X_inverse and ss of [p; n], and D_e and g of the original system.
        /// The slack vectors start at p, D_x at the damping of p.
        template <typename Info>
        void resto_reduce(const Info &info, const VecRealView &D_x, const VecRealView &Sl,
                          const VecRealView &Zl, const VecRealView &rhs_f_s,
                          const VecRealView &rhs_cl, const VecRealView &D_e,
                          const VecRealView &rhs_g, VecRealView &X_inverse, VecRealView &ss,
                          VecRealView &D_e_orig, VecRealView &rhs_g_orig)
        {
            const Index n_eq = info.number_of_eq_constraints;
            slack_reduce(D_x, Sl, Zl, rhs_f_s, rhs_cl, X_inverse, ss);
            const VecRealScalar zero(n_eq, 0.);
            for (Index o : {Index(0), n_eq})
            {
                VecRealView X_inverse_o = X_inverse.block(n_eq, o);
                VecRealView ss_o = ss.block(n_eq, o);
                X_inverse_o = if_else(info.constraint_allows_dual_damping, X_inverse_o, zero);
                ss_o = if_else(info.constraint_allows_dual_damping, ss_o, zero);
            }
            const VecRealView Xpm1 = X_inverse.block(n_eq, 0);
            const VecRealView Xnm1 = X_inverse.block(n_eq, n_eq);
            D_e_orig = D_e + Xpm1 + Xnm1;
            rhs_g_orig = rhs_g - Xpm1 * ss.block(n_eq, 0) + Xnm1 * ss.block(n_eq, n_eq);
        }

        /// Recover [p; n] and their lower bound multipliers from the multipliers mult.
        template <typename Info>
        void resto_dereduce(const Info &info, const VecRealView &X_inverse,
                            const VecRealView &ss, const VecRealView &Sl, const VecRealView &Zl,
                            const VecRealView &rhs_cl, const VecRealView &mult, VecRealView &pn,
                            VecRealView &zl)
        {
            const Index n_eq = info.number_of_eq_constraints;
            pn.block(n_eq, 0) = mult;
            pn.block(n_eq, n_eq) = -1. * mult;
            slack_dereduce(X_inverse, ss, Sl, Zl, rhs_cl, pn, zl);
            const VecRealScalar zero(n_eq, 0.);
            for (Index o : {Index(0), n_eq})
            {
                VecRealView pn_o = pn.block(n_eq, o);
                VecRealView zl_o = zl.block(n_eq, o);
                pn_o = if_else(info.constraint_allows_dual_damping, pn_o, zero);
                zl_o = if_else(info.constraint_allows_dual_damping, zl_o, zero);
            }
        }
    } // namespace internal

    template <typename ProblemType>
    PdSolverResto<ProblemType>::PdSolverResto(
        const ProblemInfo<RestoType<ProblemType>> &info,
        const std::shared_ptr<PdSolverOrig<ProblemType>> &orig_solver)
        : LinearSolver<PdSolverResto<ProblemType>, PdSystemResto<ProblemType>>(
              LinearSystem<PdSystemResto<ProblemType>>::m(info)),
          orig_solver_(orig_solver), D_e_orig_(info.number_of_eq_constraints),
          rhs_g_orig_(info.number_of_eq_constraints), X_inverse_(2 * info.number_of_eq_constraints),
          ss_(2 * info.number_of_eq_constraints),
          x_orig_(LinearSystem<PdSystemType<ProblemType>>::m(info))
    {
    }

    //
    // [ H    A^T |             ] [x]  = - [ f_x ]
    // [ A   -D_e |  +I -I      ] [l]  = - [  g  ]
    //     ------ | ---------
    // [       I  | Dx     -I   ] [p]  = - [ f_p ]
    // [      -I  |   Dx     -I ] [n]  = - [ f_n ]
    // [          |  Zp    P    ] [zp] = - [ rhs_cp ]
    // [          |     Zn    N ] [zn] = - [ rhs_cn ]
    //
    // The slacks and dual bounds of the original system are omitted, they don't affect this
    // elimination. p and n are eliminated as in slack_elimination.hpp:
    //
    // [ H    A^T  ] [x]  = - [ f_x  ]
    // [ A   -D_ee ] [l]  = - [  gg  ]
    //
    // with D_ee = D_e + Xp^{-1} + Xn^{-1} and gg = g - Xp^{-1} f_pp + Xn^{-1} f_nn, the
    // original system.
    //
    // p and n are only used in the constraints that allow dual damping. For the other ones (the
    // OCP dynamics, which would change the structure of the system) they are fixed at zero by
    // infinite bounds, and left out here.
    template <typename ProblemType>
    void PdSolverResto<ProblemType>::reduce(LinearSystem<PdSystemResto<ProblemType>> &ls)
    {
        const ProblemInfo<RestoType<ProblemType>> &info = ls.info_;
        const Index n_pn = 2 * info.number_of_eq_constraints;
        internal::resto_reduce(info, ls.D_x_.block(n_pn, info.offset_slack_p),
                               ls.Sl_i_.block(n_pn, info.offset_p),
                               ls.Zl_i_.block(n_pn, info.offset_p),
                               ls.rhs_f_s_.block(n_pn, info.offset_p),
                               ls.rhs_cl_.block(n_pn, info.offset_p), ls.D_e_, ls.rhs_g_,
                               X_inverse_, ss_, D_e_orig_, rhs_g_orig_);
    }

    template <typename ProblemType>
    void PdSolverResto<ProblemType>::dereduce(LinearSystem<PdSystemResto<ProblemType>> &ls,
                                              VecRealView &x)
    {
        const ProblemInfo<RestoType<ProblemType>> &info = ls.info_;
        const Index n_s = info.number_of_slack_variables;
        const Index n_eq = info.number_of_eq_constraints;
        const Index n_pn = 2 * n_eq;
        const VecRealView orig_mult = x_orig_.block(n_eq, info.pd_orig_offset_mult);
        x.block(info.number_of_tangent_variables, info.pd_resto_offset_primal) =
            x_orig_.block(info.number_of_tangent_variables, info.pd_orig_offset_primal);
        x.block(n_s, info.pd_resto_offset_slack) = x_orig_.block(n_s, info.pd_orig_offset_slack);
        x.block(n_eq, info.pd_resto_offset_mult) = orig_mult;
        x.block(n_s, info.pd_resto_offset_zl) = x_orig_.block(n_s, info.pd_orig_offset_zl);
        x.block(n_s, info.pd_resto_offset_zu) = x_orig_.block(n_s, info.pd_orig_offset_zu);

        VecRealView x_pn =
            x.block(info.number_of_slack_variables_resto, info.pd_resto_offset_slack)
                .block(n_pn, info.offset_p);
        VecRealView x_zpn = x.block(info.number_of_slack_variables_resto, info.pd_resto_offset_zl)
                                .block(n_pn, info.offset_p);
        internal::resto_dereduce(info, X_inverse_, ss_, ls.Sl_i_.block(n_pn, info.offset_p),
                                 ls.Zl_i_.block(n_pn, info.offset_p),
                                 ls.rhs_cl_.block(n_pn, info.offset_p), orig_mult, x_pn, x_zpn);
    }

    template <typename ProblemType>
    LinearSystem<PdSystemType<ProblemType>>
    PdSolverResto<ProblemType>::orig_system(LinearSystem<PdSystemResto<ProblemType>> &ls)
    {
        const ProblemInfo<RestoType<ProblemType>> &info = ls.info_;
        const Index n_s = info.number_of_slack_variables;
        VecRealView rhs_f_s = ls.rhs_f_s_.block(n_s, 0);
        VecRealView rhs_cl = ls.rhs_cl_.block(n_s, 0);
        VecRealView rhs_cu = ls.rhs_cu_.block(n_s, 0);
        VecRealView rhs_g = rhs_g_orig_;
        return LinearSystem<PdSystemType<ProblemType>>(
            info, ls.jac_, ls.hess_, ls.D_x_.block(info.number_of_tangent_variables + n_s, 0),
            false, D_e_orig_, ls.Sl_i_.block(n_s, 0), ls.Su_i_.block(n_s, 0),
            ls.Zl_i_.block(n_s, 0), ls.Zu_i_.block(n_s, 0), ls.rhs_f_x_, rhs_f_s, rhs_g, rhs_cl,
            rhs_cu);
    }

    template <typename ProblemType>
    LinsolReturnFlag
    PdSolverResto<ProblemType>::solve_once_impl(LinearSystem<PdSystemResto<ProblemType>> &ls,
                                                VecRealView &x)
    {
        reduce(ls);
        LinearSystem<PdSystemType<ProblemType>> ls_orig = orig_system(ls);
        LinsolReturnFlag ret = orig_solver_->solve_once(ls_orig, x_orig_);
        dereduce(ls, x);
        return ret;
    }

    template <typename ProblemType>
    void
    PdSolverResto<ProblemType>::solve_rhs_impl(LinearSystem<PdSystemResto<ProblemType>> &ls,
                                               VecRealView &x)
    {
        reduce(ls);
        LinearSystem<PdSystemType<ProblemType>> ls_orig = orig_system(ls);
        orig_solver_->solve_rhs(ls_orig, x_orig_);
        dereduce(ls, x);
    }
} // namespace fatrop

#endif // __fatrop_ip_algorithm_pd_solver_resto_hxx__
