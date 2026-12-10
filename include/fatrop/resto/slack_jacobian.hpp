//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_resto_slack_jacobian_hpp__
#define __fatrop_resto_slack_jacobian_hpp__

#include "fatrop/context/context.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/resto/problem_info.hpp"

namespace fatrop
{
    /**
     * @brief out = alpha * y + J_s^T mult_eq for the restoration problem, with J_s the Jacobian
     *        of the constraints with respect to its slack variables [s, p, n].
     *
     * The columns of s are -I on the rows of the inequality constraints, as for the base problem
     * (see fatrop/ip_algorithm/slack_jacobian.hpp). The equality constraints that allow dual
     * damping get the extra columns +I for p and -I for n.
     */
    template <typename Base>
    void slack_jacobian_transpose_apply_on_right(const ProblemInfo<RestoType<Base>> &info,
                                                 const VecRealView &mult_eq, Scalar alpha,
                                                 const VecRealView &y, VecRealView &out)
    {
        out = alpha * y;
        out.block(info.number_of_slack_variables, info.offset_s) =
            out.block(info.number_of_slack_variables, info.offset_s) -
            mult_eq.block(info.number_of_slack_variables, info.offset_g_eq_slack);
        const Index n_eq = info.number_of_eq_constraints;
        VecRealView out_p = out.block(n_eq, info.offset_p);
        VecRealView out_n = out.block(n_eq, info.offset_n);
        out_p = out_p +
                if_else(info.constraint_allows_dual_damping, mult_eq, VecRealScalar(n_eq, 0.));
        out_n = out_n -
                if_else(info.constraint_allows_dual_damping, mult_eq, VecRealScalar(n_eq, 0.));
    }
} // namespace fatrop

#endif // __fatrop_resto_slack_jacobian_hpp__
