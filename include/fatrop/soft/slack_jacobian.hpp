//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_slack_jacobian_hpp__
#define __fatrop_soft_slack_jacobian_hpp__

#include "fatrop/context/context.hpp"
#include "fatrop/ip_algorithm/slack_jacobian.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/resto/problem_info.hpp"
#include "fatrop/soft/problem_info.hpp"

namespace fatrop
{
    /**
     * @brief out = alpha * y + J_s^T mult_eq for a problem with soft constraints, with J_s the
     *        Jacobian of the constraints with respect to the slacks [s, t].
     *
     * The columns of s are the ones of the base problem, see
     * fatrop/ip_algorithm/slack_jacobian.hpp. A soft slack adds sign to the row it relaxes.
     */
    template <typename Base>
    void slack_jacobian_transpose_apply_on_right(const ProblemInfo<SoftType<Base>> &info,
                                                 const VecRealView &mult_eq, Scalar alpha,
                                                 const VecRealView &y, VecRealView &out)
    {
        const Index n_t = info.number_of_soft_slack_variables;
        VecRealView out_s = out.block(info.offset_soft_slack, 0);
        slack_jacobian_transpose_apply_on_right(info.base, mult_eq, alpha,
                                                y.block(info.offset_soft_slack, 0), out_s);
        VecRealView out_t = out.block(n_t, info.offset_soft_slack);
        out_t = alpha * y.block(n_t, info.offset_soft_slack);
        info.soft_slack_gather(mult_eq, 1.0, out_t);
    }

    /**
     * @brief The same for the restoration problem of a problem with soft constraints, with the
     *        slacks [s, t, p, n]; see fatrop/resto/slack_jacobian.hpp for p and n.
     */
    template <typename Base>
    void slack_jacobian_transpose_apply_on_right(const ProblemInfo<RestoType<SoftType<Base>>> &info,
                                                 const VecRealView &mult_eq, Scalar alpha,
                                                 const VecRealView &y, VecRealView &out)
    {
        const ProblemInfo<SoftType<Base>> &soft = info;
        VecRealView out_st = info.slack_s(out);
        slack_jacobian_transpose_apply_on_right(soft, mult_eq, alpha, info.slack_s(y), out_st);
        const Index n_eq = info.number_of_eq_constraints;
        VecRealView out_p = info.slack_p(out);
        VecRealView out_n = info.slack_n(out);
        out_p = alpha * info.slack_p(y) +
                if_else(info.constraint_allows_dual_damping, mult_eq, VecRealScalar(n_eq, 0.));
        out_n = alpha * info.slack_n(y) -
                if_else(info.constraint_allows_dual_damping, mult_eq, VecRealScalar(n_eq, 0.));
    }
} // namespace fatrop

#endif // __fatrop_soft_slack_jacobian_hpp__
