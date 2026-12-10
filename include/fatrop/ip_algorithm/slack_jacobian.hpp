//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_ip_algorithm_slack_jacobian_hpp__
#define __fatrop_ip_algorithm_slack_jacobian_hpp__

#include "fatrop/context/context.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/nlp/problem_info.hpp"

namespace fatrop
{
    /**
     * @brief out = alpha * y + J_s^T mult_eq, with J_s the Jacobian of the constraints with
     *        respect to the slack variables s.
     *
     * The slacks come from the internal rewrite g_ineq(x) - s = 0, so J_s is -I on the rows of
     * the inequality constraints, independent of the problem. The restoration problem has its own
     * overload, in fatrop/resto/slack_jacobian.hpp.
     */
    template <typename ProblemType>
    void slack_jacobian_transpose_apply_on_right(const ProblemInfo<ProblemType> &info,
                                                 const VecRealView &mult_eq, Scalar alpha,
                                                 const VecRealView &y, VecRealView &out)
    {
        out = alpha * y;
        out.block(info.number_of_slack_variables, 0) =
            out.block(info.number_of_slack_variables, 0) -
            mult_eq.block(info.number_of_slack_variables, info.offset_g_eq_slack);
    }
} // namespace fatrop

#endif // __fatrop_ip_algorithm_slack_jacobian_hpp__
