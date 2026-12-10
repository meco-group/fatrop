//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_nlp_problem_info__
#define __fatrop_nlp_problem_info__

#include "fatrop/context/context.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include <vector>

namespace fatrop
{
    /**
     * @brief Layout of the vectors of the interior-point algorithm, shared by all problem types.
     *
     * The variables are [x, s]: x in tangent space, then the slack variables s of the
     * inequality constraints. The equality constraints end with the rows g_ineq(x) - s = 0.
     * The primal-dual system is ordered [x, s, lam, zl, zu].
     *
     * Each ProblemInfo<ProblemType> derives from this class, fills its fields in its constructor
     * and adds what is specific to its problem type.
     */
    struct ProblemInfoBase
    {
        /// Number of primal variables (size of x itself, larger than the tangent size on manifolds)
        Index number_of_primal_variables;
        /// Number of tangent variables (size of a step in x)
        Index number_of_tangent_variables;

        /// Number of slack variables, one per inequality constraint
        Index number_of_slack_variables;
        /// Offset of s in [x, s]
        Index offset_slack;

        /// Number of equality constraints, including the slack rows g_ineq(x) - s = 0
        Index number_of_eq_constraints;
        /// Number of slack rows
        Index number_of_g_eq_slack;
        /// Offset of the slack rows among the equality constraints
        Index offset_g_eq_slack;

        /// Offsets in the primal-dual system [x, s, lam, zl, zu]
        Index pd_orig_offset_primal;
        Index pd_orig_offset_slack;
        Index pd_orig_offset_mult;
        Index pd_orig_offset_zl;
        Index pd_orig_offset_zu;

        /// Equality constraints whose p and n slacks are used by the restoration phase
        std::vector<bool> constraint_allows_dual_damping;

        /// x part of a vector over [x, s]
        VecRealView x(const VecRealView &v) const { return v.block(number_of_tangent_variables, 0); }
        /// s part of a vector over [x, s]
        VecRealView s(const VecRealView &v) const
        {
            return v.block(number_of_slack_variables, offset_slack);
        }
        /// x and s of a vector that starts with [x, s] (for the restoration problem [x, s, p, n])
        VecRealView xs(const VecRealView &v) const
        {
            return v.block(number_of_tangent_variables + number_of_slack_variables, 0);
        }
        /// s part of a vector over the slacks (for the restoration problem the slacks [s, p, n])
        VecRealView slack_s(const VecRealView &v) const
        {
            return v.block(number_of_slack_variables, 0);
        }
        /// Slack rows of a vector over the equality constraints
        VecRealView g_eq_slack(const VecRealView &v) const
        {
            return v.block(number_of_g_eq_slack, offset_g_eq_slack);
        }

        /// Parts of a vector over the primal-dual system [x, s, lam, zl, zu]
        VecRealView pd_orig_x(const VecRealView &v) const
        {
            return v.block(number_of_tangent_variables, pd_orig_offset_primal);
        }
        VecRealView pd_orig_s(const VecRealView &v) const
        {
            return v.block(number_of_slack_variables, pd_orig_offset_slack);
        }
        VecRealView pd_orig_mult(const VecRealView &v) const
        {
            return v.block(number_of_eq_constraints, pd_orig_offset_mult);
        }
        VecRealView pd_orig_zl(const VecRealView &v) const
        {
            return v.block(number_of_slack_variables, pd_orig_offset_zl);
        }
        VecRealView pd_orig_zu(const VecRealView &v) const
        {
            return v.block(number_of_slack_variables, pd_orig_offset_zu);
        }
    };

    template <typename ProblemType> struct ProblemInfo;

} // namespace fatrop

#endif //__fatrop_nlp_problem_info__
