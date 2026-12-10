//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_problem_info_hpp__
#define __fatrop_soft_problem_info_hpp__

#include "fatrop/context/context.hpp"
#include "fatrop/linear_algebra/fwd.hpp"
#include "fatrop/soft/dims.hpp"
#include "fatrop/soft/fwd.hpp"
#include <vector>

namespace fatrop
{
    /**
     * @brief Specialization of ProblemInfo for problems with soft constraints.
     *
     * A soft slack t relaxes one bound of the inequality constraint g_i(x) - s_i = 0 of the base
     * problem: it becomes g_i(x) - s_i + sign * t = 0 with t >= 0, where sign is +1 for the lower
     * bound and -1 for the upper bound. The slack vector is [s, t].
     *
     * The layout is that of the base problem, apart from the fields that depend on the number of
     * slack variables, which count the soft slacks too. The primal-dual vector is the one of the
     * base problem followed by [t, zl_t, zu_t], so the inherited pd_orig_offset_* still locate
     * its first part. In the restoration phase it is followed by [p, n, zl_pn, zu_pn]; the
     * pd_resto_offset_* of ProblemInfo<RestoType<SoftType<Base>>> are not used.
     *
     * Pass @c base, not this object, to code of the base problem type.
     */
    template <typename Base> struct ProblemInfo<SoftType<Base>> : public ProblemInfo<Base>
    {
        ProblemInfo(const ProblemDims<SoftType<Base>> &dims);

        const ProblemInfo<Base> base; ///< Layout of the base problem.

        Index number_of_soft_slack_variables;
        Index offset_soft_slack;             ///< Offset of the soft slacks in the slack vector.
        std::vector<Index> soft_slack_row;   ///< Constraint each soft slack relaxes.
        std::vector<Scalar> soft_slack_sign; ///< +1 for a lower bound, -1 for an upper bound.

        Index pd_orig_offset_soft_slack;
        Index pd_orig_offset_soft_zl;
        Index pd_orig_offset_soft_zu;

        Index pd_resto_offset_pn;
        Index pd_resto_offset_zl_pn;
        Index pd_resto_offset_zu_pn;

        /// rows[soft_slack_row[j]] += alpha * soft_slack_sign[j] * t[j]
        void soft_slack_scatter(const VecRealView &t, const Scalar alpha, VecRealView &rows) const;
        /// t[j] += alpha * soft_slack_sign[j] * rows[soft_slack_row[j]]
        void soft_slack_gather(const VecRealView &rows, const Scalar alpha, VecRealView &t) const;
    };
} // namespace fatrop

#endif // __fatrop_soft_problem_info_hpp__
