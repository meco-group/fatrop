//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_problem_info_hpp__
#define __fatrop_soft_problem_info_hpp__

#include "fatrop/context/context.hpp"
#include "fatrop/linear_algebra/fwd.hpp"
#include "fatrop/linear_algebra/vector.hpp"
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
     * The layout is that of the base problem, apart from number_of_slack_variables, which counts
     * the soft slacks too, so the views of ProblemInfoBase on [x, s] and on the slacks cover
     * [x, s, t] and [s, t]. The primal-dual vector is the one of the base problem followed by
     * [t, zl_t, zu_t]: the pd_orig_x and pd_orig_mult views still apply, the slack parts are
     * reached through pd_orig_base and pd_orig_*_t. In the restoration phase it is followed by
     * [p, n, zl_pn, zu_pn], reached through pd_resto_soft and pd_resto_*pn; the pd_resto_* views
     * of ProblemInfo<RestoType<SoftType<Base>>> on [x, s, p, n, lam, zl, zu] are not used.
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

        /// Slacks s of the base problem, of a vector over the slacks [s, t] (or [s, t, p, n])
        VecRealView slack_base(const VecRealView &v) const
        {
            return v.block(offset_soft_slack, 0);
        }
        /// Soft slacks t of a vector over the slacks [s, t] (or [s, t, p, n])
        VecRealView slack_t(const VecRealView &v) const
        {
            return v.block(number_of_soft_slack_variables, offset_soft_slack);
        }
        /// x and s of the base problem, of a vector over [x, s, t] (or [x, s, t, p, n])
        VecRealView xs_base(const VecRealView &v) const
        {
            return v.block(this->number_of_tangent_variables + offset_soft_slack, 0);
        }
        /// t part of a vector over [x, s, t] (or [x, s, t, p, n])
        VecRealView t(const VecRealView &v) const
        {
            return v.block(number_of_soft_slack_variables, this->offset_slack + offset_soft_slack);
        }

        /// Parts of a vector over the primal-dual system [base, t, zl_t, zu_t]
        VecRealView pd_orig_base(const VecRealView &v) const
        {
            return v.block(pd_orig_offset_soft_slack, 0);
        }
        VecRealView pd_orig_t(const VecRealView &v) const
        {
            return v.block(number_of_soft_slack_variables, pd_orig_offset_soft_slack);
        }
        VecRealView pd_orig_zl_t(const VecRealView &v) const
        {
            return v.block(number_of_soft_slack_variables, pd_orig_offset_soft_zl);
        }
        VecRealView pd_orig_zu_t(const VecRealView &v) const
        {
            return v.block(number_of_soft_slack_variables, pd_orig_offset_soft_zu);
        }

        /// Parts of a vector over the restoration system [soft, p, n, zl_pn, zu_pn]
        VecRealView pd_resto_soft(const VecRealView &v) const
        {
            return v.block(pd_resto_offset_pn, 0);
        }
        VecRealView pd_resto_pn(const VecRealView &v) const
        {
            return v.block(2 * this->number_of_eq_constraints, pd_resto_offset_pn);
        }
        VecRealView pd_resto_zl_pn(const VecRealView &v) const
        {
            return v.block(2 * this->number_of_eq_constraints, pd_resto_offset_zl_pn);
        }
        VecRealView pd_resto_zu_pn(const VecRealView &v) const
        {
            return v.block(2 * this->number_of_eq_constraints, pd_resto_offset_zu_pn);
        }

        /// rows[soft_slack_row[j]] += alpha * soft_slack_sign[j] * t[j]
        void soft_slack_scatter(const VecRealView &t, const Scalar alpha, VecRealView &rows) const;
        /// t[j] += alpha * soft_slack_sign[j] * rows[soft_slack_row[j]]
        void soft_slack_gather(const VecRealView &rows, const Scalar alpha, VecRealView &t) const;
    };
} // namespace fatrop

#endif // __fatrop_soft_problem_info_hpp__
