//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_problem_info_hxx__
#define __fatrop_soft_problem_info_hxx__

#include "fatrop/common/exception.hpp"
#include "fatrop/ip_algorithm/pd_system_orig.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/soft/problem_info.hpp"

namespace fatrop
{
    template <typename Base>
    ProblemInfo<SoftType<Base>>::ProblemInfo(const ProblemDims<SoftType<Base>> &dims)
        : dims(dims), base(dims.base)
    {
        number_of_primal_variables = base.number_of_primal_variables;
        number_of_tangent_variables = base.number_of_tangent_variables;
        number_of_soft_slack_variables = dims.soft_rows.size();
        number_of_slack_variables = base.number_of_slack_variables + number_of_soft_slack_variables;
        offset_slack = base.offset_slack;
        number_of_eq_constraints = base.number_of_eq_constraints;
        number_of_g_eq_slack = base.number_of_g_eq_slack;
        offset_g_eq_slack = base.offset_g_eq_slack;

        offset_soft_slack = base.number_of_slack_variables;
        soft_slack_row.resize(number_of_soft_slack_variables);
        soft_slack_sign.resize(number_of_soft_slack_variables);
        for (Index j = 0; j < number_of_soft_slack_variables; j++)
        {
            fatrop_assert_msg(dims.soft_rows[j] >= 0 && dims.soft_rows[j] < number_of_g_eq_slack,
                              "A soft slack refers to a non-existing inequality constraint.");
            soft_slack_row[j] = offset_g_eq_slack + dims.soft_rows[j];
            soft_slack_sign[j] = dims.soft_upper[j] ? -1. : 1.;
        }

        pd_orig_offset_soft_slack = LinearSystem<PdSystemType<Base>>::m(base);
        pd_orig_offset_soft_zl = pd_orig_offset_soft_slack + number_of_soft_slack_variables;
        pd_orig_offset_soft_zu = pd_orig_offset_soft_zl + number_of_soft_slack_variables;

        number_of_slack_variables_resto = number_of_slack_variables + 2 * number_of_eq_constraints;
        pd_resto_offset_pn = pd_orig_offset_soft_zu + number_of_soft_slack_variables;
        pd_resto_offset_zl_pn = pd_resto_offset_pn + 2 * number_of_eq_constraints;
        pd_resto_offset_zu_pn = pd_resto_offset_zl_pn + 2 * number_of_eq_constraints;
        offset_slack_p = offset_slack + number_of_slack_variables;
        offset_slack_n = offset_slack_p + number_of_eq_constraints;
        offset_s = 0;
        offset_p = number_of_slack_variables;
        offset_n = offset_p + number_of_eq_constraints;

        constraint_allows_dual_damping = base.constraint_allows_dual_damping;
    }

    template <typename Base>
    void ProblemInfo<SoftType<Base>>::soft_slack_scatter(const VecRealView &t, const Scalar alpha,
                                                         VecRealView &rows) const
    {
        for (Index j = 0; j < number_of_soft_slack_variables; j++)
            rows(soft_slack_row[j]) += alpha * soft_slack_sign[j] * t(j);
    }

    template <typename Base>
    void ProblemInfo<SoftType<Base>>::soft_slack_gather(const VecRealView &rows, const Scalar alpha,
                                                        VecRealView &t) const
    {
        for (Index j = 0; j < number_of_soft_slack_variables; j++)
            t(j) += alpha * soft_slack_sign[j] * rows(soft_slack_row[j]);
    }
} // namespace fatrop

#endif // __fatrop_soft_problem_info_hxx__
