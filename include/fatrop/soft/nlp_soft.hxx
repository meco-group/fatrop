//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_nlp_soft_hxx__
#define __fatrop_soft_nlp_soft_hxx__

#include "fatrop/common/exception.hpp"
#include "fatrop/soft/hessian.hpp"
#include "fatrop/soft/jacobian.hpp"
#include "fatrop/soft/nlp_soft.hpp"
#include "fatrop/soft/problem_info.hpp"
#include <cmath>
#include <limits>

namespace fatrop
{
    template <typename Base>
    ProblemDims<SoftType<Base>> NlpSoft<Base>::soft_dims(const NlpSp &nlp,
                                                         const std::vector<SoftConstraint> &soft)
    {
        // the bounds decide which sides of a row get a slack
        ProblemInfo<Base> info(nlp->problem_dims());
        VecRealAllocated lower(info.number_of_slack_variables);
        VecRealAllocated upper(info.number_of_slack_variables);
        nlp->get_bounds(info, lower, upper);
        std::vector<Index> rows;
        std::vector<bool> is_upper;
        for (const SoftConstraint &c : soft)
        {
            fatrop_assert_msg(c.row >= 0 && c.row < info.number_of_g_eq_slack,
                              "NlpSoft: soft row out of range.");
            for (bool up : {false, true})
            {
                if (std::isinf(up ? upper(c.row) : lower(c.row)))
                    continue;
                rows.push_back(c.row);
                is_upper.push_back(up);
            }
        }
        return ProblemDims<SoftType<Base>>(nlp->problem_dims(), rows, is_upper);
    }

    template <typename Base>
    NlpSoft<Base>::NlpSoft(const NlpSp &nlp, const std::vector<SoftConstraint> &soft)
        : nlp_(nlp), dims_(soft_dims(nlp, soft)), nlp_dims_(nlp->nlp_dims()),
          Z_(dims_.soft_rows.size()), z_(dims_.soft_rows.size())
    {
        nlp_dims_.number_of_ineq_constraints += Z_.m();
        // the slacks follow the order of the soft constraints, lower bound first
        Index t = 0;
        for (const SoftConstraint &c : soft)
            for (bool up : {false, true})
                if (t < Z_.m() && dims_.soft_rows[t] == c.row && dims_.soft_upper[t] == up)
                {
                    Z_(t) = up ? c.Zu : c.Zl;
                    z_(t) = up ? c.zu : c.zl;
                    t++;
                }
    }

    // The base problem sees the first info.offset_soft_slack entries of the slack vector.

    template <typename Base>
    void NlpSoft<Base>::eval_slack_gradient(const Info &info, const Scalar objective_scale,
                                            const VecRealView &primal_s,
                                            VecRealView &grad_s) const
    {
        const Index n_t = info.number_of_soft_slack_variables;
        grad_s.block(n_t, info.offset_soft_slack) =
            objective_scale * (Z_ * primal_s.block(n_t, info.offset_soft_slack) + z_);
    }

    template <typename Base>
    Index NlpSoft<Base>::eval_lag_hess(const Info &info, const Scalar objective_scale,
                                       const VecRealView &primal_x, const VecRealView &primal_s,
                                       const VecRealView &lam, Hessian<SoftType<Base>> &hess)
    {
        return nlp_->eval_lag_hess(info.base, objective_scale, primal_x,
                                   primal_s.block(info.offset_soft_slack, 0), lam, hess);
    }

    template <typename Base>
    Index NlpSoft<Base>::eval_constr_jac(const Info &info, const VecRealView &primal_x,
                                         const VecRealView &primal_s,
                                         Jacobian<SoftType<Base>> &jac)
    {
        return nlp_->eval_constr_jac(info.base, primal_x,
                                     primal_s.block(info.offset_soft_slack, 0), jac);
    }

    template <typename Base>
    Index NlpSoft<Base>::eval_derivatives(const Info &info, const Scalar objective_scale,
                                          const VecRealView &primal_x,
                                          const VecRealView &primal_s, const VecRealView &lam,
                                          VecRealView &grad_x, VecRealView &grad_s,
                                          Jacobian<SoftType<Base>> &jac,
                                          Hessian<SoftType<Base>> &hess)
    {
        VecRealView grad_s_base = grad_s.block(info.offset_soft_slack, 0);
        Index ret = nlp_->eval_derivatives(info.base, objective_scale, primal_x,
                                           primal_s.block(info.offset_soft_slack, 0), lam,
                                           grad_x, grad_s_base, jac, hess);
        eval_slack_gradient(info, objective_scale, primal_s, grad_s);
        return ret;
    }

    template <typename Base>
    Index NlpSoft<Base>::eval_constraint_violation(const Info &info, const VecRealView &primal_x,
                                                   const VecRealView &primal_s,
                                                   VecRealView &res)
    {
        Index ret = nlp_->eval_constraint_violation(
            info.base, primal_x, primal_s.block(info.offset_soft_slack, 0), res);
        info.soft_slack_scatter(
            primal_s.block(info.number_of_soft_slack_variables, info.offset_soft_slack), 1.0, res);
        return ret;
    }

    template <typename Base>
    Index NlpSoft<Base>::eval_objective_gradient(const Info &info, const Scalar objective_scale,
                                                 const VecRealView &primal_x,
                                                 const VecRealView &primal_s,
                                                 VecRealView &grad_x, VecRealView &grad_s)
    {
        VecRealView grad_s_base = grad_s.block(info.offset_soft_slack, 0);
        Index ret = nlp_->eval_objective_gradient(info.base, objective_scale, primal_x,
                                                  primal_s.block(info.offset_soft_slack, 0),
                                                  grad_x, grad_s_base);
        eval_slack_gradient(info, objective_scale, primal_s, grad_s);
        return ret;
    }

    template <typename Base>
    Index NlpSoft<Base>::eval_objective(const Info &info, const Scalar objective_scale,
                                        const VecRealView &primal_x, const VecRealView &primal_s,
                                        Scalar &res)
    {
        Index ret = nlp_->eval_objective(info.base, objective_scale, primal_x,
                                         primal_s.block(info.offset_soft_slack, 0), res);
        const VecRealView t =
            primal_s.block(info.number_of_soft_slack_variables, info.offset_soft_slack);
        res += objective_scale * sum((0.5 * Z_ * t + z_) * t);
        return ret;
    }

    template <typename Base>
    Index NlpSoft<Base>::get_bounds(const Info &info, VecRealView &lower_bounds,
                                    VecRealView &upper_bounds)
    {
        VecRealView lower_base = lower_bounds.block(info.offset_soft_slack, 0);
        VecRealView upper_base = upper_bounds.block(info.offset_soft_slack, 0);
        Index ret = nlp_->get_bounds(info.base, lower_base, upper_base);
        lower_bounds.block(info.number_of_soft_slack_variables, info.offset_soft_slack) = 0.;
        upper_bounds.block(info.number_of_soft_slack_variables, info.offset_soft_slack) =
            std::numeric_limits<Scalar>::infinity();
        return ret;
    }

    template <typename Base>
    Index NlpSoft<Base>::get_initial_primal(const Info &info, VecRealView &primal_x)
    {
        return nlp_->get_initial_primal(info.base, primal_x);
    }

    template <typename Base>
    void NlpSoft<Base>::get_primal_damping(const Info &info, VecRealView &damping)
    {
        VecRealView damping_base =
            damping.block(info.number_of_tangent_variables + info.offset_soft_slack, 0);
        nlp_->get_primal_damping(info.base, damping_base);
        // the slack Hessian is diagonal and constant
        damping.block(info.number_of_soft_slack_variables,
                      info.offset_slack + info.offset_soft_slack) = Z_;
    }

    template <typename Base>
    void NlpSoft<Base>::apply_jacobian_s_transpose(const Info &info,
                                                   const VecRealView &multipliers,
                                                   const Scalar alpha, const VecRealView &y,
                                                   VecRealView &out)
    {
        const Index n_t = info.number_of_soft_slack_variables;
        VecRealView out_base = out.block(info.offset_soft_slack, 0);
        nlp_->apply_jacobian_s_transpose(info.base, multipliers, alpha,
                                         y.block(info.offset_soft_slack, 0), out_base);
        VecRealView out_t = out.block(n_t, info.offset_soft_slack);
        out_t = alpha * y.block(n_t, info.offset_soft_slack);
        info.soft_slack_gather(multipliers, 1.0, out_t);
    }

    template <typename Base>
    void NlpSoft<Base>::apply_retraction(const Info &info, const VecRealView &primal_x,
                                         const VecRealView &delta_primal_x, const Scalar alpha,
                                         VecRealView &primal_x_next)
    {
        nlp_->apply_retraction(info.base, primal_x, delta_primal_x, alpha, primal_x_next);
    }
} // namespace fatrop

#endif // __fatrop_soft_nlp_soft_hxx__
