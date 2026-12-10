//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_ip_algorithm_ip_nlp_resto_hxx__
#define __fatrop_ip_algorithm_ip_nlp_resto_hxx__
#include "fatrop/common/options.hpp"
#include "fatrop/ip_algorithm/ip_nlp_resto.hpp"
#include "fatrop/nlp/dims.hpp"
#include <cmath>

namespace fatrop
{

    template <typename ProblemType>
    IpNlpResto<ProblemType>::IpNlpResto(const NlpSp &nlp)
        : nlp_orig_(nlp), problem_dims_(nlp->problem_dims()),
          x_reference_(nlp->nlp_dims().number_of_variables +
                       nlp->nlp_dims().number_of_ineq_constraints),
          dr_(x_reference_.m()), proximal_hessian_(x_reference_.m())
    {
        const NlpDims &orig_dims = nlp->nlp_dims();
        dims_.number_of_variables = orig_dims.number_of_variables;
        // The restoration phase reuses the original primal space (it only adds n and p slack
        // variables), so the tangent dimension is inherited unchanged.
        dims_.number_of_tangent_variables = orig_dims.number_of_tangent_variables;
        /* this is really the number of slack variables, here we add for the n and p variables */
        dims_.number_of_ineq_constraints =
            orig_dims.number_of_ineq_constraints + 2 * orig_dims.number_of_eq_constraints;
        dims_.number_of_eq_constraints = orig_dims.number_of_eq_constraints;

        // set default value for dr
        dr_ = 1.;
    }

    template <typename ProblemType> const NlpDims &IpNlpResto<ProblemType>::nlp_dims() const
    {
        return dims_;
    }

    template <typename ProblemType>
    const ProblemDims<RestoType<ProblemType>> &IpNlpResto<ProblemType>::problem_dims() const
    {
        return problem_dims_;
    }

    template <typename ProblemType>
    Index IpNlpResto<ProblemType>::eval_lag_hess(const RestoInfo &info,
                                                 const Scalar objective_scale,
                                                 const VecRealView &primal_x,
                                                 const VecRealView &primal_s,
                                                 const VecRealView &lam, RestoHessian &hess)
    {
        hess.Hx = 0.;
        hess.Hs = 0.;
        Index ret = nlp_orig_->eval_lag_hess(info, 0.0, primal_x, primal_s, lam, hess);
        add_proximal_hessian(info, hess);
        return ret;
    }

    template <typename ProblemType>
    Index IpNlpResto<ProblemType>::eval_constr_jac(const RestoInfo &info,
                                                   const VecRealView &primal_x,
                                                   const VecRealView &primal_s, RestoJacobian &jac)
    {
        return nlp_orig_->eval_constr_jac(info, primal_x, primal_s, jac);
    }

    template <typename ProblemType>
    Index IpNlpResto<ProblemType>::eval_derivatives(const RestoInfo &info,
                                                    const Scalar objective_scale,
                                                    const VecRealView &primal_x,
                                                    const VecRealView &primal_s,
                                                    const VecRealView &lam, VecRealView &grad_x,
                                                    VecRealView &grad_s, RestoJacobian &jac,
                                                    RestoHessian &hess)
    {
        // the original gradient lands in grad_x and the slack part of grad_s, both are
        // overwritten by the restoration gradient below
        VecRealView grad_ss = grad_s.block(info.number_of_slack_variables, 0);
        hess.Hx = 0.;
        hess.Hs = 0.;
        Index ret = nlp_orig_->eval_derivatives(info, 0.0, primal_x, primal_s, lam, grad_x, grad_ss,
                                                jac, hess);
        if (ret != 0)
            return ret;
        add_proximal_hessian(info, hess);
        return eval_objective_gradient(info, objective_scale, primal_x, primal_s, grad_x, grad_s);
    }

    template <typename ProblemType>
    Index IpNlpResto<ProblemType>::eval_constraint_violation(
        const RestoInfo &info, const VecRealView &primal_x, const VecRealView &primal_s,
        VecRealView &res)
    {
        Index ret = nlp_orig_->eval_constraint_violation(info, primal_x, primal_s, res);
        // now we add the +p and -n slack variables where applicable
        VecRealView p = primal_s.block(info.number_of_eq_constraints, info.offset_p);
        VecRealView n = primal_s.block(info.number_of_eq_constraints, info.offset_n);
        res = res + if_else(info.constraint_allows_dual_damping, p - n, VecRealScalar(res.m(), 0.));
        return ret;
    }

    template <typename ProblemType>
    Index IpNlpResto<ProblemType>::eval_objective_gradient(const RestoInfo &info,
                                                           const Scalar objective_scale,
                                                           const VecRealView &primal_x,
                                                           const VecRealView &primal_s,
                                                           VecRealView &grad_x, VecRealView &grad_s)
    {
        VecRealView dr_x = dr_.block(info.number_of_primal_variables, 0);
        VecRealView x_reference_x = x_reference_.block(info.number_of_primal_variables, 0);
        grad_x = zeta_ * dr_x * dr_x * (primal_x - x_reference_x);
        VecRealView dr_s = dr_.block(info.number_of_slack_variables, info.offset_slack);
        VecRealView x_reference_s =
            x_reference_.block(info.number_of_slack_variables, info.offset_slack);
        VecRealView grad_ss = grad_s.block(info.number_of_slack_variables, 0);
        VecRealView primal_s_s = primal_s.block(info.number_of_slack_variables, 0);
        grad_ss = zeta_ * dr_s * dr_s * (primal_s_s - x_reference_s);

        VecRealView gs_p = grad_s.block(info.number_of_eq_constraints, info.offset_p);
        VecRealView gs_n = grad_s.block(info.number_of_eq_constraints, info.offset_n);
        gs_p = if_else(info.constraint_allows_dual_damping, VecRealScalar(gs_p.m(), rho_),
                       VecRealScalar(gs_p.m(), 0.));
        gs_n = if_else(info.constraint_allows_dual_damping, VecRealScalar(gs_n.m(), rho_),
                       VecRealScalar(gs_n.m(), 0.));

        return 0.;
    }

    template <typename ProblemType>
    Index IpNlpResto<ProblemType>::eval_objective(const RestoInfo &info,
                                                  const Scalar objective_scale,
                                                  const VecRealView &primal_x,
                                                  const VecRealView &primal_s, Scalar &res)
    {
        res = 0.;
        VecRealView dr_x = dr_.block(info.number_of_primal_variables, 0);
        VecRealView x_reference_x = x_reference_.block(info.number_of_primal_variables, 0);
        res += 0.5 * zeta_ * sumsqr(dr_x * (primal_x - x_reference_x));
        VecRealView dr_s = dr_.block(info.number_of_slack_variables, info.offset_slack);
        VecRealView x_reference_s =
            x_reference_.block(info.number_of_slack_variables, info.offset_slack);
        VecRealView primal_s_s = primal_s.block(info.number_of_slack_variables, 0);
        res += 0.5 * zeta_ * sumsqr(dr_s * (primal_s_s - x_reference_s));
        VecRealView p = primal_s.block(info.number_of_eq_constraints, info.offset_p);
        VecRealView n = primal_s.block(info.number_of_eq_constraints, info.offset_n);
        res += rho_ *
               sum(if_else(info.constraint_allows_dual_damping, p + n, VecRealScalar(p.m(), 0.)));
        return 0;
    }

    template <typename ProblemType>
    Index IpNlpResto<ProblemType>::get_bounds(const RestoInfo &info, VecRealView &lower_bounds,
                                              VecRealView &upper_bounds)
    {
        // get the bounds for s
        VecRealView lower_bounds_s = lower_bounds.block(info.number_of_slack_variables, 0);
        VecRealView upper_bounds_s = upper_bounds.block(info.number_of_slack_variables, 0);
        nlp_orig_->get_bounds(info, lower_bounds_s, upper_bounds_s);
        // set the lower bounds for the constraints that allow dual damping to zero otherwise -infty
        lower_bounds.block(info.number_of_eq_constraints, info.offset_p) = if_else(
            info.constraint_allows_dual_damping, VecRealScalar(info.number_of_eq_constraints, 0.),
            VecRealScalar(info.number_of_eq_constraints, -std::numeric_limits<Scalar>::infinity()));
        lower_bounds.block(info.number_of_eq_constraints, info.offset_n) = if_else(
            info.constraint_allows_dual_damping, VecRealScalar(info.number_of_eq_constraints, 0.),
            VecRealScalar(info.number_of_eq_constraints, -std::numeric_limits<Scalar>::infinity()));
        // set the upper bounds to infty
        upper_bounds.block(info.number_of_eq_constraints, info.offset_p) =
            std::numeric_limits<Scalar>::infinity();
        upper_bounds.block(info.number_of_eq_constraints, info.offset_n) =
            std::numeric_limits<Scalar>::infinity();

        return 0;
    }

    template <typename ProblemType>
    Index IpNlpResto<ProblemType>::get_initial_primal(const RestoInfo &info, VecRealView &primal_x)
    {
        return nlp_orig_->get_initial_primal(info, primal_x);
    }

    template <typename ProblemType>
    void IpNlpResto<ProblemType>::add_proximal_hessian(const RestoInfo &info, RestoHessian &hess)
    {
        proximal_hessian_ = zeta_ * dr_ * dr_;
        hess.Hx = hess.Hx + proximal_hessian_.block(info.number_of_tangent_variables, 0);
        hess.Hs = hess.Hs +
                  proximal_hessian_.block(info.number_of_slack_variables, info.offset_slack);
    }

    template <typename ProblemType>
    void IpNlpResto<ProblemType>::set_xs_reference(const ProblemInfo<ProblemType> &info,
                                                   const VecRealView &x_reference,
                                                   const VecRealView &s_reference)
    {
        x_reference_.block(info.number_of_primal_variables, 0) = x_reference;
        x_reference_.block(info.number_of_slack_variables, info.offset_slack) = s_reference;
        dr_ = 1. / max(VecRealScalar(x_reference_.m(), 1.), abs(x_reference_));
    }

    template <typename ProblemType>
    void IpNlpResto<ProblemType>::apply_retraction(const RestoInfo &info,
                                                   const VecRealView &primal_x,
                                                   const VecRealView &delta_primal_x,
                                                   const Scalar alpha, VecRealView &primal_x_next)
    {
        // The restoration NLP reuses the original primal space, so we forward verbatim.
        nlp_orig_->apply_retraction(info, primal_x, delta_primal_x, alpha, primal_x_next);
    }

    template <typename ProblemType>
    void IpNlpResto<ProblemType>::register_options(OptionRegistry &registry)
    {
        /**
         * todo register options
         */
    }

} // namespace fatrop

#endif // __fatrop_ip_algorithm_ip_nlp_resto_hxx__
