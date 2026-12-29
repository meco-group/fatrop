//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_ip_algorithm_ip_iterate_hxx__
#define __fatrop_ip_algorithm_ip_iterate_hxx__

#include "fatrop/common/options.hpp"
#include "fatrop/ip_algorithm/ip_algorithm.hpp"
#include "fatrop/ip_algorithm/ip_data.hpp"
#include "fatrop/ip_algorithm/ip_iterate.hpp"
#include "fatrop/ip_algorithm/ip_timings.hpp"
#include "fatrop/ip_algorithm/slack_jacobian.hpp"
#include "fatrop/resto/slack_jacobian.hpp"
#include <algorithm>
#include <cmath>
namespace fatrop
{
    template <typename ProblemType> void IpIterate<ProblemType>::reset()
    {
        // reset evaluated quantities
        reset_evaluated_quantities();

        // reset info' s
        step_info_ = StepInfo();
        search_dir_info_ = SearchDirInfo();
    }

    template <typename ProblemType> void IpIterate<ProblemType>::reset_evaluated_quantities()
    {
        obj_value_evaluated_ = false;
        obj_gradient_evaluated_ = false;
        constr_viol_evaluated_ = false;
        dual_infeasibility_x_evaluated_ = false;
        dual_infeasibility_s_evaluated_ = false;
        jacobian_evaluated_ = false;
        hessian_evaluated_ = false;
        barrier_value_evaluated_ = false;
        barrier_gradient_evaluated_ = false;
        delta_lower_evaluated_ = false;
        delta_upper_evaluated_ = false;
        linear_decrease_objective_evaluated_ = false;
        linear_decrease_barrier_evaluated_ = false;
        complementarity_l_evaluated_ = false;
        complementarity_u_evaluated_ = false;
        dual_l1_norms_evaluated_ = false;
    }

    template <typename ProblemType> IpSolverReturnFlag IpIterate<ProblemType>::eval_obj_value()
    {
        if (!obj_value_evaluated_)
        {
            ScopedTimer _t(timings_->compute_obj_value, *timings_);
            Index status =
                nlp_->eval_objective(info(), objective_scale, primal_x_, primal_s_, obj_value_);
            if (status != 0)
                return IpSolverReturnFlag::EvaluationError;
            obj_value_evaluated_ = true;
        }
        return IpSolverReturnFlag::Success;
    }
    template <typename ProblemType> Scalar IpIterate<ProblemType>::obj_value()
    {
        IpSolverReturnFlag status = eval_obj_value();
        fatrop_assert_msg(status == IpSolverReturnFlag::Success,
                          "Error in evaluating the objective function.");
        return obj_value_;
    }

    template <typename ProblemType> Scalar IpIterate<ProblemType>::barrier_value()
    {
        if (!barrier_value_evaluated_)
        {
            ScopedTimer _t(timings_->compute_barrier_value, *timings_);
            barrier_value_ = sum(if_else((*lower_bounded_), -1. * log(delta_lower()),
                                         VecRealScalar(primal_s_.m(), 0.)) +
                                 if_else((*upper_bounded_), -1. * log(delta_upper()),
                                         VecRealScalar(primal_s_.m(), 0.)) +
                                 if_else((*single_lower_bounded_), kappa_d_*mu()*delta_lower(),
                                         VecRealScalar(primal_s_.m(), 0.)) +
                                 if_else((*single_upper_bounded_), kappa_d_*mu()*delta_upper(),
                                         VecRealScalar(primal_s_.m(), 0.)));
            barrier_value_ *= mu();
        }
        return barrier_value_;
    }
    template <typename ProblemType> IpSolverReturnFlag IpIterate<ProblemType>::eval_obj_gradient()
    {
        if (!obj_gradient_evaluated_)
        {
            ScopedTimer _t(timings_->compute_obj_gradient, *timings_);
            Index status = nlp_->eval_objective_gradient(
                info(), objective_scale, primal_x_, primal_s_, obj_gradient_x_, obj_gradient_s_);
            if (status != 0)
                return IpSolverReturnFlag::EvaluationError;
            obj_gradient_evaluated_ = true;
        }
        return IpSolverReturnFlag::Success;
    }
    template <typename ProblemType> const VecRealView &IpIterate<ProblemType>::obj_gradient_x()
    {
        IpSolverReturnFlag status = eval_obj_gradient();
        fatrop_assert_msg(status == IpSolverReturnFlag::Success,
                          "Error in evaluating the gradient of the objective function.");
        return obj_gradient_x_;
    }
    template <typename ProblemType> const VecRealView &IpIterate<ProblemType>::obj_gradient_s()
    {
        IpSolverReturnFlag status = eval_obj_gradient();
        fatrop_assert_msg(status == IpSolverReturnFlag::Success,
                          "Error in evaluating the gradient of the objective function.");
        return obj_gradient_s_;
    }
    template <typename ProblemType> IpSolverReturnFlag IpIterate<ProblemType>::eval_constr_viol()
    {
        if (!constr_viol_evaluated_)
        {
            ScopedTimer _t(timings_->compute_constr_viol, *timings_);
            Index status =
                nlp_->eval_constraint_violation(info(), primal_x_, primal_s_, constr_viol_);
            if (status != 0)
                return IpSolverReturnFlag::EvaluationError;
            constr_viol_inf_ = norm_inf(constr_viol_);
            constr_viol_evaluated_ = true;
        }
        return IpSolverReturnFlag::Success;
    }
    template <typename ProblemType> const VecRealView &IpIterate<ProblemType>::constr_viol()
    {
        IpSolverReturnFlag status = eval_constr_viol();
        fatrop_assert_msg(status == IpSolverReturnFlag::Success,
                          "Error in evaluating the constraint violation.");
        return constr_viol_;
    }

    template <typename ProblemType> Scalar IpIterate<ProblemType>::constr_viol_inf()
    {
        constr_viol();
        return constr_viol_inf_;
    }
    template <typename ProblemType> const VecRealView IpIterate<ProblemType>::constr_viol_ineq()
    {
        return info_->g_eq_slack(constr_viol());
    }
    template <typename ProblemType>
    const VecRealView &IpIterate<ProblemType>::dual_infeasibility_x()
    {
        if (!dual_infeasibility_x_evaluated_)
        {
            ScopedTimer _t(timings_->compute_dual_infeasibility_x, *timings_);
            dual_infeasibility_x_.block(dual_infeasibility_x_.m(), 0) = obj_gradient_x();
            jacobian().transpose_apply_on_right(info(), dual_eq_, 1.0, dual_infeasibility_x_,
                                                dual_infeasibility_x_);
            dual_infeasibility_x_inf_ = norm_inf(dual_infeasibility_x_);
            dual_infeasibility_x_evaluated_ = true;
        }
        return dual_infeasibility_x_;
    }

    template <typename ProblemType> Scalar IpIterate<ProblemType>::dual_infeasibility_x_inf()
    {
        dual_infeasibility_x();
        return dual_infeasibility_x_inf_;
    }

    template <typename ProblemType>
    const VecRealView &IpIterate<ProblemType>::dual_infeasibility_s()
    {
        // note that the setters of dual bounds make sure that duals where no bound is present are
        // zero
        if (!dual_infeasibility_s_evaluated_)
        {
            ScopedTimer _t(timings_->compute_dual_infeasibility_s, *timings_);
            dual_infeasibility_s_ = obj_gradient_s() + dual_bounds_u_ - dual_bounds_l_;
            slack_jacobian_transpose_apply_on_right(info(), dual_eq_, 1.0, dual_infeasibility_s_,
                                                    dual_infeasibility_s_);
            dual_infeasibility_s_inf_ = norm_inf(dual_infeasibility_s_);
            dual_infeasibility_s_evaluated_ = true;
        }
        return dual_infeasibility_s_;
    }

    template <typename ProblemType> Scalar IpIterate<ProblemType>::dual_infeasibility_s_inf()
    {
        dual_infeasibility_s();
        return dual_infeasibility_s_inf_;
    }

    template <typename ProblemType> void IpIterate<ProblemType>::update_dual_l1_norms()
    {
        if (!dual_l1_norms_evaluated_)
        {
            dual_bounds_l1_ = norm_l1(dual_bounds_l_) + norm_l1(dual_bounds_u_);
            dual_eq_l1_ = norm_l1(dual_eq_);
            dual_l1_norms_evaluated_ = true;
        }
    }

    template <typename ProblemType> const VecRealView &IpIterate<ProblemType>::barrier_gradient()
    {
        if (!barrier_gradient_evaluated_)
        {
            ScopedTimer _t(timings_->compute_barrier_gradient, *timings_);
            const Index m = primal_s_.m();
            barrier_gradient_ =
                if_else((*lower_bounded_), -mu() / delta_lower(), VecRealScalar(m, 0.)) +
                if_else((*upper_bounded_), +mu() / delta_upper(), VecRealScalar(m, 0.)) +
                if_else((*single_lower_bounded_), VecRealScalar(m, mu() * kappa_d_),
                        VecRealScalar(m, 0.)) +
                if_else((*single_upper_bounded_), VecRealScalar(m, -mu() * kappa_d_),
                        VecRealScalar(m, 0.));
            barrier_gradient_evaluated_ = true;
        }
        return barrier_gradient_;
    }
    template <typename ProblemType> const VecRealView &IpIterate<ProblemType>::delta_lower()
    {
        if (!delta_lower_evaluated_)
        {
            ScopedTimer _t(timings_->compute_delta_lower, *timings_);
            delta_lower_ = if_else((*lower_bounded_), primal_s() - (*lower_bounds_),
                                   VecRealScalar((*lower_bounds_).m(), 1.));
            delta_lower_evaluated_ = true;
        }
        return delta_lower_;
    }
    template <typename ProblemType> const VecRealView &IpIterate<ProblemType>::delta_upper()
    {
        if (!delta_upper_evaluated_)
        {
            ScopedTimer _t(timings_->compute_delta_upper, *timings_);
            delta_upper_ = if_else((*upper_bounded_), (*upper_bounds_) - primal_s(),
                                   VecRealScalar((*upper_bounds_).m(), 1.));
            delta_upper_evaluated_ = true;
        }
        return delta_upper_;
    }

    template <typename ProblemType>
    const VecRealView &IpIterate<ProblemType>::relaxed_complementarity_l(const Scalar mu_in)
    {
        ScopedTimer _t(timings_->compute_relaxed_compl_l, *timings_);
        relaxed_complementarity_l_ = if_else(lower_bounded(), complementarity_l() - mu_in,
                                             VecRealScalar(dual_bounds_l_.m(), 0.));
        return relaxed_complementarity_l_;
    }

    template <typename ProblemType>
    const VecRealView &IpIterate<ProblemType>::relaxed_complementarity_u(const Scalar mu_in)
    {
        ScopedTimer _t(timings_->compute_relaxed_compl_u, *timings_);
        relaxed_complementarity_u_ = if_else(upper_bounded(), complementarity_u() - mu_in,
                                             VecRealScalar(dual_bounds_l_.m(), 0.));
        return relaxed_complementarity_u_;
    }

    template <typename ProblemType>
    const VecRealView &IpIterate<ProblemType>::relaxed_complementarity_l()
    {
        return relaxed_complementarity_l(mu());
    }

    template <typename ProblemType>
    const VecRealView &IpIterate<ProblemType>::relaxed_complementarity_u()
    {
        return relaxed_complementarity_u(mu());
    }

    template <typename ProblemType> const VecRealView &IpIterate<ProblemType>::complementarity_l()
    {
        if (!complementarity_l_evaluated_)
        {
            ScopedTimer _t(timings_->compute_complementarity_l, *timings_);
            complementarity_l_ = if_else(lower_bounded(), dual_bounds_l_ * delta_lower(),
                                         VecRealScalar(dual_bounds_l_.m(), 0.));
            complementarity_l_evaluated_ = true;
        }
        return complementarity_l_;
    }

    template <typename ProblemType> const VecRealView &IpIterate<ProblemType>::complementarity_u()
    {
        if (!complementarity_u_evaluated_)
        {
            ScopedTimer _t(timings_->compute_complementarity_u, *timings_);
            complementarity_u_ = if_else(upper_bounded(), dual_bounds_u_ * delta_upper(),
                                         VecRealScalar(dual_bounds_u_.m(), 0.));
            complementarity_u_evaluated_ = true;
        }
        return complementarity_u_;
    }

    template <typename ProblemType> void IpIterate<ProblemType>::set_mu(Scalar value)
    {
        barrier_value_evaluated_ = false;
        barrier_gradient_evaluated_ = false;
        linear_decrease_barrier_evaluated_ = false;
        dual_infeasibility_s_evaluated_ = false;
        mu_ = value;
    };

    template <typename ProblemType> Scalar IpIterate<ProblemType>::linear_decrease_objective()
    {
        if (!linear_decrease_objective_evaluated_)
        {
            ScopedTimer _t(timings_->compute_linear_decrease_obj, *timings_);
            linear_decrease_objective_ =
                dot(obj_gradient_x(), delta_primal_x()) + dot(obj_gradient_s(), delta_primal_s());
            linear_decrease_objective_evaluated_ = true;
        }
        return linear_decrease_objective_;
    }
    template <typename ProblemType> Scalar IpIterate<ProblemType>::linear_decrease_barrier()
    {
        if (!linear_decrease_barrier_evaluated_)
        {
            ScopedTimer _t(timings_->compute_linear_decrease_bar, *timings_);
            linear_decrease_barrier_ = dot(barrier_gradient(), delta_primal_s());
            linear_decrease_barrier_evaluated_ = true;
        }
        return linear_decrease_barrier_;
    }

    template <typename ProblemType> Scalar IpIterate<ProblemType>::e_mu(Scalar mu)
    {
        ScopedTimer _t(timings_->compute_e_mu, *timings_);
        update_dual_l1_norms();
        Scalar zl1 = dual_bounds_l1_;
        Index number_of_eq_constraints = nlp()->nlp_dims().number_of_eq_constraints;
        Index number_of_dual_vars = (*number_of_bounds_) + number_of_eq_constraints;
        Scalar lam_mean = (zl1 + dual_eq_l1_) / (number_of_dual_vars);
        Scalar z_mean = zl1 / (*number_of_bounds_);
        Scalar constraint_violation = constr_viol_inf();
        Scalar dual_infeasibility_x_linf = dual_infeasibility_x_inf();
        Scalar dual_infeasibility_s_linf = dual_infeasibility_s_inf();
        Scalar dual_infeasibility_linf =
            std::max(dual_infeasibility_x_linf, dual_infeasibility_s_linf);
        Scalar complementarity_l_linf = norm_inf(relaxed_complementarity_l(mu));
        Scalar complementarity_u_linf = norm_inf(relaxed_complementarity_u(mu));
        Scalar complementarity_linf = std::max(complementarity_l_linf, complementarity_u_linf);
        Scalar res = 0.;
        Scalar sd = 0.;
        Scalar sc = 0.;
        if (lam_mean > smax_)
        {
            sd = lam_mean / smax_;
            dual_infeasibility_linf = dual_infeasibility_linf / sd;
        }
        if (z_mean > smax_)
        {
            sc = z_mean / smax_;
            complementarity_linf = complementarity_linf / sc;
        }
        res = std::max({constraint_violation, dual_infeasibility_linf, complementarity_linf});
        return res;
    }

    template <typename ProblemType>
    Scalar IpIterate<ProblemType>::maximum_step_size_primal(const Scalar tau)
    {
        return maximum_step_size_primal(tau, delta_primal_s_);
    }

    template <typename ProblemType>
    Scalar IpIterate<ProblemType>::maximum_step_size_primal(const Scalar tau,
                                                            const VecRealView &delta_s)
    {
        ScopedTimer _t(timings_->compute_max_step_primal, *timings_);
        Scalar alpha_max_pr = 1.;
        delta_lower();
        delta_upper();
        for (Index i = 0; i < primal_s_.m(); i++)
        {
            Scalar delta_si = delta_s(i);
            if ((*lower_bounded_)[i])
            {
                if (delta_si < 0)
                    alpha_max_pr = std::min(alpha_max_pr, -tau * delta_lower_(i) / delta_si);
            }
            if ((*upper_bounded_)[i])
            {
                if (delta_si > 0)
                    alpha_max_pr = std::min(alpha_max_pr, tau * delta_upper_(i) / delta_si);
            }
        }
        return alpha_max_pr;
    }

    template <typename ProblemType>
    Scalar IpIterate<ProblemType>::maximum_step_size_dual(const Scalar tau)
    {
        return maximum_step_size_dual(tau, delta_dual_bounds_l_, delta_dual_bounds_u_);
    }

    template <typename ProblemType>
    Scalar IpIterate<ProblemType>::maximum_step_size_dual(const Scalar tau,
                                                          const VecRealView &delta_dual_bounds_l,
                                                          const VecRealView &delta_dual_bounds_u)
    {
        ScopedTimer _t(timings_->compute_max_step_dual, *timings_);
        Scalar alpha_max_du = 1.;
        for (Index i = 0; i < primal_s_.m(); i++)
        {
            if ((*lower_bounded_)[i])
            {
                Scalar delta_zi = delta_dual_bounds_l(i);
                if (delta_zi < 0)
                    alpha_max_du = std::min(alpha_max_du, -tau * dual_bounds_l_(i) / delta_zi);
            }
            if ((*upper_bounded_)[i])
            {
                Scalar delta_zi = delta_dual_bounds_u(i);
                if (delta_zi < 0)
                    alpha_max_du = std::min(alpha_max_du, -tau * dual_bounds_u_(i) / delta_zi);
            }
        }
        return alpha_max_du;
    }

    template <typename ProblemType>
    std::pair<Scalar, Scalar> IpIterate<ProblemType>::maximum_step_size(const Scalar tau)
    {
        return {maximum_step_size_primal(tau), maximum_step_size_dual(tau)};
    }
    template <typename ProblemType>
    IpIterate<ProblemType>::IpIterate(IpDataType &data)
        : nlp_(data.get_nlp()), info_(&(data.info())), primal_x_(nlp_->nlp_dims().number_of_variables),
          primal_s_(nlp_->nlp_dims().number_of_ineq_constraints),
          dual_eq_(nlp_->nlp_dims().number_of_eq_constraints),
          dual_bounds_l_(nlp_->nlp_dims().number_of_ineq_constraints),
          dual_bounds_u_(nlp_->nlp_dims().number_of_ineq_constraints),
          delta_primal_x_(nlp_->nlp_dims().number_of_tangent_variables),
          delta_primal_s_(nlp_->nlp_dims().number_of_ineq_constraints),
          delta_dual_eq_(nlp_->nlp_dims().number_of_eq_constraints),
          delta_dual_bounds_l_(nlp_->nlp_dims().number_of_ineq_constraints),
          delta_dual_bounds_u_(nlp_->nlp_dims().number_of_ineq_constraints),
          obj_gradient_x_(nlp_->nlp_dims().number_of_tangent_variables),
          obj_gradient_s_(nlp_->nlp_dims().number_of_ineq_constraints),
          constr_viol_(nlp_->nlp_dims().number_of_eq_constraints),
          dual_infeasibility_x_(nlp_->nlp_dims().number_of_tangent_variables),
          dual_infeasibility_s_(nlp_->nlp_dims().number_of_ineq_constraints),
          barrier_gradient_(nlp_->nlp_dims().number_of_ineq_constraints),
          delta_lower_(nlp_->nlp_dims().number_of_ineq_constraints),
          delta_upper_(nlp_->nlp_dims().number_of_ineq_constraints), jacobian_(nullptr),
          complementarity_l_(nlp_->nlp_dims().number_of_ineq_constraints),
          complementarity_u_(nlp_->nlp_dims().number_of_ineq_constraints),
          relaxed_complementarity_l_(nlp_->nlp_dims().number_of_ineq_constraints),
          relaxed_complementarity_u_(nlp_->nlp_dims().number_of_ineq_constraints),
          hessian_(nullptr), lower_bounds_(&data.lower_bounds_), upper_bounds_(&data.upper_bounds_),
          lower_bounded_(&data.lower_bounded_), upper_bounded_(&data.upper_bounded_),
          single_lower_bounded_(&data.single_lower_bounded_),
          single_upper_bounded_(&data.single_upper_bounded_),
          Dx_(nlp_->nlp_dims().number_of_tangent_variables +
              nlp_->nlp_dims().number_of_ineq_constraints),
          De_(nlp_->nlp_dims().number_of_eq_constraints), number_of_bounds_(&data.number_of_bounds_)
    {
        timings_ = &data.timing_statistics();
        reset();
    }
    template <typename ProblemType> IpSolverReturnFlag IpIterate<ProblemType>::eval_hessian()
    {
        fatrop_assert_msg(hessian_ != nullptr, "Hessian not set.");
        if (!hessian_evaluated_)
        {
            ScopedTimer _t(timings_->compute_hessian, *timings_);
            Index status = nlp_->eval_lag_hess(info(), objective_scale, primal_x_, primal_s_,
                                               dual_eq_, *hessian_);
            if (status != 0)
                return IpSolverReturnFlag::EvaluationError;
            hessian_evaluated_ = true;
        }
        return IpSolverReturnFlag::Success;
    }
    template <typename ProblemType> Hessian<ProblemType> &IpIterate<ProblemType>::hessian()
    {
        IpSolverReturnFlag status = eval_hessian();
        fatrop_assert_msg(status == IpSolverReturnFlag::Success,
                          "Error in evaluating the Hessian of the Lagrangian.");
        return *hessian_;
    }
    template <typename ProblemType> Hessian<ProblemType> &IpIterate<ProblemType>::zero_hessian()
    {
        (*hessian_).set_zero();
        hessian_evaluated_ = false;
        return *hessian_;
    }
    template <typename ProblemType> IpSolverReturnFlag IpIterate<ProblemType>::eval_jacobian()
    {
        fatrop_assert_msg(jacobian_ != nullptr, "Jacobian not set.");
        if (!jacobian_evaluated_)
        {
            ScopedTimer _t(timings_->compute_jacobian, *timings_);
            Index status = nlp_->eval_constr_jac(info(), primal_x_, primal_s_, *jacobian_);
            if (status != 0)
                return IpSolverReturnFlag::EvaluationError;
            jacobian_evaluated_ = true;
        }
        return IpSolverReturnFlag::Success;
    }
    template <typename ProblemType> Jacobian<ProblemType> &IpIterate<ProblemType>::jacobian()
    {
        IpSolverReturnFlag status = eval_jacobian();
        fatrop_assert_msg(status == IpSolverReturnFlag::Success,
                          "Error in evaluating the Jacobian of the constraints.");
        return *jacobian_;
    }
    template <typename ProblemType> IpSolverReturnFlag IpIterate<ProblemType>::eval_derivatives()
    {
        fatrop_assert_msg(jacobian_ != nullptr && hessian_ != nullptr,
                          "Jacobian or Hessian not set.");
        if (obj_gradient_evaluated_ || jacobian_evaluated_ || hessian_evaluated_)
            return IpSolverReturnFlag::Success;
        Index status =
            nlp_->eval_derivatives(info(), objective_scale, primal_x_, primal_s_, dual_eq_,
                                   obj_gradient_x_, obj_gradient_s_, *jacobian_, *hessian_);
        if (status != 0)
            return IpSolverReturnFlag::EvaluationError;
        obj_gradient_evaluated_ = true;
        jacobian_evaluated_ = true;
        hessian_evaluated_ = true;
        return IpSolverReturnFlag::Success;
    }
    template <typename ProblemType>
    void IpIterate<ProblemType>::register_options(OptionRegistry &registry)
    {
        registry.register_option("kappa_d", &IpIterate::set_kappa_d, this);
        registry.register_option("smax", &IpIterate::set_smax, this);
        registry.register_option("kappa_sigma", &IpIterate::set_kappa_sigma, this);
    }

} // namespace fatrop

#endif // __fatrop_algorithm_ip_iterate_hxx__
