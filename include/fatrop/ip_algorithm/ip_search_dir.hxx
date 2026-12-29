#include "ip_search_dir.hpp"

#include "fatrop/common/options.hpp"
#include "fatrop/ip_algorithm/ip_algorithm.hpp"
#include "fatrop/ip_algorithm/ip_data.hpp"
#include "fatrop/ip_algorithm/ip_iterate.hpp"
#include <cmath>

namespace fatrop
{
    template <typename LinearSolverType, typename ProblemType>
    IpSearchDirImpl<LinearSolverType, ProblemType>::IpSearchDirImpl(
        const IpDataSp &ipdata, const LinearSolverSp &linear_solver)
        : ipdata_(ipdata), linear_solver_(linear_solver),
          rhs_x_(ipdata->current_iterate().nlp()->nlp_dims().number_of_tangent_variables),
          rhs_s_(ipdata->current_iterate().nlp()->nlp_dims().number_of_ineq_constraints),
          rhs_g_(ipdata->current_iterate().nlp()->nlp_dims().number_of_eq_constraints),
          rhs_cl_(ipdata->current_iterate().nlp()->nlp_dims().number_of_ineq_constraints),
          rhs_cu_(ipdata->current_iterate().nlp()->nlp_dims().number_of_ineq_constraints)
    {
    }
    template <typename LinearSolverType, typename ProblemType>
    void IpSearchDirImpl<LinearSolverType, ProblemType>::reset()
    {
        delta_w_last_ = 0.;
    }
    template <typename LinearSolverType, typename ProblemType>
    IpSolverReturnFlag IpSearchDirImpl<LinearSolverType, ProblemType>::compute_search_dir()
    {
        IpIterateType &curr_it = ipdata_->current_iterate();
        Scalar mu = curr_it.mu();
        IpSolverReturnFlag status = curr_it.eval_hessian();
        if (status != IpSolverReturnFlag::Success)
            return status;
        rhs_x_.block(rhs_x_.m(), 0) = curr_it.dual_infeasibility_x();
        rhs_s_.block(rhs_s_.m(), 0) = curr_it.dual_infeasibility_s();
        rhs_g_.block(rhs_g_.m(), 0) = curr_it.constr_viol();
        rhs_cl_.block(rhs_cl_.m(), 0) = curr_it.relaxed_complementarity_l();
        rhs_cu_.block(rhs_cu_.m(), 0) = curr_it.relaxed_complementarity_u();

        curr_it.set_Dx(VecRealScalar(curr_it.Dx().m(), 0.));
        curr_it.set_De(VecRealScalar(curr_it.De().m(), 0.));
        curr_it.set_De_is_zero(true);

        Scalar delta_w = 0.;
        Scalar delta_c = 0.;

        bool solved = false;
        bool first_try_delta_w = true;
        LinsolReturnFlag ret;
        while (!solved)
        {
            bool update_delta_w = false;
            bool update_delta_c = false;
            curr_it.set_Dx(VecRealScalar(curr_it.Dx().m(), delta_w));
            curr_it.set_De(VecRealScalar(curr_it.De().m(), delta_c));
            curr_it.set_De_is_zero(delta_c == 0.);

            typename LinearSolverType::LinearSystemType ls(
                curr_it.info(), curr_it.jacobian(), curr_it.hessian(), curr_it.Dx(),
                curr_it.De_is_zero(), curr_it.De(), curr_it.delta_lower(), curr_it.delta_upper(),
                curr_it.dual_bounds_l(), curr_it.dual_bounds_u(), rhs_x_, rhs_s_, rhs_g_, rhs_cl_,
                rhs_cu_);
            // solve the linear system
            ipdata_->timing_statistics().compute_search_dir.start();
            ret = linear_solver_->solve_in_place(ls);
            ipdata_->timing_statistics().compute_search_dir.pause();
            switch (ret)
            {
            case (LinsolReturnFlag::SUCCESS):
                solved = true;
                break;
            case (LinsolReturnFlag::ITREF_MAX_ITER):
                solved = true;
                break;
            case (LinsolReturnFlag::ITREF_INCREASE):
                solved = true;
                break;
            case (LinsolReturnFlag::INDEFINITE):
                update_delta_w = true;
                solved = false;
                break;
            case (LinsolReturnFlag::NOFULL_RANK):
                PRINT_DIAGNOSTIC << "Constraint Jacobian is not full rank, "
                                    "adding dual inertia correction." << std::endl;
                update_delta_c = true;
                solved = false;
                break;
            case (LinsolReturnFlag::UNKNOWN):
                PRINT_DIAGNOSTIC << "Unexpected return flag from linear solver" << std::endl;
                return IpSolverReturnFlag::ErrorInStepComputation;
            case (LinsolReturnFlag::NAN_SOLUTION):
                PRINT_DIAGNOSTIC << "Linear solver returned NaN solution" << std::endl;
                return IpSolverReturnFlag::ErrorInStepComputation;
            }

            if (update_delta_w)
            {
                if (first_try_delta_w)
                {
                    delta_w = (delta_w_last_ == 0.)
                                  ? delta_w0_
                                  : std::max(delta_w_last_ * kappa_wmin_, delta_wmin_);
                    first_try_delta_w = false;
                }
                else
                {
                    delta_w =
                        (delta_w_last_ == 0.) ? kappa_wplusem_ * delta_w : kappa_wplus_ * delta_w;
                }
                // Written so that a NaN delta_w gives up as well.
                if (!(delta_w <= delta_w_max_))
                {
                    PRINT_ITERATIONS << "The reduced hessian is still indefinite at the maximum "
                                        "primal regularization (delta_w_max = "
                                     << delta_w_max_
                                     << "). Giving up on the step computation; a non-finite "
                                        "hessian or jacobian is the usual cause." << std::endl;
                    return IpSolverReturnFlag::ErrorInStepComputation;
                }
            }
            if (update_delta_c)
            {
                const Scalar delta_c_new = delta_c_stripe_ * std::pow(mu, kappa_c_);
                // A function of mu alone, so a second rank deficiency at the same mu recomputes
                // the same value: there is nothing to escalate, and repeating it would spin here
                // forever. Likewise for an underflow to zero, which regularizes nothing.
                if (!(delta_c_new > delta_c))
                {
                    PRINT_ITERATIONS << "The constraint jacobian is still rank deficient at the "
                                        "dual regularization mu^kappa_c gives (delta_c = "
                                     << delta_c_new
                                     << "). Giving up on the step computation." << std::endl;
                    return IpSolverReturnFlag::ErrorInStepComputation;
                }
                delta_c = delta_c_new;
            }
        }
        if (delta_w > 0)
            delta_w_last_ = delta_w;

        curr_it.set_delta_primal_x(rhs_x_);
        curr_it.set_delta_primal_s(rhs_s_);
        curr_it.set_delta_dual_eq(rhs_g_);
        curr_it.set_delta_dual_bounds_l(rhs_cl_);
        curr_it.set_delta_dual_bounds_u(rhs_cu_);
        curr_it.search_dir_info().inertia_correction_primal = delta_w;
        curr_it.search_dir_info().inertia_correction_dual = delta_c;
        return IpSolverReturnFlag::Success;
    }

    template <typename LinearSolverType, typename ProblemType>
    void IpSearchDirImpl<LinearSolverType, ProblemType>::register_options(OptionRegistry &registry)
    {
        registry.register_option("delta_w0", &IpSearchDirImpl::set_delta_w0, this);
        registry.register_option("delta_wmin", &IpSearchDirImpl::set_delta_wmin, this);
        registry.register_option("kappa_wmin", &IpSearchDirImpl::set_kappa_wmin, this);
        registry.register_option("kappa_wplus", &IpSearchDirImpl::set_kappa_wplus, this);
        registry.register_option("kappa_wplusem", &IpSearchDirImpl::set_kappa_wplusem, this);
        registry.register_option("delta_w_max", &IpSearchDirImpl::set_delta_w_max, this);
        registry.register_option("kappa_c", &IpSearchDirImpl::set_kappa_c, this);
        registry.register_option("delta_c_stripe", &IpSearchDirImpl::set_delta_c_stripe, this);
    }
} // namespace fatrop
