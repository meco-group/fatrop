//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_ip_algorithm_ip_initializer_hxx__
#define __fatrop_ip_algorithm_ip_initializer_hxx__
#include "fatrop/common/options.hpp"
#include "fatrop/ip_algorithm/ip_algorithm.hpp"
#include "fatrop/ip_algorithm/ip_data.hpp"
#include "fatrop/ip_algorithm/ip_eq_mult_initializer.hpp"
#include "fatrop/nlp/nlp.hpp"
#include "fatrop/ip_algorithm/ip_initializer.hpp"
#include "fatrop/ip_algorithm/ip_timings.hpp"
namespace fatrop
{

    template <typename ProblemType>
    IpInitializer<ProblemType>::IpInitializer(const IpDataSp ipdata,
                                              const IpEqMultInitializerSp &eq_mult_initializer)
        : ipdata_(ipdata), eq_mult_initializer_(eq_mult_initializer),
          primal_buff_(ipdata->current_iterate().primal_x().m())
    {
    }

    template <typename ProblemType>
    IpSolverReturnFlag IpInitializer<ProblemType>::initialize()
    {
        ScopedTimer _t(ipdata_->timing_statistics().initialization, ipdata_->timing_statistics());
        // get primal initialization from the interface
        ipdata_->get_nlp()->get_initial_primal(ipdata_->current_iterate().info(), primal_buff_);
        ipdata_->current_iterate().set_primal_x(primal_buff_);
        const Index m = ipdata_->current_iterate().primal_s().m();
        const std::vector<bool> &lower_bounded = ipdata_->current_iterate().lower_bounded();
        const std::vector<bool> &upper_bounded = ipdata_->current_iterate().upper_bounded();
        // set z to 1. if bounded and 0. otherwise
        IpSolverReturnFlag status = initialize_slacks();
        if (status != IpSolverReturnFlag::Success)
            return status;
        ipdata_->current_iterate().set_dual_bounds_l(
            if_else(lower_bounded, VecRealScalar(m, 1.0), VecRealScalar(m, 0.0)));
        ipdata_->current_iterate().set_dual_bounds_u(
            if_else(upper_bounded, VecRealScalar(m, 1.0), VecRealScalar(m, 0.0)));
        return eq_mult_initializer_->initialize_eq_mult();
    }
    template <typename ProblemType>
    IpSolverReturnFlag IpInitializer<ProblemType>::initialize_slacks()
    {
        // set slack variables to zero
        ipdata_->current_iterate().set_primal_s(
            VecRealScalar(ipdata_->current_iterate().primal_s().m(), 0.0));
        // fatrop_assert_msg(ipdata_->current_iterate().primal_s().is_zero(),
        //                   "Slack variables must be zero at initialization");
        IpSolverReturnFlag status = ipdata_->current_iterate().eval_constr_viol();
        if (status != IpSolverReturnFlag::Success)
            return status;
        const VecRealView viol_s = ipdata_->current_iterate().constr_viol_ineq();
        const VecRealView lower_bounds = ipdata_->current_iterate().lower_bounds();
        const VecRealView upper_bounds = ipdata_->current_iterate().upper_bounds();
        const std::vector<bool> &lower_bounded = ipdata_->current_iterate().lower_bounded();
        const std::vector<bool> &upper_bounded = ipdata_->current_iterate().upper_bounded();
        auto double_bounded = [&](Index i) { return lower_bounded[i] && upper_bounded[i]; };
        auto single_bounded = [&](Index i) { return lower_bounded[i] ^ upper_bounded[i]; };
        Index number_of_slacks = lower_bounds.m();
        auto pl = min(bound_push * max(VecRealScalar(number_of_slacks, 1.0), abs(lower_bounds)),
                      bound_frac * (upper_bounds - lower_bounds));
        auto pr = min(bound_push * max(VecRealScalar(number_of_slacks, 1.0), abs(upper_bounds)),
                      bound_frac * (upper_bounds - lower_bounds));
        // set the s part of the slacks to viol_s
        auto res_unprojected = concat(viol_s, VecRealScalar(number_of_slacks - viol_s.m(), 0.0));
        //   project the slacks
        auto res_double_bounded = min(max(res_unprojected, lower_bounds + pl), upper_bounds - pr);
        auto res_single_lower_bounded = max(
            res_unprojected, lower_bounds + bound_push * max(VecRealScalar(number_of_slacks, 1.0),
                                                             abs(lower_bounds)));
        auto res_single_upper_bounded = min(
            res_unprojected, upper_bounds - bound_push * max(VecRealScalar(number_of_slacks, 1.0),
                                                             abs(upper_bounds)));
        auto res =
            if_else(double_bounded, res_double_bounded,
                    if_else(lower_bounded, res_single_lower_bounded, res_single_upper_bounded));
        ipdata_->current_iterate().set_primal_s(res);
        return IpSolverReturnFlag::Success;
    }

    template <typename ProblemType> void IpInitializer<ProblemType>::reset()
    {
        // Empty implementation
    }
    template <typename ProblemType>
    void IpInitializer<ProblemType>::register_options(OptionRegistry &registry)
    {
        registry.register_option("bound_push", &IpInitializer::set_bound_push, this);
        registry.register_option("bound_frac", &IpInitializer::set_bound_frac, this);
    }

} // namespace fatrop

#endif // __fatrop_ip_algorithm_ip_initializer_hxx__
