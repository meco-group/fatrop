//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//
#ifndef __fatrop_ip_algorithm_pd_system_resto_hxx__
#define __fatrop_ip_algorithm_pd_system_resto_hxx__
#include "fatrop/ip_algorithm/pd_system_resto.hpp"
#include "fatrop/resto/problem_info.hpp"

namespace fatrop
{
    template <typename ProblemType>
    LinearSystem<PdSystemResto<ProblemType>>::LinearSystem(
        const ProblemInfo<RestoType<ProblemType>> &info, Jacobian<RestoType<ProblemType>> &jac,
        Hessian<RestoType<ProblemType>> &hess, const VecRealView &D_x, bool De_is_zero,
        const VecRealView &D_e, const VecRealView &Sl_i, const VecRealView &Su_i,
        const VecRealView &Zl_i, const VecRealView &Zu_i, VecRealView &rhs_f_x,
        VecRealView &rhs_f_s, VecRealView &rhs_g, VecRealView &rhs_cl, VecRealView &rhs_cu)
        : info_(info), m_(m(info)), jac_(jac), hess_(hess), D_x_(D_x), De_is_zero_(De_is_zero),
          D_e_(D_e), Sl_i_(Sl_i), Su_i_(Su_i), Zl_i_(Zl_i), Zu_i_(Zu_i), rhs_f_x_(rhs_f_x),
          rhs_f_s_(rhs_f_s), rhs_g_(rhs_g), rhs_cl_(rhs_cl), rhs_cu_(rhs_cu)
    {
        fatrop_assert_msg(info.pd_resto_offset_pn == LinearSystem<PdSystemType<ProblemType>>::m(info),
                          "The restoration layout does not match the inner primal-dual system.");
    }

    template <typename ProblemType>
    Index LinearSystem<PdSystemResto<ProblemType>>::m(
        const ProblemInfo<RestoType<ProblemType>> &info)
    {
        return info.pd_resto_offset_zu_pn + 2 * info.number_of_eq_constraints;
    }

    template <typename ProblemType>
    LinearSystem<PdSystemType<ProblemType>>
    LinearSystem<PdSystemResto<ProblemType>>::inner_system(bool De_is_zero, const VecRealView &D_e,
                                                           VecRealView &rhs_g)
    {
        VecRealView rhs_f_s = info_.slack_s(rhs_f_s_);
        VecRealView rhs_cl = info_.slack_s(rhs_cl_);
        VecRealView rhs_cu = info_.slack_s(rhs_cu_);
        return LinearSystem<PdSystemType<ProblemType>>(
            info_, jac_, hess_, info_.xs(D_x_), De_is_zero, D_e, info_.slack_s(Sl_i_),
            info_.slack_s(Su_i_), info_.slack_s(Zl_i_), info_.slack_s(Zu_i_), rhs_f_x_, rhs_f_s,
            rhs_g, rhs_cl, rhs_cu);
    }

    template <typename ProblemType>
    void LinearSystem<PdSystemResto<ProblemType>>::get_rhs(VecRealView &out)
    {
        VecRealView out_inner = info_.pd_resto_inner(out);
        inner_system(De_is_zero_, D_e_, rhs_g_).get_rhs(out_inner);
        info_.pd_resto_pn(out) = info_.slack_pn(rhs_f_s_);
        info_.pd_resto_zl_pn(out) = info_.slack_pn(rhs_cl_);
        info_.pd_resto_zu_pn(out) = info_.slack_pn(rhs_cu_);
    }

    template <typename ProblemType>
    void LinearSystem<PdSystemResto<ProblemType>>::set_rhs(const VecRealView &in)
    {
        inner_system(De_is_zero_, D_e_, rhs_g_).set_rhs(info_.pd_resto_inner(in));
        info_.slack_pn(rhs_f_s_) = info_.pd_resto_pn(in);
        info_.slack_pn(rhs_cl_) = info_.pd_resto_zl_pn(in);
        info_.slack_pn(rhs_cu_) = info_.pd_resto_zu_pn(in);
    }

    template <typename ProblemType>
    void LinearSystem<PdSystemResto<ProblemType>>::apply_on_right(const VecRealView &x,
                                                                  Scalar alpha,
                                                                  const VecRealView &y,
                                                                  VecRealView &out)
    {
        const Index n_eq = info_.number_of_eq_constraints;
        VecRealView out_inner = info_.pd_resto_inner(out);
        inner_system(De_is_zero_, D_e_, rhs_g_)
            .apply_on_right(info_.pd_resto_inner(x), alpha, info_.pd_resto_inner(y), out_inner);

        const VecRealView pn = info_.pd_resto_pn(x);
        const VecRealView zl = info_.pd_resto_zl_pn(x);
        const VecRealView zu = info_.pd_resto_zu_pn(x);
        const VecRealView mult = info_.pd_orig_mult(info_.pd_resto_inner(x));
        VecRealView out_mult = info_.pd_orig_mult(out_inner);
        VecRealView out_pn = info_.pd_resto_pn(out);
        VecRealView out_zl = info_.pd_resto_zl_pn(out);
        VecRealView out_zu = info_.pd_resto_zu_pn(out);
        VecRealView out_p = out_pn.block(n_eq, 0);
        VecRealView out_n = out_pn.block(n_eq, n_eq);
        const VecRealScalar zero(n_eq, 0.);

        out_pn = alpha * info_.pd_resto_pn(y);
        out_pn = out_pn + info_.slack_pn(info_.spn(D_x_)) * pn;
        out_p = out_p + if_else(info_.constraint_allows_dual_damping, mult, zero);
        out_n = out_n - if_else(info_.constraint_allows_dual_damping, mult, zero);
        out_pn = out_pn - zl + zu;
        out_mult = out_mult + pn.block(n_eq, 0) - pn.block(n_eq, n_eq);
        out_zl = alpha * info_.pd_resto_zl_pn(y);
        out_zl = out_zl + info_.slack_pn(Zl_i_) * pn;
        out_zl = out_zl + info_.slack_pn(Sl_i_) * zl;
        out_zu = alpha * info_.pd_resto_zu_pn(y);
        out_zu = out_zu - info_.slack_pn(Zu_i_) * pn;
        out_zu = out_zu + info_.slack_pn(Su_i_) * zu;
    }
} // namespace fatrop

#endif // __fatrop_ip_algorithm_pd_system_resto_hxx__
