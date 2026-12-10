//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_pd_system_resto_hxx__
#define __fatrop_soft_pd_system_resto_hxx__

#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"
#include "fatrop/soft/pd_system_orig.hxx"
#include "fatrop/soft/pd_system_resto.hpp"

namespace fatrop
{
    template <typename Base>
    LinearSystem<PdSystemResto<SoftType<Base>>>::LinearSystem(
        const ProblemInfo<RestoType<SoftType<Base>>> &info,
        Jacobian<RestoType<SoftType<Base>>> &jac,
        Hessian<RestoType<SoftType<Base>>> &hess, const VecRealView &D_x, bool De_is_zero,
        const VecRealView &D_e, const VecRealView &Sl_i, const VecRealView &Su_i,
        const VecRealView &Zl_i, const VecRealView &Zu_i, VecRealView &rhs_f_x,
        VecRealView &rhs_f_s, VecRealView &rhs_g, VecRealView &rhs_cl, VecRealView &rhs_cu)
        : info_(info), m_(m(info)), jac_(jac), hess_(hess), D_x_(D_x), De_is_zero_(De_is_zero),
          D_e_(D_e), Sl_i_(Sl_i), Su_i_(Su_i), Zl_i_(Zl_i), Zu_i_(Zu_i), rhs_f_x_(rhs_f_x),
          rhs_f_s_(rhs_f_s), rhs_g_(rhs_g), rhs_cl_(rhs_cl), rhs_cu_(rhs_cu)
    {
    }

    template <typename Base>
    Index LinearSystem<PdSystemResto<SoftType<Base>>>::m(
        const ProblemInfo<RestoType<SoftType<Base>>> &info)
    {
        return info.pd_resto_offset_zu_pn + 2 * info.number_of_eq_constraints;
    }

    template <typename Base>
    LinearSystem<PdSystemType<SoftType<Base>>>
    LinearSystem<PdSystemResto<SoftType<Base>>>::soft_system(bool De_is_zero,
                                                             const VecRealView &D_e,
                                                             VecRealView &rhs_g)
    {
        VecRealView rhs_f_s = info_.slack_s(rhs_f_s_);
        VecRealView rhs_cl = info_.slack_s(rhs_cl_);
        VecRealView rhs_cu = info_.slack_s(rhs_cu_);
        return LinearSystem<PdSystemType<SoftType<Base>>>(
            info_, jac_, hess_, info_.xs(D_x_), De_is_zero, D_e, info_.slack_s(Sl_i_),
            info_.slack_s(Su_i_), info_.slack_s(Zl_i_), info_.slack_s(Zu_i_), rhs_f_x_, rhs_f_s,
            rhs_g, rhs_cl, rhs_cu);
    }

    template <typename Base>
    void LinearSystem<PdSystemResto<SoftType<Base>>>::get_rhs(VecRealView &out)
    {
        VecRealView out_soft = info_.pd_resto_soft(out);
        soft_system(De_is_zero_, D_e_, rhs_g_).get_rhs(out_soft);
        info_.pd_resto_pn(out) = info_.slack_pn(rhs_f_s_);
        info_.pd_resto_zl_pn(out) = info_.slack_pn(rhs_cl_);
        info_.pd_resto_zu_pn(out) = info_.slack_pn(rhs_cu_);
    }

    template <typename Base>
    void LinearSystem<PdSystemResto<SoftType<Base>>>::set_rhs(const VecRealView &in)
    {
        soft_system(De_is_zero_, D_e_, rhs_g_).set_rhs(info_.pd_resto_soft(in));
        info_.slack_pn(rhs_f_s_) = info_.pd_resto_pn(in);
        info_.slack_pn(rhs_cl_) = info_.pd_resto_zl_pn(in);
        info_.slack_pn(rhs_cu_) = info_.pd_resto_zu_pn(in);
    }

    //    [ K_soft   [+I -I]^T ] [ x_soft  ] = [ -rhs_soft ]
    //    [ [+I -I]    D_pn    ] [ pn, z_pn ] = [ -rhs_pn   ]
    //    p and n only enter the constraints that allow dual damping.
    template <typename Base>
    void LinearSystem<PdSystemResto<SoftType<Base>>>::apply_on_right(const VecRealView &x,
                                                                     Scalar alpha,
                                                                     const VecRealView &y,
                                                                     VecRealView &out)
    {
        const Index n_eq = info_.number_of_eq_constraints;
        VecRealView out_soft = info_.pd_resto_soft(out);
        soft_system(De_is_zero_, D_e_, rhs_g_)
            .apply_on_right(info_.pd_resto_soft(x), alpha, info_.pd_resto_soft(y), out_soft);
        const VecRealView pn = info_.pd_resto_pn(x);
        const VecRealView mult = info_.pd_orig_mult(x);
        VecRealView out_mult = info_.pd_orig_mult(out);
        VecRealView out_pn = info_.pd_resto_pn(out);
        VecRealView out_zl = info_.pd_resto_zl_pn(out);
        VecRealView out_zu = info_.pd_resto_zu_pn(out);
        out_pn = alpha * info_.pd_resto_pn(y);
        out_zl = alpha * info_.pd_resto_zl_pn(y);
        out_zu = alpha * info_.pd_resto_zu_pn(y);
        internal::slack_apply_on_right(info_.slack_pn(info_.spn(D_x_)), info_.slack_pn(Sl_i_),
                                       info_.slack_pn(Su_i_), info_.slack_pn(Zl_i_),
                                       info_.slack_pn(Zu_i_), pn, info_.pd_resto_zl_pn(x),
                                       info_.pd_resto_zu_pn(x), out_pn, out_zl, out_zu);
        const VecRealScalar zero(n_eq, 0.);
        VecRealView out_p = out_pn.block(n_eq, 0);
        VecRealView out_n = out_pn.block(n_eq, n_eq);
        out_p = out_p + if_else(info_.constraint_allows_dual_damping, mult, zero);
        out_n = out_n - if_else(info_.constraint_allows_dual_damping, mult, zero);
        out_mult = out_mult + pn.block(n_eq, 0) - pn.block(n_eq, n_eq);
    }
} // namespace fatrop

#endif // __fatrop_soft_pd_system_resto_hxx__
