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
        const Index n_s = info_.number_of_slack_variables;
        VecRealView rhs_f_s = rhs_f_s_.block(n_s, 0);
        VecRealView rhs_cl = rhs_cl_.block(n_s, 0);
        VecRealView rhs_cu = rhs_cu_.block(n_s, 0);
        return LinearSystem<PdSystemType<SoftType<Base>>>(
            info_, jac_, hess_, D_x_.block(info_.number_of_tangent_variables + n_s, 0), De_is_zero,
            D_e, Sl_i_.block(n_s, 0), Su_i_.block(n_s, 0), Zl_i_.block(n_s, 0),
            Zu_i_.block(n_s, 0), rhs_f_x_, rhs_f_s, rhs_g, rhs_cl, rhs_cu);
    }

    template <typename Base>
    void LinearSystem<PdSystemResto<SoftType<Base>>>::get_rhs(VecRealView &out)
    {
        const Index n_pn = 2 * info_.number_of_eq_constraints;
        VecRealView out_soft = out.block(info_.pd_resto_offset_pn, 0);
        soft_system(De_is_zero_, D_e_, rhs_g_).get_rhs(out_soft);
        out.block(n_pn, info_.pd_resto_offset_pn) = rhs_f_s_.block(n_pn, info_.offset_p);
        out.block(n_pn, info_.pd_resto_offset_zl_pn) = rhs_cl_.block(n_pn, info_.offset_p);
        out.block(n_pn, info_.pd_resto_offset_zu_pn) = rhs_cu_.block(n_pn, info_.offset_p);
    }

    template <typename Base>
    void LinearSystem<PdSystemResto<SoftType<Base>>>::set_rhs(const VecRealView &in)
    {
        const Index n_pn = 2 * info_.number_of_eq_constraints;
        soft_system(De_is_zero_, D_e_, rhs_g_).set_rhs(in.block(info_.pd_resto_offset_pn, 0));
        rhs_f_s_.block(n_pn, info_.offset_p) = in.block(n_pn, info_.pd_resto_offset_pn);
        rhs_cl_.block(n_pn, info_.offset_p) = in.block(n_pn, info_.pd_resto_offset_zl_pn);
        rhs_cu_.block(n_pn, info_.offset_p) = in.block(n_pn, info_.pd_resto_offset_zu_pn);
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
        const Index n_soft = info_.pd_resto_offset_pn;
        const Index n_eq = info_.number_of_eq_constraints;
        const Index n_pn = 2 * n_eq;
        VecRealView out_soft = out.block(n_soft, 0);
        soft_system(De_is_zero_, D_e_, rhs_g_)
            .apply_on_right(x.block(n_soft, 0), alpha, y.block(n_soft, 0), out_soft);
        const VecRealView pn = x.block(n_pn, info_.pd_resto_offset_pn);
        const VecRealView mult = x.block(n_eq, info_.pd_orig_offset_mult);
        VecRealView out_mult = out.block(n_eq, info_.pd_orig_offset_mult);
        VecRealView out_pn = out.block(n_pn, info_.pd_resto_offset_pn);
        VecRealView out_zl = out.block(n_pn, info_.pd_resto_offset_zl_pn);
        VecRealView out_zu = out.block(n_pn, info_.pd_resto_offset_zu_pn);
        out_pn = alpha * y.block(n_pn, info_.pd_resto_offset_pn);
        out_zl = alpha * y.block(n_pn, info_.pd_resto_offset_zl_pn);
        out_zu = alpha * y.block(n_pn, info_.pd_resto_offset_zu_pn);
        internal::slack_apply_on_right(
            D_x_.block(n_pn, info_.offset_slack_p), Sl_i_.block(n_pn, info_.offset_p),
            Su_i_.block(n_pn, info_.offset_p), Zl_i_.block(n_pn, info_.offset_p),
            Zu_i_.block(n_pn, info_.offset_p), pn, x.block(n_pn, info_.pd_resto_offset_zl_pn),
            x.block(n_pn, info_.pd_resto_offset_zu_pn), out_pn, out_zl, out_zu);
        const VecRealScalar zero(n_eq, 0.);
        VecRealView out_p = out_pn.block(n_eq, 0);
        VecRealView out_n = out_pn.block(n_eq, n_eq);
        out_p = out_p + if_else(info_.constraint_allows_dual_damping, mult, zero);
        out_n = out_n - if_else(info_.constraint_allows_dual_damping, mult, zero);
        out_mult = out_mult + pn.block(n_eq, 0) - pn.block(n_eq, n_eq);
    }
} // namespace fatrop

#endif // __fatrop_soft_pd_system_resto_hxx__
