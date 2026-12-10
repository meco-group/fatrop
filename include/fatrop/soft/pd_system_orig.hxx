//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_pd_system_orig_hxx__
#define __fatrop_soft_pd_system_orig_hxx__

#include "fatrop/soft/hessian.hpp"
#include "fatrop/soft/jacobian.hpp"
#include "fatrop/soft/pd_system_orig.hpp"
#include "fatrop/soft/problem_info.hpp"
#include "fatrop/ip_algorithm/slack_elimination.hpp"

namespace fatrop
{
    template <typename Base>
    LinearSystem<PdSystemType<SoftType<Base>>>::LinearSystem(
        const ProblemInfo<SoftType<Base>> &info, Jacobian<SoftType<Base>> &jac,
        Hessian<SoftType<Base>> &hess, const VecRealView &D_x, bool De_is_zero,
        const VecRealView &D_e, const VecRealView &Sl_i, const VecRealView &Su_i,
        const VecRealView &Zl_i, const VecRealView &Zu_i, VecRealView &rhs_f_x,
        VecRealView &rhs_f_s, VecRealView &rhs_g, VecRealView &rhs_cl, VecRealView &rhs_cu)
        : info_(info), m_(m(info)), jac_(jac), hess_(hess), D_x_(D_x), De_is_zero_(De_is_zero),
          D_e_(D_e), Sl_i_(Sl_i), Su_i_(Su_i), Zl_i_(Zl_i), Zu_i_(Zu_i), rhs_f_x_(rhs_f_x),
          rhs_f_s_(rhs_f_s), rhs_g_(rhs_g), rhs_cl_(rhs_cl), rhs_cu_(rhs_cu)
    {
    }

    template <typename Base>
    Index LinearSystem<PdSystemType<SoftType<Base>>>::m(const ProblemInfo<SoftType<Base>> &info)
    {
        return info.pd_orig_offset_soft_zu + info.number_of_soft_slack_variables;
    }

    template <typename Base>
    LinearSystem<PdSystemType<Base>>
    LinearSystem<PdSystemType<SoftType<Base>>>::base_system(const VecRealView &D_e,
                                                            VecRealView &rhs_g)
    {
        VecRealView rhs_f_s = info_.slack_base(rhs_f_s_);
        VecRealView rhs_cl = info_.slack_base(rhs_cl_);
        VecRealView rhs_cu = info_.slack_base(rhs_cu_);
        return LinearSystem<PdSystemType<Base>>(
            info_.base, jac_, hess_, info_.xs_base(D_x_), De_is_zero_, D_e,
            info_.slack_base(Sl_i_), info_.slack_base(Su_i_), info_.slack_base(Zl_i_),
            info_.slack_base(Zu_i_), rhs_f_x_, rhs_f_s, rhs_g, rhs_cl, rhs_cu);
    }

    template <typename Base>
    void LinearSystem<PdSystemType<SoftType<Base>>>::get_rhs(VecRealView &out)
    {
        VecRealView out_base = info_.pd_orig_base(out);
        base_system(D_e_, rhs_g_).get_rhs(out_base);
        info_.pd_orig_t(out) = info_.slack_t(rhs_f_s_);
        info_.pd_orig_zl_t(out) = info_.slack_t(rhs_cl_);
        info_.pd_orig_zu_t(out) = info_.slack_t(rhs_cu_);
    }

    template <typename Base>
    void LinearSystem<PdSystemType<SoftType<Base>>>::set_rhs(const VecRealView &in)
    {
        base_system(D_e_, rhs_g_).set_rhs(info_.pd_orig_base(in));
        info_.slack_t(rhs_f_s_) = info_.pd_orig_t(in);
        info_.slack_t(rhs_cl_) = info_.pd_orig_zl_t(in);
        info_.slack_t(rhs_cu_) = info_.pd_orig_zu_t(in);
    }

    //    [ K_base    T^T  ] [ x_base ] = [ -rhs_base ]
    //    [ T        D_t   ] [ t, z_t ] = [ -rhs_t    ]
    //    T adds sign t to the constraints the soft slacks relax.
    template <typename Base>
    void LinearSystem<PdSystemType<SoftType<Base>>>::apply_on_right(const VecRealView &x,
                                                                    Scalar alpha,
                                                                    const VecRealView &y,
                                                                    VecRealView &out)
    {
        VecRealView out_base = info_.pd_orig_base(out);
        base_system(D_e_, rhs_g_)
            .apply_on_right(info_.pd_orig_base(x), alpha, info_.pd_orig_base(y), out_base);
        const VecRealView t = info_.pd_orig_t(x);
        const VecRealView mult = info_.pd_orig_mult(x);
        VecRealView out_mult = info_.pd_orig_mult(out);
        VecRealView out_t = info_.pd_orig_t(out);
        VecRealView out_zl = info_.pd_orig_zl_t(out);
        VecRealView out_zu = info_.pd_orig_zu_t(out);
        out_t = alpha * info_.pd_orig_t(y);
        out_zl = alpha * info_.pd_orig_zl_t(y);
        out_zu = alpha * info_.pd_orig_zu_t(y);
        internal::slack_apply_on_right(info_.t(D_x_) + hess_.Ht, info_.slack_t(Sl_i_),
                                       info_.slack_t(Su_i_), info_.slack_t(Zl_i_),
                                       info_.slack_t(Zu_i_), t, info_.pd_orig_zl_t(x),
                                       info_.pd_orig_zu_t(x), out_t, out_zl, out_zu);
        info_.soft_slack_gather(mult, 1.0, out_t);
        info_.soft_slack_scatter(t, 1.0, out_mult);
    }
} // namespace fatrop

#endif // __fatrop_soft_pd_system_orig_hxx__
