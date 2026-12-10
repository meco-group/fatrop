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
        const ProblemInfo<Base> &base = info_.base;
        const Index n_s = base.number_of_slack_variables;
        VecRealView rhs_f_s = rhs_f_s_.block(n_s, 0);
        VecRealView rhs_cl = rhs_cl_.block(n_s, 0);
        VecRealView rhs_cu = rhs_cu_.block(n_s, 0);
        return LinearSystem<PdSystemType<Base>>(
            base, jac_, hess_, D_x_.block(base.number_of_tangent_variables + n_s, 0), De_is_zero_,
            D_e, Sl_i_.block(n_s, 0), Su_i_.block(n_s, 0), Zl_i_.block(n_s, 0),
            Zu_i_.block(n_s, 0), rhs_f_x_, rhs_f_s, rhs_g, rhs_cl, rhs_cu);
    }

    template <typename Base>
    void LinearSystem<PdSystemType<SoftType<Base>>>::get_rhs(VecRealView &out)
    {
        const Index n_t = info_.number_of_soft_slack_variables;
        const Index o_t = info_.offset_soft_slack;
        VecRealView out_base = out.block(info_.pd_orig_offset_soft_slack, 0);
        base_system(D_e_, rhs_g_).get_rhs(out_base);
        out.block(n_t, info_.pd_orig_offset_soft_slack) = rhs_f_s_.block(n_t, o_t);
        out.block(n_t, info_.pd_orig_offset_soft_zl) = rhs_cl_.block(n_t, o_t);
        out.block(n_t, info_.pd_orig_offset_soft_zu) = rhs_cu_.block(n_t, o_t);
    }

    template <typename Base>
    void LinearSystem<PdSystemType<SoftType<Base>>>::set_rhs(const VecRealView &in)
    {
        const Index n_t = info_.number_of_soft_slack_variables;
        const Index o_t = info_.offset_soft_slack;
        base_system(D_e_, rhs_g_).set_rhs(in.block(info_.pd_orig_offset_soft_slack, 0));
        rhs_f_s_.block(n_t, o_t) = in.block(n_t, info_.pd_orig_offset_soft_slack);
        rhs_cl_.block(n_t, o_t) = in.block(n_t, info_.pd_orig_offset_soft_zl);
        rhs_cu_.block(n_t, o_t) = in.block(n_t, info_.pd_orig_offset_soft_zu);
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
        const Index n_base = info_.pd_orig_offset_soft_slack;
        const Index n_t = info_.number_of_soft_slack_variables;
        const Index o_t = info_.offset_soft_slack;
        VecRealView out_base = out.block(n_base, 0);
        base_system(D_e_, rhs_g_)
            .apply_on_right(x.block(n_base, 0), alpha, y.block(n_base, 0), out_base);
        const VecRealView t = x.block(n_t, info_.pd_orig_offset_soft_slack);
        const VecRealView mult =
            x.block(info_.number_of_eq_constraints, info_.pd_orig_offset_mult);
        VecRealView out_mult =
            out.block(info_.number_of_eq_constraints, info_.pd_orig_offset_mult);
        VecRealView out_t = out.block(n_t, info_.pd_orig_offset_soft_slack);
        VecRealView out_zl = out.block(n_t, info_.pd_orig_offset_soft_zl);
        VecRealView out_zu = out.block(n_t, info_.pd_orig_offset_soft_zu);
        out_t = alpha * y.block(n_t, info_.pd_orig_offset_soft_slack);
        out_zl = alpha * y.block(n_t, info_.pd_orig_offset_soft_zl);
        out_zu = alpha * y.block(n_t, info_.pd_orig_offset_soft_zu);
        internal::slack_apply_on_right(
            D_x_.block(n_t, info_.offset_slack + o_t) + hess_.Ht, Sl_i_.block(n_t, o_t),
            Su_i_.block(n_t, o_t), Zl_i_.block(n_t, o_t), Zu_i_.block(n_t, o_t), t,
            x.block(n_t, info_.pd_orig_offset_soft_zl), x.block(n_t, info_.pd_orig_offset_soft_zu),
            out_t, out_zl, out_zu);
        info_.soft_slack_gather(mult, 1.0, out_t);
        info_.soft_slack_scatter(t, 1.0, out_mult);
    }
} // namespace fatrop

#endif // __fatrop_soft_pd_system_orig_hxx__
