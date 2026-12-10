//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "fatrop/dense/pd_system_resto.hpp"
#include "fatrop/dense/hessian.hpp"
#include "fatrop/dense/jacobian.hpp"
#include "fatrop/dense/pd_system_orig.hpp"
#include "fatrop/dense/problem_info.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"

using namespace fatrop;

LinearSystem<PdSystemResto<DenseType>>::LinearSystem(const ProblemInfo<RestoType<DenseType>> &info,
                                                     Jacobian<RestoType<DenseType>> &jac,
                                                     Hessian<RestoType<DenseType>> &hess,
                                                     const VecRealView &D_x, bool De_is_zero,
                                                     const VecRealView &D_e,
                                                     const VecRealView &Sl_i,
                                                     const VecRealView &Su_i,
                                                     const VecRealView &Zl_i,
                                                     const VecRealView &Zu_i, VecRealView &rhs_f_x,
                                                     VecRealView &rhs_f_s, VecRealView &rhs_g,
                                                     VecRealView &rhs_cl, VecRealView &rhs_cu)
    : info_(info), m_(LinearSystem<PdSystemResto<DenseType>>::m(info)), jac_(jac), hess_(hess),
      D_x_(D_x), De_is_zero_(De_is_zero), D_e_(D_e), Sl_i_(Sl_i), Su_i_(Su_i), Zl_i_(Zl_i),
      Zu_i_(Zu_i), rhs_f_x_(rhs_f_x), rhs_f_s_(rhs_f_s), rhs_g_(rhs_g), rhs_cl_(rhs_cl),
      rhs_cu_(rhs_cu)
{
}

Index LinearSystem<PdSystemResto<DenseType>>::m(const ProblemInfo<RestoType<DenseType>> &info)
{
    return info.number_of_tangent_variables + info.number_of_eq_constraints +
           3 * info.number_of_slack_variables_resto;
}

void LinearSystem<PdSystemResto<DenseType>>::get_rhs(VecRealView &out)
{
    info_.pd_resto_x(out) = rhs_f_x_;
    info_.pd_resto_spn(out) = rhs_f_s_;
    info_.pd_resto_mult(out) = rhs_g_;
    info_.pd_resto_zl(out) = rhs_cl_;
    info_.pd_resto_zu(out) = rhs_cu_;
}

void LinearSystem<PdSystemResto<DenseType>>::set_rhs(const VecRealView &in)
{
    rhs_f_x_ = info_.pd_resto_x(in);
    rhs_f_s_ = info_.pd_resto_spn(in);
    rhs_g_ = info_.pd_resto_mult(in);
    rhs_cl_ = info_.pd_resto_zl(in);
    rhs_cu_ = info_.pd_resto_zu(in);
}

void LinearSystem<PdSystemResto<DenseType>>::apply_on_right(const VecRealView &x, Scalar alpha,
                                                            const VecRealView &y,
                                                            VecRealView &out)
{
    VecRealView x_primal = info_.pd_resto_x(x);
    VecRealView x_slack = info_.pd_resto_spn(x);
    VecRealView mult = info_.pd_resto_mult(x);
    VecRealView mult_eq = mult.block(info_.dims.ng, 0);
    VecRealView mult_ineq = info_.g_eq_slack(mult);
    VecRealView zl = info_.pd_resto_zl(x);
    VecRealView zu = info_.pd_resto_zu(x);

    VecRealView out_x = info_.pd_resto_x(out);
    VecRealView out_s = info_.pd_resto_spn(out);
    VecRealView out_mult = info_.pd_resto_mult(out);
    VecRealView out_mult_eq = out_mult.block(info_.dims.ng, 0);
    VecRealView out_mult_ineq = info_.g_eq_slack(out_mult);
    VecRealView out_zl = info_.pd_resto_zl(out);
    VecRealView out_zu = info_.pd_resto_zu(out);

    VecRealView D_x_x = info_.x(D_x_);
    VecRealView D_x_s = info_.spn(D_x_);

    VecRealView s = info_.slack_s(x_slack);
    VecRealView p = info_.slack_p(x_slack);
    VecRealView n = info_.slack_n(x_slack);

    VecRealView out_s_s = info_.slack_s(out_s);
    VecRealView out_s_p = info_.slack_p(out_s);
    VecRealView out_s_n = info_.slack_n(out_s);

    out = alpha * y;
    hess_.apply_on_right(info_, x_primal, 1.0, out_x, out_x);
    out_x = out_x + D_x_x * x_primal;
    jac_.transpose_apply_on_right(info_, mult, 1.0, out_x, out_x);
    out_s = out_s + D_x_s * x_slack;
    // out_s += Hs @ s, on the slacks of the base problem
    out_s_s = out_s_s + hess_.Hs * s;
    out_s_s = out_s_s - mult_ineq;

    out_s_p.block(info_.dims.ng, 0) =
        out_s_p.block(info_.dims.ng, 0) +
        mult.block(info_.dims.ng, 0);
    out_s_n.block(info_.dims.ng, 0) =
        out_s_n.block(info_.dims.ng, 0) -
        mult.block(info_.dims.ng, 0);

    info_.g_eq_slack(out_s_p) =
        info_.g_eq_slack(out_s_p) +
        info_.g_eq_slack(mult);
    info_.g_eq_slack(out_s_n) =
        info_.g_eq_slack(out_s_n) -
        info_.g_eq_slack(mult);

    out_s = out_s - zl + zu;
    jac_.apply_on_right(info_, x_primal, 1.0, out_mult, out_mult);
    out_mult_ineq = out_mult_ineq - s;
    if (!De_is_zero_)
        out_mult_eq = out_mult_eq - D_e_.block(info_.dims.ng, 0) * mult_eq;
    out_mult_ineq = out_mult_ineq - info_.g_eq_slack(D_e_) * mult_ineq;
    out_mult = out_mult + p - n;
    out_zl = out_zl + Zl_i_ * x_slack;
    out_zl = out_zl + Sl_i_ * zl;
    out_zu = out_zu - Zu_i_ * x_slack;
    out_zu = out_zu + Su_i_ * zu;
}
