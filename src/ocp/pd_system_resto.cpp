//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "fatrop/ocp/pd_system_resto.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"
#include "fatrop/ocp/hessian.hpp"
#include "fatrop/ocp/jacobian.hpp"
#include "fatrop/ocp/pd_system_orig.hpp"
#include "fatrop/ocp/problem_info.hpp"

using namespace fatrop;
LinearSystem<PdSystemResto<OcpType>>::LinearSystem(const ProblemInfo<RestoType<OcpType>> &info,
                                                   Jacobian<RestoType<OcpType>> &jac,
                                                   Hessian<RestoType<OcpType>> &hess,
                                                   const VecRealView &D_x, bool De_is_zero,
                                                   const VecRealView &D_e, const VecRealView &Sl_i,
                                                   const VecRealView &Su_i, const VecRealView &Zl_i,
                                                   const VecRealView &Zu_i, VecRealView &rhs_f_x,
                                                   VecRealView &rhs_f_s, VecRealView &rhs_g,
                                                   VecRealView &rhs_cl, VecRealView &rhs_cu)
    : info_(info), m_(LinearSystem<PdSystemResto<OcpType>>::m(info)), jac_(jac), hess_(hess),
      D_x_(D_x), De_is_zero_(De_is_zero), D_e_(D_e), Sl_i_(Sl_i), Su_i_(Su_i), Zl_i_(Zl_i),
      Zu_i_(Zu_i), rhs_f_x_(rhs_f_x), rhs_f_s_(rhs_f_s), rhs_g_(rhs_g), rhs_cl_(rhs_cl),
      rhs_cu_(rhs_cu)
{
}
Index LinearSystem<PdSystemResto<OcpType>>::m(const ProblemInfo<RestoType<OcpType>> &info)
{
    return info.number_of_tangent_variables + info.number_of_eq_constraints +
           3 * info.number_of_slack_variables_resto /* grad_s rhs_zl rhs_zu*/;
}

void LinearSystem<PdSystemResto<OcpType>>::get_rhs(VecRealView &out)
{
    info_.pd_resto_x(out) = rhs_f_x_;
    info_.pd_resto_spn(out) = rhs_f_s_;
    info_.pd_resto_mult(out) = rhs_g_;
    info_.pd_resto_zl(out) = rhs_cl_;
    info_.pd_resto_zu(out) = rhs_cu_;
}
void LinearSystem<PdSystemResto<OcpType>>::set_rhs(const VecRealView &in)
{
    rhs_f_x_ = info_.pd_resto_x(in);
    rhs_f_s_ = info_.pd_resto_spn(in);
    rhs_g_ = info_.pd_resto_mult(in);
    rhs_cl_ = info_.pd_resto_zl(in);
    rhs_cu_ = info_.pd_resto_zu(in);
}

//    [ H + D_x    0        A_e^T  A_d^T  A_i^T    0     0  ] [ x   ] = [ -f_x ]
//    [    0     D_x          0      0  [-I+I-I]' -I     I  ] [ spn ] = [ -f_s ]
//    [ A_e      [+I -I]   -D_e      0     0       0     0  ] [ λ_e ] = [ -g_e ]
//    [ A_d   [0  +I -I]     0       0     0       0     0  ] [ λ_d ] = [ -g_d ]
//    [ A_i   [-I +I -I]     0       0     -D_e    0     0  ] [ λ_i ] = [ -g_i ]
//    [   0     Zl_i         0       0     0     Sl_i    0  ] [ zl  ] = [ -cl  ]
//    [   0    -Zu_i         0       0     0      0    Su_i ] [ zu  ] = [ -cu  ]
void LinearSystem<PdSystemResto<OcpType>>::apply_on_right(const VecRealView &x, Scalar alpha,
                                                          const VecRealView &y, VecRealView &out)
{
    VecRealView x_primal = info_.pd_resto_x(x);
    VecRealView x_slack = info_.pd_resto_spn(x);
    VecRealView mult = info_.pd_resto_mult(x);
    VecRealView mult_eq = info_.g_eq_path(mult);
    VecRealView mult_ineq = info_.g_eq_slack(mult);
    VecRealView mult_dyn = info_.g_eq_dyn(mult);
    VecRealView zl = info_.pd_resto_zl(x);
    VecRealView zu = info_.pd_resto_zu(x);

    VecRealView out_x = info_.pd_resto_x(out);
    VecRealView out_s = info_.pd_resto_spn(out);
    VecRealView out_mult = info_.pd_resto_mult(out);
    VecRealView out_mult_eq = info_.g_eq_path(out_mult);
    VecRealView out_mult_ineq = info_.g_eq_slack(out_mult);
    VecRealView out_mult_dyn = info_.g_eq_dyn(out_mult);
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
    // out_x += Hx
    hess_.apply_on_right(info_, x_primal, 1.0, out_x, out_x);
    // out_x += D_x @ x
    out_x = out_x + D_x_x * x_primal;
    // out_x += [A_e^T A_d^T A_i^T] @ mult
    jac_.transpose_apply_on_right(info_, mult, 1.0, out_x, out_x);
    // out_s += D_x @ s
    out_s = out_s + D_x_s * x_slack;
    // out_s += Hs @ s, on the slacks of the base problem
    out_s_s = out_s_s + hess_.Hs * s;
    // out_s -= I @ lam_I
    out_s_s = out_s_s - mult_ineq;

    info_.g_eq_path(out_s_p) =
        info_.g_eq_path(out_s_p) +
        info_.g_eq_path(mult);
    info_.g_eq_path(out_s_n) =
        info_.g_eq_path(out_s_n) -
        info_.g_eq_path(mult);

    info_.g_eq_slack(out_s_p) =
        info_.g_eq_slack(out_s_p) +
        info_.g_eq_slack(mult);
    info_.g_eq_slack(out_s_n) =
        info_.g_eq_slack(out_s_n) -
        info_.g_eq_slack(mult);

    // out_s -= -I @ zl + I @ zu
    out_s = out_s - zl + zu;
    // out_mult += [A_e; A_d; A_i] @ x
    jac_.apply_on_right(info_, x_primal, 1.0, out_mult, out_mult);
    // out_mult_ineq += -I @ s
    out_mult_ineq = out_mult_ineq - s;
    // out_mult_eq += -D_e @ lam_e
    if (!De_is_zero_)
        out_mult_eq = out_mult_eq - info_.g_eq_path(D_e_) * mult_eq;
    // out_mult_ineq = -D_i @ lam_i
    out_mult_ineq = out_mult_ineq - info_.g_eq_slack(D_e_) * mult_ineq;
    // out_mult += p - n
    out_mult = out_mult + p - n;
    // out_zl += -Zl_i @ s
    out_zl = out_zl + Zl_i_ * x_slack;
    // out_zl += S_i @ zl
    out_zl = out_zl + Sl_i_ * zl;
    // out_zu += Zu_i @ zu
    out_zu = out_zu - Zu_i_ * x_slack;
    // out_zu += S_i @ zu
    out_zu = out_zu + Su_i_ * zu;
}