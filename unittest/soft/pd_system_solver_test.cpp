//
// Copyright (c) Lander Vanroye, KU Leuven
//
#include "../random_matrix.hpp"
#include "fatrop/linear_algebra/linear_algebra.hpp"
#include "fatrop/ocp/aug_system_solver.hpp"
#include "fatrop/ocp/hessian.hpp"
#include "fatrop/ocp/jacobian.hpp"
#include "fatrop/ocp/pd_solver_orig.hpp"
#include "fatrop/ocp/problem_info.hpp"
#include "fatrop/soft/aug_system_solver.hpp"
#include "fatrop/soft/hessian.hpp"
#include "fatrop/soft/jacobian.hpp"
#include "fatrop/soft/pd_solver_orig.hpp"
#include "fatrop/soft/pd_solver_resto.hpp"
#include "fatrop/soft/problem_info.hpp"
#include "fatrop/resto/dims.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"
#include <gtest/gtest.h>
#include <vector>

using namespace fatrop;

// Solve random soft-constraint primal-dual systems and check the residual.
class PdSoftTest : public ::testing::Test
{
protected:
    int K = 10;
    std::vector<Index> nx = {20, 10, 10, 10, 10, 2, 0, 1, 10, 5};
    std::vector<Index> nu = {1, 4, 2, 10, 1, 30, 4, 1, 10, 0};
    std::vector<Index> ng = {9, 3, 4, 3, 4, 0, 1, 0, 1, 5};
    std::vector<Index> ng_ineq = {0, 5, 10, 0, 0, 0, 0, 0, 10, 0};
    // soft slacks: both bounds of a row, a single bound, rows of several stages
    std::vector<Index> soft_rows = {0, 0, 4, 9, 16, 16, 20, 24};
    std::vector<bool> soft_upper = {false, true, true, false, false, true, false, true};

    ProblemDims<OcpSoftType> dims{ProblemDims<OcpType>(K, nu, nx, ng, ng_ineq), soft_rows,
                                  soft_upper};
    // the restoration problem has the layout of the original one, plus p and n
    ProblemDims<RestoType<OcpSoftType>> resto_dims{dims};
    ProblemInfo<RestoType<OcpSoftType>> info{resto_dims};
    Jacobian<RestoType<OcpSoftType>> jacobian{resto_dims};
    Hessian<RestoType<OcpSoftType>> hessian{resto_dims};
    Index n_s = info.number_of_slack_variables_resto;
    VecRealAllocated sl{n_s}, su{n_s}, zl{n_s}, zu{n_s}, rhs_cl{n_s}, rhs_cu{n_s}, rhs_s{n_s};
    VecRealAllocated rhs_x{info.number_of_tangent_variables};
    VecRealAllocated rhs_g{info.number_of_eq_constraints};
    VecRealAllocated D_x{info.number_of_tangent_variables + n_s};
    VecRealAllocated D_eq{info.number_of_eq_constraints};
    std::shared_ptr<PdSolverOrig<OcpSoftType>> pd_solver = std::make_shared<PdSolverOrig<OcpSoftType>>(
        info, std::make_shared<AugSystemSolver<OcpSoftType>>(info));
    PdSolverResto<OcpSoftType> pd_solver_resto{info, pd_solver};

    void SetUp() override
    {
        for (Index k = 0; k < K; ++k)
        {
            const Index nux = nu[k] + nx[k];
            if (k < K - 1)
                jacobian.BAbt[k].block(nux, nx[k + 1], 0, 0) =
                    ::test::random_matrix(nux, nx[k + 1]);
            jacobian.Gg_eqt[k].block(nux, ng[k], 0, 0) = ::test::random_matrix(nux, ng[k]);
            jacobian.Gg_ineqt[k].block(nux, ng_ineq[k], 0, 0) =
                ::test::random_matrix(nux, ng_ineq[k]);
            hessian.RSQrqt[k].block(nux, nux, 0, 0) = ::test::random_spd_matrix(nux);
        }
        for (Index i = 0; i < hessian.Ht.m(); ++i)
            hessian.Ht(i) = 0.05 * (i + 1);
        for (Index i = 0; i < rhs_x.m(); ++i)
            rhs_x(i) = 1.0 * i;
        for (Index i = 0; i < D_x.m(); ++i)
            D_x(i) = 0.1 * (i % 7);
        for (Index i = 0; i < rhs_g.m(); ++i)
        {
            rhs_g(i) = 1.0 * i;
            D_eq(i) = 1e-2 * (i + 1);
        }
        for (Index i = 0; i < n_s; ++i)
        {
            sl(i) = 1. + 0.1 * i;
            su(i) = 1. + 0.2 * i;
            zl(i) = 1. + 0.3 * i;
            zu(i) = 1. + 0.4 * i;
            rhs_cl(i) = 1. + 0.5 * i;
            rhs_cu(i) = 1. + 0.6 * i;
            rhs_s(i) = 1. + 0.7 * i;
        }
        // the soft slacks have no upper bound
        const Index n_t = info.number_of_soft_slack_variables;
        su.block(n_t, info.offset_soft_slack) = 1.;
        zu.block(n_t, info.offset_soft_slack) = 0.;
        rhs_cu.block(n_t, info.offset_soft_slack) = 0.;
        // the resto slacks of the dynamics are not used, p and n have no upper bound
        const Index n_eq = info.number_of_eq_constraints;
        for (Index o : {info.offset_p, info.offset_n})
        {
            VecRealView sl_o = sl.block(n_eq, o), zl_o = zl.block(n_eq, o),
                        cl_o = rhs_cl.block(n_eq, o), s_o = rhs_s.block(n_eq, o);
            sl_o.block(info.number_of_g_eq_dyn, info.offset_g_eq_dyn) = 1.;
            zl_o.block(info.number_of_g_eq_dyn, info.offset_g_eq_dyn) = 0.;
            cl_o.block(info.number_of_g_eq_dyn, info.offset_g_eq_dyn) = 0.;
            s_o.block(info.number_of_g_eq_dyn, info.offset_g_eq_dyn) = 0.;
            su.block(n_eq, o) = 1.;
            zu.block(n_eq, o) = 0.;
            rhs_cu.block(n_eq, o) = 0.;
        }
    }

    template <typename System, typename Solver> void check(Solver &solver, bool De_is_zero)
    {
        const Index m = System::m(info);
        VecRealView sl_v = sl.block(
            m == LinearSystem<PdSystemType<OcpSoftType>>::m(info) ? info.number_of_slack_variables
                                                                  : n_s,
            0);
        const Index ns = sl_v.m();
        VecRealView su_v = su.block(ns, 0), zl_v = zl.block(ns, 0), zu_v = zu.block(ns, 0),
                    cl_v = rhs_cl.block(ns, 0), cu_v = rhs_cu.block(ns, 0),
                    s_v = rhs_s.block(ns, 0),
                    D_x_v = D_x.block(info.number_of_tangent_variables + ns, 0);
        System ls(info, jacobian, hessian, D_x_v, De_is_zero, D_eq, sl_v, su_v, zl_v, zu_v, rhs_x,
                  s_v, rhs_g, cl_v, cu_v);
        VecRealAllocated x(ls.m()), rhs(ls.m()), res(ls.m());
        ls.get_rhs(rhs);
        EXPECT_EQ(solver.solve_in_place(ls), LinsolReturnFlag::SUCCESS);
        ls.get_rhs(x);
        ls.set_rhs(rhs);
        ls.apply_on_right(x, 1.0, rhs, res);
        EXPECT_NEAR(norm_inf(res), 0, 1e-6);
    }
};

TEST_F(PdSoftTest, Orig)
{
    check<LinearSystem<PdSystemType<OcpSoftType>>>(*pd_solver, false);
}

TEST_F(PdSoftTest, OrigDeZero)
{
    check<LinearSystem<PdSystemType<OcpSoftType>>>(*pd_solver, true);
}

TEST_F(PdSoftTest, Resto)
{
    check<LinearSystem<PdSystemResto<OcpSoftType>>>(pd_solver_resto, false);
}
