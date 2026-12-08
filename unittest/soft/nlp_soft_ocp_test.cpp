//
// Copyright (c) Lander Vanroye, KU Leuven
//
#include "fatrop/fatrop.hpp"
#include "fatrop/ip_algorithm/ip_alg_builder.hpp"
#include "fatrop/ip_algorithm/ip_algorithm.hpp"
#include "fatrop/ip_algorithm/ip_data.hpp"
#include "fatrop/linear_algebra/linear_algebra.hpp"
#include "fatrop/ocp/nlp_ocp.hpp"
#include "fatrop/ocp/problem_info.hpp"
#include "fatrop/soft/nlp_soft.hpp"
#include "fatrop/soft/problem_info.hpp"
#include "../ocp/ocp_test_probem.hpp"
#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <vector>

using namespace fatrop;

namespace
{
    constexpr Scalar inf = std::numeric_limits<Scalar>::infinity();

    // Reference formulation: the soft slacks are extra controls u' = [u, t] with hard rows
    // g_i + t >= L_i, g_i - t <= U_i and t >= 0. Every inequality row is softened.
    class ExplicitSlackOcp : public OcpAbstract
    {
    public:
        ExplicitSlackOcp(const std::shared_ptr<OcpAbstract> &ocp, Scalar Z, Scalar z)
            : ocp_(ocp), Z_(Z), z_(z)
        {
            const Index K = ocp->get_horizon_length();
            row_.resize(K);
            upper_.resize(K);
            for (Index k = 0; k < K; k++)
            {
                const Index ni = ocp->get_ng_ineq(k);
                std::vector<Scalar> L(ni), U(ni);
                ocp->get_bounds(L.data(), U.data(), k);
                for (Index i = 0; i < ni; i++)
                {
                    if (!std::isinf(L[i]))
                    {
                        row_[k].push_back(i);
                        upper_[k].push_back(false);
                    }
                    if (!std::isinf(U[i]))
                    {
                        row_[k].push_back(i);
                        upper_[k].push_back(true);
                    }
                }
            }
        }
        Index ns(Index k) const { return row_[k].size(); }
        Index get_nx(const Index k) const override { return ocp_->get_nx(k); }
        Index get_nu(const Index k) const override { return ocp_->get_nu(k) + ns(k); }
        Index get_ng(const Index k) const override { return ocp_->get_ng(k); }
        Index get_ng_ineq(const Index k) const override { return 2 * ns(k); }
        Index get_horizon_length() const override { return ocp_->get_horizon_length(); }

        // copy the [u; x] rows of an inner matrix into the [u; t; x] rows of res
        void expand_rows(const MatRealAllocated &in, Index n, MAT *res, Index k)
        {
            const Index nu = ocp_->get_nu(k), nx = ocp_->get_nx(k);
            blasfeo_gese_wrap(res->m, res->n, 0.0, res, 0, 0);
            blasfeo_gecp_wrap(nu, n, &in.mat(), 0, 0, res, 0, 0);
            blasfeo_gecp_wrap(nx, n, &in.mat(), nu, 0, res, nu + ns(k), 0);
        }
        Index eval_BAbt(const Scalar *states_kp1, const Scalar *inputs_k, const Scalar *states_k,
                        MAT *res, const Index k) override
        {
            const Index nu = ocp_->get_nu(k), nx = ocp_->get_nx(k), nxp1 = ocp_->get_nx(k + 1);
            MatRealAllocated tmp(nu + nx + 1, nxp1);
            ocp_->eval_BAbt(states_kp1, inputs_k, states_k, &tmp.mat(), k);
            expand_rows(tmp, nxp1, res, k);
            return 0;
        }
        Index eval_RSQrqt(const Scalar *objective_scale, const Scalar *inputs_k,
                          const Scalar *states_k, const Scalar *lam_dyn_k, const Scalar *lam_eq_k,
                          const Scalar *lam_eq_ineq_k, MAT *res, const Index k) override
        {
            const Index nu = ocp_->get_nu(k), nx = ocp_->get_nx(k);
            std::vector<Scalar> lam(ocp_->get_ng_ineq(k), 0.);
            for (Index s = 0; s < ns(k); s++)
                lam[row_[k][s]] += lam_eq_ineq_k[s];
            MatRealAllocated tmp(nu + nx + 1, nu + nx);
            ocp_->eval_RSQrqt(objective_scale, inputs_k, states_k, lam_dyn_k, lam_eq_k,
                              lam.data(), &tmp.mat(), k);
            const Index n = ns(k);
            blasfeo_gese_wrap(res->m, res->n, 0.0, res, 0, 0);
            blasfeo_gecp_wrap(nu, nu, &tmp.mat(), 0, 0, res, 0, 0);
            blasfeo_gecp_wrap(nu, nx, &tmp.mat(), 0, nu, res, 0, nu + n);
            blasfeo_gecp_wrap(nx, nu, &tmp.mat(), nu, 0, res, nu + n, 0);
            blasfeo_gecp_wrap(nx, nx, &tmp.mat(), nu, nu, res, nu + n, nu + n);
            for (Index s = 0; s < n; s++)
                blasfeo_matel_wrap(res, nu + s, nu + s) = *objective_scale * Z_;
            return 0;
        }
        Index eval_Ggt(const Scalar *inputs_k, const Scalar *states_k, MAT *res,
                       const Index k) override
        {
            const Index nu = ocp_->get_nu(k), nx = ocp_->get_nx(k), ng = ocp_->get_ng(k);
            MatRealAllocated tmp(nu + nx + 1, ng);
            ocp_->eval_Ggt(inputs_k, states_k, &tmp.mat(), k);
            expand_rows(tmp, ng, res, k);
            return 0;
        }
        Index eval_Ggt_ineq(const Scalar *inputs_k, const Scalar *states_k, MAT *res,
                            const Index k) override
        {
            const Index nu = ocp_->get_nu(k), nx = ocp_->get_nx(k), ni = ocp_->get_ng_ineq(k);
            const Index n = ns(k);
            MatRealAllocated tmp(nu + nx + 1, ni);
            ocp_->eval_Ggt_ineq(inputs_k, states_k, &tmp.mat(), k);
            blasfeo_gese_wrap(res->m, res->n, 0.0, res, 0, 0);
            for (Index s = 0; s < n; s++)
            {
                const Index i = row_[k][s];
                blasfeo_gecp_wrap(nu, 1, &tmp.mat(), 0, i, res, 0, s);
                blasfeo_gecp_wrap(nx, 1, &tmp.mat(), nu, i, res, nu + n, s);
                blasfeo_matel_wrap(res, nu + s, s) = upper_[k][s] ? -1. : 1.;
                blasfeo_matel_wrap(res, nu + s, n + s) = 1.;
            }
            return 0;
        }
        Index eval_b(const Scalar *states_kp1, const Scalar *inputs_k, const Scalar *states_k,
                     Scalar *res, const Index k) override
        {
            return ocp_->eval_b(states_kp1, inputs_k, states_k, res, k);
        }
        Index eval_g(const Scalar *inputs_k, const Scalar *states_k, Scalar *res,
                     const Index k) override
        {
            return ocp_->eval_g(inputs_k, states_k, res, k);
        }
        Index eval_gineq(const Scalar *inputs_k, const Scalar *states_k, Scalar *res,
                         const Index k) override
        {
            std::vector<Scalar> g(ocp_->get_ng_ineq(k));
            ocp_->eval_gineq(inputs_k, states_k, g.data(), k);
            const Scalar *t = inputs_k + ocp_->get_nu(k);
            for (Index s = 0; s < ns(k); s++)
            {
                res[s] = g[row_[k][s]] + (upper_[k][s] ? -t[s] : t[s]);
                res[ns(k) + s] = t[s];
            }
            return 0;
        }
        Index eval_rq(const Scalar *objective_scale, const Scalar *inputs_k,
                      const Scalar *states_k, Scalar *res, const Index k) override
        {
            const Index nu = ocp_->get_nu(k), nx = ocp_->get_nx(k);
            std::vector<Scalar> rq(nu + nx);
            ocp_->eval_rq(objective_scale, inputs_k, states_k, rq.data(), k);
            const Scalar *t = inputs_k + nu;
            for (Index i = 0; i < nu; i++)
                res[i] = rq[i];
            for (Index s = 0; s < ns(k); s++)
                res[nu + s] = *objective_scale * (Z_ * t[s] + z_);
            for (Index i = 0; i < nx; i++)
                res[nu + ns(k) + i] = rq[nu + i];
            return 0;
        }
        Index eval_L(const Scalar *objective_scale, const Scalar *inputs_k,
                     const Scalar *states_k, Scalar *res, const Index k) override
        {
            ocp_->eval_L(objective_scale, inputs_k, states_k, res, k);
            const Scalar *t = inputs_k + ocp_->get_nu(k);
            for (Index s = 0; s < ns(k); s++)
                *res += *objective_scale * (0.5 * Z_ * t[s] + z_) * t[s];
            return 0;
        }
        Index get_bounds(Scalar *lower, Scalar *upper, const Index k) const override
        {
            const Index ni = ocp_->get_ng_ineq(k);
            std::vector<Scalar> L(ni), U(ni);
            ocp_->get_bounds(L.data(), U.data(), k);
            for (Index s = 0; s < ns(k); s++)
            {
                lower[s] = upper_[k][s] ? -inf : L[row_[k][s]];
                upper[s] = upper_[k][s] ? U[row_[k][s]] : inf;
                lower[ns(k) + s] = 0.;
                upper[ns(k) + s] = inf;
            }
            return 0;
        }
        Index get_initial_xk(Scalar *xk, const Index k) const override
        {
            return ocp_->get_initial_xk(xk, k);
        }
        Index get_initial_uk(Scalar *uk, const Index k) const override
        {
            ocp_->get_initial_uk(uk, k);
            for (Index s = 0; s < ns(k); s++)
                uk[ocp_->get_nu(k) + s] = 0.;
            return 0;
        }

    private:
        std::shared_ptr<OcpAbstract> ocp_;
        Scalar Z_, z_;
        std::vector<std::vector<Index>> row_;
        std::vector<std::vector<bool>> upper_;
    };

    const ProblemInfo<OcpType> &ocp_info(const ProblemInfo<OcpType> &info) { return info; }
    const ProblemInfo<OcpType> &ocp_info(const ProblemInfo<OcpSoftType> &info) { return info.base; }

    struct Solution
    {
        IpSolverReturnFlag ret;
        std::vector<std::vector<Scalar>> u, x;
        Scalar obj;
        Index iterations;
    };

    // solve and split the primal solution per stage, keeping only the first nu_orig controls
    template <typename ProblemType>
    Solution solve(const std::shared_ptr<Nlp<ProblemType>> &nlp, const OcpAbstract &orig)
    {
        IpAlgBuilder<ProblemType> builder(nlp);
        std::shared_ptr<IpAlgorithm<ProblemType>> alg = builder.build();
        Solution sol;
        sol.ret = alg->optimize();
        auto &it = builder.get_ipdata()->current_iterate();
        const ProblemInfo<OcpType> &info = ocp_info(it.info());
        for (Index k = 0; k < info.dims.K; k++)
        {
            const Scalar *uk = it.primal_x().data() + info.offsets_primal_u[k];
            const Scalar *xk = it.primal_x().data() + info.offsets_primal_x[k];
            sol.u.emplace_back(uk, uk + orig.get_nu(k));
            sol.x.emplace_back(xk, xk + orig.get_nx(k));
        }
        sol.obj = it.obj_value();
        sol.iterations = builder.get_ipdata()->iteration_number();
        return sol;
    }
    Solution solve_hard(const std::shared_ptr<OcpAbstract> &ocp, const OcpAbstract &orig)
    {
        return solve<OcpType>(std::make_shared<NlpOcp>(ocp), orig);
    }
    Solution solve_soft(const std::shared_ptr<OcpAbstract> &ocp,
                        const std::vector<SoftConstraint> &soft)
    {
        return solve<OcpSoftType>(
            std::make_shared<NlpOcpSoft>(std::make_shared<NlpOcp>(ocp), soft), *ocp);
    }

    Scalar max_diff(const Solution &a, const Solution &b)
    {
        Scalar d = 0.;
        for (size_t k = 0; k < a.u.size(); k++)
        {
            for (size_t i = 0; i < a.u[k].size(); i++)
                d = std::max(d, std::abs(a.u[k][i] - b.u[k][i]));
            for (size_t i = 0; i < a.x[k].size(); i++)
                d = std::max(d, std::abs(a.x[k][i] - b.x[k][i]));
        }
        return d;
    }

    // soften every inequality row of every stage with the same weights
    std::vector<SoftConstraint> soften_all(const OcpAbstract &ocp, Scalar Z, Scalar z)
    {
        std::vector<SoftConstraint> soft;
        Index row = 0;
        for (Index k = 0; k < ocp.get_horizon_length(); k++)
            for (Index i = 0; i < ocp.get_ng_ineq(k); i++)
                soft.push_back({row++, Z, Z, z, z});
        return soft;
    }

    // bound scalings for which the hard problem is feasible with active bounds, and infeasible
    constexpr Scalar feasible_factor = 0.3;
    constexpr Scalar infeasible_factor = 0.1;

    // the test problem without its constant offsets, so that it can be solved, and with the
    // input bounds scaled by a factor
    class TightOcp : public test::OcpTestProblem
    {
    public:
        TightOcp(Scalar factor) : factor_(factor) {}
        Index eval_b(const Scalar *states_kp1, const Scalar *inputs_k, const Scalar *states_k,
                     Scalar *res, const Index k) override
        {
            test::OcpTestProblem::eval_b(states_kp1, inputs_k, states_k, res, k);
            for (Index i = 0; i < 4; i++)
                res[i] -= 0.01 * (i + 1) * k;
            return 0;
        }
        Index eval_g(const Scalar *inputs_k, const Scalar *states_k, Scalar *res,
                     const Index k) override
        {
            test::OcpTestProblem::eval_g(inputs_k, states_k, res, k);
            if (k == 0)
                for (Index i = 0; i < 4; i++)
                    res[i] = states_k[i];
            return 0;
        }
        Index eval_rq(const Scalar *objective_scale, const Scalar *inputs_k,
                      const Scalar *states_k, Scalar *res, const Index k) override
        {
            const Index nu = get_nu(k);
            for (Index i = 0; i < nu + get_nx(k); i++)
                res[i] = i < nu ? 2 * objective_scale[0] * inputs_k[i] : 0.;
            return 0;
        }
        Index get_bounds(Scalar *lower, Scalar *upper, const Index k) const override
        {
            test::OcpTestProblem::get_bounds(lower, upper, k);
            if (get_ng_ineq(k) > 0)
            {
                lower[0] *= factor_;
                upper[0] *= factor_;
                lower[1] *= factor_;
            }
            return 0;
        }

    private:
        const Scalar factor_;
    };
} // namespace

TEST(NlpOcpSoftTest, Dims)
{
    auto ocp = std::make_shared<test::OcpTestProblem>();
    auto nlp_hard = std::make_shared<NlpOcp>(ocp);
    NlpOcpSoft nlp(nlp_hard, soften_all(*ocp, 1., 1.));
    ProblemInfo<OcpSoftType> info(nlp.problem_dims());
    const Index K = ocp->get_horizon_length();
    // row 0 has two finite bounds, row 1 only a lower bound
    EXPECT_EQ(info.number_of_soft_slack_variables, 3 * (K - 1));
    EXPECT_EQ(nlp.nlp_dims().number_of_ineq_constraints,
              nlp_hard->nlp_dims().number_of_ineq_constraints + 3 * (K - 1));
    EXPECT_EQ(info.number_of_slack_variables, info.number_of_g_eq_slack + 3 * (K - 1));
    const Index o = info.offset_g_eq_slack;
    EXPECT_EQ(info.soft_slack_row[0], o + 0);
    EXPECT_EQ(info.soft_slack_sign[0], 1.);
    EXPECT_EQ(info.soft_slack_row[1], o + 0);
    EXPECT_EQ(info.soft_slack_sign[1], -1.);
    EXPECT_EQ(info.soft_slack_row[2], o + 1);
    EXPECT_EQ(info.soft_slack_sign[2], 1.);
    EXPECT_EQ(info.soft_slack_row[3], o + info.base.offsets_slack[1]);
}

// No soft rows: same iterates as the OCP.
TEST(NlpOcpSoftTest, NoSoftRows)
{
    auto ocp = std::make_shared<TightOcp>(feasible_factor);
    Solution hard = solve_hard(ocp, *ocp);
    Solution soft =
        solve_soft(ocp, std::vector<SoftConstraint>());
    ASSERT_EQ(hard.ret, IpSolverReturnFlag::Success);
    ASSERT_EQ(soft.ret, IpSolverReturnFlag::Success);
    EXPECT_EQ(hard.iterations, soft.iterations);
    EXPECT_LT(max_diff(hard, soft), 1e-12);
}

// Same solution as the slacks-as-controls formulation, with the constraints violated.
TEST(NlpOcpSoftTest, MatchesExplicitSlacks)
{
    auto ocp = std::make_shared<TightOcp>(infeasible_factor);
    const Scalar Z = 2., z = 0.5;
    Solution soft = solve_soft(ocp, soften_all(*ocp, Z, z));
    Solution ref = solve_hard(std::make_shared<ExplicitSlackOcp>(ocp, Z, z), *ocp);
    ASSERT_EQ(soft.ret, IpSolverReturnFlag::Success);
    // the reference is harder for the solver, it may stop at an acceptable point
    ASSERT_TRUE(ref.ret == IpSolverReturnFlag::Success ||
                ref.ret == IpSolverReturnFlag::StopAtAcceptablePoint);
    EXPECT_LT(max_diff(soft, ref), 1e-5);
    EXPECT_NEAR(soft.obj, ref.obj, 1e-6 * std::max(1., std::abs(ref.obj)));
    // the soft constraints are violated at the solution
    Scalar viol = 0.;
    for (Index k = 0; k < ocp->get_horizon_length(); k++)
    {
        if (ocp->get_ng_ineq(k) == 0)
            continue;
        Scalar L[2], U[2];
        ocp->get_bounds(L, U, k);
        viol = std::max({viol, L[0] - soft.u[k][0], soft.u[k][0] - U[0], L[1] - soft.u[k][1]});
    }
    EXPECT_GT(viol, 1e-2);
}

// A large linear weight makes the penalty exact: same solution as the hard problem.
TEST(NlpOcpSoftTest, ExactPenalty)
{
    auto ocp = std::make_shared<TightOcp>(feasible_factor);
    Solution hard = solve_hard(ocp, *ocp);
    Solution soft = solve_soft(ocp, soften_all(*ocp, 0., 1e3));
    ASSERT_EQ(hard.ret, IpSolverReturnFlag::Success);
    ASSERT_EQ(soft.ret, IpSolverReturnFlag::Success);
    EXPECT_LT(max_diff(hard, soft), 1e-5);
    // some bounds are active at the solution
    Scalar dist = inf;
    for (Index k = 0; k < ocp->get_horizon_length(); k++)
    {
        if (ocp->get_ng_ineq(k) == 0)
            continue;
        Scalar L[2], U[2];
        ocp->get_bounds(L, U, k);
        dist = std::min({dist, hard.u[k][0] - L[0], U[0] - hard.u[k][0], hard.u[k][1] - L[1]});
    }
    EXPECT_LT(dist, 1e-6);
}

// The hard problem is infeasible, the soft one is solved.
TEST(NlpOcpSoftTest, InfeasibleHardProblem)
{
    auto ocp = std::make_shared<TightOcp>(infeasible_factor);
    Solution hard = solve_hard(ocp, *ocp);
    Solution soft = solve_soft(ocp, soften_all(*ocp, 0., 1e3));
    EXPECT_NE(hard.ret, IpSolverReturnFlag::Success);
    EXPECT_EQ(soft.ret, IpSolverReturnFlag::Success);
}
