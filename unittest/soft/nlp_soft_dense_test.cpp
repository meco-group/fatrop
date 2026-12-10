//
// Copyright (c) Lander Vanroye, KU Leuven
//
#include "../dense/dense_test_problem.hpp"
#include "fatrop/ip_algorithm/ip_alg_builder.hpp"
#include "fatrop/ip_algorithm/ip_algorithm.hpp"
#include "fatrop/ip_algorithm/ip_data.hpp"
#include "fatrop/fatrop.hpp"
#include <gtest/gtest.h>

using namespace fatrop;

namespace
{
    // The dense test problem with lower bound 0.3 on x1, which is then active.
    class ActiveBoundProblem : public test::DenseTestProblem
    {
    public:
        Index get_bounds(Scalar *lower, Scalar *upper) const override
        {
            test::DenseTestProblem::get_bounds(lower, upper);
            lower[1] = 0.3;
            return 0;
        }
    };

    template <typename ProblemType>
    std::vector<Scalar> solve(const std::shared_ptr<Nlp<ProblemType>> &nlp)
    {
        IpAlgBuilder<ProblemType> builder(nlp);
        std::shared_ptr<IpAlgorithm<ProblemType>> alg = builder.build();
        EXPECT_EQ(alg->optimize(), IpSolverReturnFlag::Success);
        const VecRealView x = builder.get_ipdata()->current_iterate().primal_x();
        std::vector<Scalar> res(x.m());
        for (Index i = 0; i < x.m(); i++)
            res[i] = x(i);
        return res;
    }

    std::vector<Scalar> solve_soft(Scalar Z, Scalar z)
    {
        auto nlp = std::make_shared<NlpDense>(std::make_shared<ActiveBoundProblem>());
        // inequality row 1 is x1 in [0.3, 0.5]
        return solve<DenseSoftType>(
            std::make_shared<NlpDenseSoft>(nlp, std::vector<SoftConstraint>{{1, Z, Z, z, z}}));
    }
} // namespace

// Linear penalty z on the violation 0.3 - x1. Stationarity with the multiplier lam of
// sum(x) = 1 (and x0 = x3) gives x1 = 1 + (lam + z) / 2, lam = -(3 + z / 2) / (4/5 + 1/2 + 1/3).
TEST(DenseNlpSoftTest, LinearPenalty)
{
    const Scalar z = 0.5;
    const Scalar lam = -(3. + z / 2.) / (0.8 + 0.5 + 1. / 3.);
    std::vector<Scalar> x = solve_soft(0., z);
    EXPECT_NEAR(x[1], 1. + (lam + z) / 2., 1e-6);
    EXPECT_NEAR(x[0], 1. + 2. * lam / 5., 1e-6);
    EXPECT_NEAR(x[2], 1. + lam / 3., 1e-6);
    EXPECT_LT(x[1], 0.3 - 1e-2);
}

// A large linear weight makes the penalty exact.
TEST(DenseNlpSoftTest, ExactPenalty)
{
    std::vector<Scalar> hard =
        solve<DenseType>(std::make_shared<NlpDense>(std::make_shared<ActiveBoundProblem>()));
    std::vector<Scalar> soft = solve_soft(0., 1e2);
    EXPECT_NEAR(hard[1], 0.3, 1e-6);
    for (size_t i = 0; i < hard.size(); i++)
        EXPECT_NEAR(soft[i], hard[i], 1e-6);
}
