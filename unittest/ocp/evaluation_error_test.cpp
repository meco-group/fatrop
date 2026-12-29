//
// Copyright (c) Lander Vanroye, KU Leuven.
//
// A function of an OcpAbstract that cannot be evaluated ends the solve with
// IpSolverReturnFlag::EvaluationError.
//

#include "fatrop/fatrop.hpp"
#include "fatrop/ocp/nlp_ocp.hpp"
#include "ocp_test_probem.hpp"
#include <gtest/gtest.h>
#include <memory>
#include <string>

using namespace fatrop;

namespace
{
    /// One function fails, only at the last stage that has controls, inequalities and dynamics.
    class FailingOcp : public test::OcpTestProblem
    {
    public:
        explicit FailingOcp(const std::string &function) : function_(function) {}

        Index eval_BAbt(const Scalar *states_kp1, const Scalar *inputs_k, const Scalar *states_k,
                        MAT *res, const Index k) override
        {
            OcpTestProblem::eval_BAbt(states_kp1, inputs_k, states_k, res, k);
            return fails("eval_BAbt", k);
        }
        Index eval_RSQrqt(const Scalar *objective_scale, const Scalar *inputs_k,
                          const Scalar *states_k, const Scalar *lam_dyn_k, const Scalar *lam_eq_k,
                          const Scalar *lam_eq_ineq_k, MAT *res, const Index k) override
        {
            OcpTestProblem::eval_RSQrqt(objective_scale, inputs_k, states_k, lam_dyn_k, lam_eq_k,
                                        lam_eq_ineq_k, res, k);
            return fails("eval_RSQrqt", k);
        }
        Index eval_Ggt(const Scalar *inputs_k, const Scalar *states_k, MAT *res,
                       const Index k) override
        {
            OcpTestProblem::eval_Ggt(inputs_k, states_k, res, k);
            return fails("eval_Ggt", k);
        }
        Index eval_Ggt_ineq(const Scalar *inputs_k, const Scalar *states_k, MAT *res,
                            const Index k) override
        {
            OcpTestProblem::eval_Ggt_ineq(inputs_k, states_k, res, k);
            return fails("eval_Ggt_ineq", k);
        }
        Index eval_b(const Scalar *states_kp1, const Scalar *inputs_k, const Scalar *states_k,
                     Scalar *res, const Index k) override
        {
            OcpTestProblem::eval_b(states_kp1, inputs_k, states_k, res, k);
            return fails("eval_b", k);
        }
        Index eval_g(const Scalar *inputs_k, const Scalar *states_k, Scalar *res,
                     const Index k) override
        {
            OcpTestProblem::eval_g(inputs_k, states_k, res, k);
            return fails("eval_g", k);
        }
        Index eval_gineq(const Scalar *inputs_k, const Scalar *states_k, Scalar *res,
                         const Index k) override
        {
            OcpTestProblem::eval_gineq(inputs_k, states_k, res, k);
            return fails("eval_gineq", k);
        }
        Index eval_rq(const Scalar *objective_scale, const Scalar *inputs_k,
                      const Scalar *states_k, Scalar *res, const Index k) override
        {
            OcpTestProblem::eval_rq(objective_scale, inputs_k, states_k, res, k);
            return fails("eval_rq", k);
        }
        Index eval_L(const Scalar *objective_scale, const Scalar *inputs_k, const Scalar *states_k,
                     Scalar *res, const Index k) override
        {
            OcpTestProblem::eval_L(objective_scale, inputs_k, states_k, res, k);
            return fails("eval_L", k);
        }

    private:
        Index fails(const std::string &function, const Index k) const
        {
            return function == function_ && k == get_horizon_length() - 2;
        }
        std::string function_;
    };

    IpSolverReturnFlag solve(const std::string &failing_function)
    {
        OptionRegistry options;
        IpAlgBuilder<OcpType> builder(
            std::make_shared<NlpOcp>(std::make_shared<FailingOcp>(failing_function)));
        return builder.with_options_registry(&options).build()->optimize();
    }
} // namespace

TEST(OcpEvaluationErrorTest, EveryFunction)
{
    EXPECT_NE(solve("none"), IpSolverReturnFlag::EvaluationError);
    for (const char *function : {"eval_L", "eval_rq", "eval_b", "eval_g", "eval_gineq", "eval_BAbt",
                                 "eval_Ggt", "eval_Ggt_ineq", "eval_RSQrqt"})
        EXPECT_EQ(solve(function), IpSolverReturnFlag::EvaluationError) << function;
}
