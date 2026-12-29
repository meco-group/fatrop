//
// Copyright (c) Lander Vanroye, KU Leuven.
//
// A function that cannot be evaluated ends the solve with IpSolverReturnFlag::EvaluationError and
// does not affect the next solve. The line search only rejects such a trial point.
//

#include "fatrop/dense/dense_abstract.hpp"
#include "fatrop/dense/nlp_dense.hpp"
#include "fatrop/fatrop.hpp"
#include <cmath>
#include <functional>
#include <gtest/gtest.h>
#include <limits>
#include <memory>
#include <string>
#include <vector>

using namespace fatrop;

namespace
{
    enum class Function
    {
        Objective,
        Gradient,
        Constraint,
        Jacobian,
        Hessian
    };

    enum Constraint
    {
        None,
        Feasible,
        Infeasible
    };

    /// min 1/2 x^2 from x = 1, optionally s.t. sin(x) = 0 or the infeasible cos(x) = 2.
    class Problem : public DenseAbstract
    {
    public:
        explicit Problem(Constraint constraint) : constraint_(constraint) {}

        Index get_nx() const override { return 1; }
        Index get_ng() const override { return constraint_ == None ? 0 : 1; }
        Index get_ng_ineq() const override { return 0; }

        Index eval_Hh(const Scalar *objective_scale, const Scalar *x, const Scalar *lam,
                      MAT *res) override
        {
            const Scalar g_xx = constraint_ == Feasible ? -std::sin(x[0]) : -std::cos(x[0]);
            blasfeo_matel_wrap(res, 0, 0) =
                *objective_scale + (constraint_ == None ? 0. : lam[0] * g_xx);
            blasfeo_matel_wrap(res, 1, 0) = *objective_scale * x[0];
            return 0;
        }
        Index eval_Ggt(const Scalar *x, MAT *res) override
        {
            if (constraint_ == None)
                return 0;
            blasfeo_matel_wrap(res, 0, 0) =
                constraint_ == Feasible ? std::cos(x[0]) : -std::sin(x[0]);
            Scalar g;
            eval_g(x, &g);
            blasfeo_matel_wrap(res, 1, 0) = g;
            return 0;
        }
        Index eval_Ggt_ineq(const Scalar *, MAT *) override { return 0; }
        Index eval_g(const Scalar *x, Scalar *res) override
        {
            if (constraint_ != None)
                res[0] = constraint_ == Feasible ? std::sin(x[0]) : std::cos(x[0]) - 2.;
            return 0;
        }
        Index eval_gineq(const Scalar *, Scalar *) override { return 0; }
        Index eval_grad(const Scalar *objective_scale, const Scalar *x, Scalar *res) override
        {
            res[0] = *objective_scale * x[0];
            return 0;
        }
        Index eval_f(const Scalar *objective_scale, const Scalar *x, Scalar *res) override
        {
            *res = *objective_scale * 0.5 * x[0] * x[0];
            return 0;
        }
        Index get_bounds(Scalar *, Scalar *) const override { return 0; }
        Index get_initial(Scalar *x) const override
        {
            x[0] = 1.;
            return 0;
        }

    private:
        Constraint constraint_;
    };

    /// A constraint function or its Jacobian fails, in a problem that also has x >= -1.
    class FailingConstraintProblem : public Problem
    {
    public:
        explicit FailingConstraintProblem(const std::string &function)
            : Problem(Feasible), function_(function)
        {
        }

        Index get_ng_ineq() const override { return 1; }
        Index eval_Ggt(const Scalar *x, MAT *res) override
        {
            Problem::eval_Ggt(x, res);
            return function_ == "eval_Ggt";
        }
        Index eval_Ggt_ineq(const Scalar *x, MAT *res) override
        {
            blasfeo_matel_wrap(res, 0, 0) = 1.;
            blasfeo_matel_wrap(res, 1, 0) = x[0];
            return function_ == "eval_Ggt_ineq";
        }
        Index eval_g(const Scalar *x, Scalar *res) override
        {
            Problem::eval_g(x, res);
            return function_ == "eval_g";
        }
        Index eval_gineq(const Scalar *x, Scalar *res) override
        {
            res[0] = x[0];
            return function_ == "eval_gineq";
        }
        Index get_bounds(Scalar *lower, Scalar *upper) const override
        {
            lower[0] = -1.;
            upper[0] = std::numeric_limits<Scalar>::infinity();
            return 0;
        }

    private:
        std::string function_;
    };

    class FailingNlp : public NlpDense
    {
    public:
        explicit FailingNlp(Constraint constraint) : NlpDense(std::make_shared<Problem>(constraint))
        {
        }

        /// Whether a function fails, given the objective scale (0 in the restoration phase) and x
        std::function<bool(Function, Scalar, Scalar)> fails = [](Function, Scalar, Scalar)
        { return false; };
        /// The objective is infinite away from the initial point, without a failure
        bool infinite_objective = false;

        Index eval_lag_hess(const ProblemInfo<DenseType> &info, const Scalar objective_scale,
                            const VecRealView &primal_x, const VecRealView &primal_s,
                            const VecRealView &lam, Hessian<DenseType> &hess) override
        {
            NlpDense::eval_lag_hess(info, objective_scale, primal_x, primal_s, lam, hess);
            return fails(Function::Hessian, objective_scale, primal_x(0));
        }
        Index eval_constr_jac(const ProblemInfo<DenseType> &info, const VecRealView &primal_x,
                              const VecRealView &primal_s, Jacobian<DenseType> &jac) override
        {
            NlpDense::eval_constr_jac(info, primal_x, primal_s, jac);
            return fails(Function::Jacobian, 1., primal_x(0));
        }
        Index eval_constraint_violation(const ProblemInfo<DenseType> &info,
                                        const VecRealView &primal_x, const VecRealView &primal_s,
                                        VecRealView &res) override
        {
            NlpDense::eval_constraint_violation(info, primal_x, primal_s, res);
            return fails(Function::Constraint, 1., primal_x(0));
        }
        Index eval_objective_gradient(const ProblemInfo<DenseType> &info,
                                      const Scalar objective_scale, const VecRealView &primal_x,
                                      const VecRealView &primal_s, VecRealView &grad_x,
                                      VecRealView &grad_s) override
        {
            NlpDense::eval_objective_gradient(info, objective_scale, primal_x, primal_s, grad_x,
                                              grad_s);
            return fails(Function::Gradient, objective_scale, primal_x(0));
        }
        Index eval_objective(const ProblemInfo<DenseType> &info, const Scalar objective_scale,
                             const VecRealView &primal_x, const VecRealView &primal_s,
                             Scalar &res) override
        {
            NlpDense::eval_objective(info, objective_scale, primal_x, primal_s, res);
            if (infinite_objective && primal_x(0) != 1.)
                res = std::numeric_limits<Scalar>::infinity();
            return fails(Function::Objective, objective_scale, primal_x(0));
        }
    };

    const std::vector<Function> all_functions = {Function::Objective, Function::Gradient,
                                                 Function::Constraint, Function::Jacobian,
                                                 Function::Hessian};

    auto build(const std::shared_ptr<Nlp<DenseType>> &nlp)
    {
        OptionRegistry options;
        IpAlgBuilder<DenseType> builder(nlp);
        return builder.with_options_registry(&options).build();
    }
} // namespace

TEST(EvaluationErrorTest, AtTheInitialPoint)
{
    // without output, other parts of the algorithm are the first to evaluate a function
    for (PrintLevel level : {PrintLevel::None, PrintLevel::Iterations})
        for (auto constraint : {None, Feasible})
            for (Function function : all_functions)
            {
                PrintLevelManager::set_print_level(level);
                auto nlp = std::make_shared<FailingNlp>(constraint);
                nlp->fails = [function](Function f, Scalar, Scalar) { return f == function; };
                EXPECT_EQ(build(nlp)->optimize(), IpSolverReturnFlag::EvaluationError)
                    << "function " << int(function) << ", constraint " << constraint;
            }
}

TEST(EvaluationErrorTest, InAConstraintFunctionOfTheUser)
{
    auto solve = [](const std::string &failing_function)
    {
        return build(std::make_shared<NlpDense>(
                         std::make_shared<FailingConstraintProblem>(failing_function)))
            ->optimize();
    };
    EXPECT_NE(solve("none"), IpSolverReturnFlag::EvaluationError);
    for (const char *function : {"eval_g", "eval_gineq", "eval_Ggt", "eval_Ggt_ineq"})
        EXPECT_EQ(solve(function), IpSolverReturnFlag::EvaluationError) << function;
}

TEST(EvaluationErrorTest, AfterAStepAndTheNextSolveSucceeds)
{
    for (auto constraint : {None, Feasible})
        for (Function function : all_functions)
        {
            // the line search evaluates these two before it accepts a step
            if (function == Function::Objective || function == Function::Constraint)
                continue;
            auto nlp = std::make_shared<FailingNlp>(constraint);
            nlp->fails = [function](Function f, Scalar, Scalar x)
            { return f == function && x != 1.; };
            auto alg = build(nlp);
            EXPECT_EQ(alg->optimize(), IpSolverReturnFlag::EvaluationError)
                << "function " << int(function) << ", constraint " << constraint;

            nlp->fails = [](Function, Scalar, Scalar) { return false; };
            EXPECT_EQ(alg->optimize(), IpSolverReturnFlag::Success);
            EXPECT_NEAR(alg->solution_primal()(0), 0., 1e-6);
        }
}

TEST(EvaluationErrorTest, TheLineSearchRejectsATrialPoint)
{
    for (Function function : {Function::Objective, Function::Constraint})
    {
        auto nlp = std::make_shared<FailingNlp>(Feasible);
        bool failed = false;
        nlp->fails = [function, &failed](Function f, Scalar, Scalar x)
        {
            if (f != function || x == 1. || failed)
                return false;
            failed = true;
            return true;
        };
        auto alg = build(nlp);
        EXPECT_EQ(alg->optimize(), IpSolverReturnFlag::Success);
        EXPECT_TRUE(failed);
        EXPECT_NEAR(alg->solution_primal()(0), 0., 1e-6);
    }
}

// No trial point is accepted, so the line search ends with a soft restoration step.
TEST(EvaluationErrorTest, InTheSoftRestorationStep)
{
    auto nlp = std::make_shared<FailingNlp>(None);
    nlp->fails = [](Function f, Scalar, Scalar x)
    { return f == Function::Objective && x != 1.; };
    auto alg = build(nlp);
    EXPECT_EQ(alg->optimize(), IpSolverReturnFlag::EvaluationError);
    EXPECT_EQ(alg->solution_primal()(0), 1.);

    nlp->infinite_objective = true;
    nlp->fails = [](Function f, Scalar, Scalar x)
    { return f == Function::Gradient && x != 1.; };
    EXPECT_EQ(alg->optimize(), IpSolverReturnFlag::EvaluationError);
    EXPECT_EQ(alg->solution_primal()(0), 1.);
}

TEST(EvaluationErrorTest, InTheRestorationPhase)
{
    for (Function function : {Function::Gradient, Function::Hessian})
    {
        auto nlp = std::make_shared<FailingNlp>(Infeasible);
        bool failed = false;
        nlp->fails = [function, &failed](Function f, Scalar objective_scale, Scalar)
        { return f == function && objective_scale == 0. && (failed = true); };
        EXPECT_EQ(build(nlp)->optimize(), IpSolverReturnFlag::EvaluationError);
        EXPECT_TRUE(failed);
    }
}

// The restoration phase evaluates the original objective only for the output and to check whether
// it can return.
TEST(EvaluationErrorTest, TheRestorationPhaseContinuesWithoutTheOriginalObjective)
{
    auto nlp = std::make_shared<FailingNlp>(Infeasible);
    const IpSolverReturnFlag expected = build(nlp)->optimize();
    EXPECT_NE(expected, IpSolverReturnFlag::EvaluationError);

    bool in_restoration = false, failed = false;
    nlp->fails = [&](Function f, Scalar objective_scale, Scalar)
    {
        in_restoration = in_restoration || objective_scale == 0.;
        return in_restoration && f == Function::Objective && (failed = true);
    };
    EXPECT_EQ(build(nlp)->optimize(), expected);
    EXPECT_TRUE(failed);
}

TEST(EvaluationErrorTest, InTheQpSolver)
{
    for (auto constraint : {None, Feasible})
        for (Function function : all_functions)
            for (bool initial_point : {true, false})
            {
                auto nlp = std::make_shared<FailingNlp>(constraint);
                nlp->fails = [&](Function f, Scalar, Scalar x)
                { return f == function && (initial_point || x != 1.); };
                OptionRegistry options;
                MehrotraQpBuilder<DenseType> builder(nlp);
                const IpSolverReturnFlag ret =
                    builder.with_options_registry(&options).build()->optimize();
                // the objective is only printed, and without constraints one step is enough
                const bool unused = function == Function::Objective ||
                                    (function == Function::Hessian && !initial_point &&
                                     constraint == None);
                EXPECT_EQ(ret, unused ? IpSolverReturnFlag::Success
                                      : IpSolverReturnFlag::EvaluationError)
                    << "function " << int(function) << ", constraint " << constraint;
            }
}
