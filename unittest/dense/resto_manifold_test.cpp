//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//
// The restoration phase does not support problems on manifolds (primal size != tangent size).
// An infeasible problem on the unit circle must stop instead of running it.
//
// The restoration NLP evaluates the original problem with objective_scale 0, the normal
// algorithm never does, so counting those evaluations tells whether restoration ran.

#include "fatrop/dense/dense_abstract.hpp"
#include "fatrop/dense/nlp_dense.hpp"
#include "fatrop/fatrop.hpp"
#include <cmath>
#include <gtest/gtest.h>
#include <memory>

using namespace fatrop;

namespace
{
    /**
     * min 0 s.t. cos(theta) - 2 = 0, which is infeasible.
     *
     * Euclidean: x = theta. On the circle: x = (cos(theta), sin(theta)), with a one-dimensional
     * tangent and a rotation as retraction.
     */
    class InfeasibleCircleProblem : public DenseAbstract
    {
    public:
        explicit InfeasibleCircleProblem(bool on_circle) : on_circle_(on_circle) {}

        /// Number of evaluations made by the restoration phase
        Index resto_evaluations = 0;

        Index get_nx() const override { return on_circle_ ? 2 : 1; }
        Index get_nx_tangent() const override { return 1; }
        Index get_ng() const override { return 1; }
        Index get_ng_ineq() const override { return 0; }

        Index eval_Hh(const Scalar *, const Scalar *x, const Scalar *lam, MAT *res) override
        {
            blasfeo_matel_wrap(res, 0, 0) = -lam[0] * c(x);
            blasfeo_matel_wrap(res, 1, 0) = 0.;
            return 0;
        }
        Index eval_Ggt(const Scalar *x, MAT *res) override
        {
            blasfeo_matel_wrap(res, 0, 0) = -s(x);
            blasfeo_matel_wrap(res, 1, 0) = c(x) - 2.;
            return 0;
        }
        Index eval_Ggt_ineq(const Scalar *, MAT *) override { return 0; }
        Index eval_g(const Scalar *x, Scalar *res) override
        {
            res[0] = c(x) - 2.;
            return 0;
        }
        Index eval_gineq(const Scalar *, Scalar *) override { return 0; }
        Index eval_grad(const Scalar *objective_scale, const Scalar *, Scalar *res) override
        {
            if (*objective_scale == 0.)
                ++resto_evaluations;
            res[0] = 0.;
            return 0;
        }
        Index eval_f(const Scalar *, const Scalar *, Scalar *res) override
        {
            *res = 0.;
            return 0;
        }
        Index get_bounds(Scalar *, Scalar *) const override { return 0; }
        Index get_initial(Scalar *x) const override
        {
            const Scalar theta = 0.3;
            if (on_circle_)
            {
                x[0] = std::cos(theta);
                x[1] = std::sin(theta);
            }
            else
                x[0] = theta;
            return 0;
        }
        void apply_retraction(const Scalar *x, const Scalar *delta_x, const Scalar alpha,
                              Scalar *x_next) override
        {
            if (!on_circle_)
            {
                x_next[0] = x[0] + alpha * delta_x[0];
                return;
            }
            const Scalar a = alpha * delta_x[0];
            x_next[0] = std::cos(a) * x[0] - std::sin(a) * x[1];
            x_next[1] = std::sin(a) * x[0] + std::cos(a) * x[1];
        }

    private:
        Scalar c(const Scalar *x) const { return on_circle_ ? x[0] : std::cos(x[0]); }
        Scalar s(const Scalar *x) const { return on_circle_ ? x[1] : std::sin(x[0]); }
        bool on_circle_;
    };

    /// Solve and return the number of evaluations made by the restoration phase.
    Index solve(bool on_circle, IpSolverReturnFlag &ret)
    {
        auto problem = std::make_shared<InfeasibleCircleProblem>(on_circle);
        OptionRegistry options;
        IpAlgBuilder<DenseType> builder(std::make_shared<NlpDense>(problem));
        auto alg = builder.with_options_registry(&options).build();
        ret = alg->optimize();
        return problem->resto_evaluations;
    }
} // namespace

// The Euclidean problem needs the restoration phase.
TEST(RestoManifoldTest, EuclideanProblemRunsRestoration)
{
    IpSolverReturnFlag ret;
    EXPECT_GT(solve(false, ret), 0);
    EXPECT_NE(ret, IpSolverReturnFlag::Success);
}

// The same problem on the circle reaches the restoration phase, which refuses to run.
TEST(RestoManifoldTest, ManifoldProblemSkipsRestoration)
{
    IpSolverReturnFlag ret;
    EXPECT_EQ(solve(true, ret), 0);
    EXPECT_EQ(ret, IpSolverReturnFlag::LineSearchFailed);
}
