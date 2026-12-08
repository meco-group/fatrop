//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_nlp_soft_hpp__
#define __fatrop_soft_nlp_soft_hpp__

#include "fatrop/context/context.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/nlp/dims.hpp"
#include "fatrop/nlp/nlp.hpp"
#include "fatrop/soft/dims.hpp"
#include "fatrop/soft/fwd.hpp"
#include "fatrop/soft/problem_info.hpp"
#include <memory>
#include <vector>

namespace fatrop
{
    /**
     * @brief A soft inequality constraint.
     *
     * Inequality row @c row (counted over all inequality rows of the problem) L <= g <= U is
     * relaxed to
     *
     *     L - s_l <= g <= U + s_u,   s_l >= 0,   s_u >= 0,
     *
     * and 0.5 Zl s_l^2 + zl s_l + 0.5 Zu s_u^2 + zu s_u is added to the objective. With a large
     * enough linear weight the penalty is exact: the constraint holds whenever the hard problem
     * is feasible.
     */
    struct SoftConstraint
    {
        Index row;
        Scalar Zl;
        Scalar Zu;
        Scalar zl;
        Scalar zu;
    };

    /**
     * @brief Makes selected inequality constraints of an NLP soft.
     *
     * Layer on top of an @c Nlp<Base>, like IpNlpResto for the restoration phase: one slack t
     * per softened bound is appended to the slack vector, and a softened row reads
     * g_i(x) - s_i + t_l - t_u = 0 with s_i in [L_i, U_i] and t_l, t_u >= 0. A slack is only
     * introduced for a bound that is finite when the adapter is constructed. The quadratic
     * slack cost is passed as primal damping.
     *
     * Solve it with IpAlgBuilder<SoftType<Base>>. PdSolverOrig<SoftType<Base>> eliminates the
     * slacks and calls PdSolverOrig<Base>, so the cost of a step is that of the base problem.
     */
    template <typename Base> class NlpSoft : public Nlp<SoftType<Base>>
    {
        typedef std::shared_ptr<Nlp<Base>> NlpSp;
        typedef ProblemInfo<SoftType<Base>> Info;

    public:
        NlpSoft(const NlpSp &nlp, const std::vector<SoftConstraint> &soft);

        const NlpDims &nlp_dims() const override { return nlp_dims_; }
        const ProblemDims<SoftType<Base>> &problem_dims() const override { return dims_; }
        Index eval_lag_hess(const Info &info, const Scalar objective_scale,
                            const VecRealView &primal_x, const VecRealView &primal_s,
                            const VecRealView &lam, Hessian<SoftType<Base>> &hess) override;
        Index eval_constr_jac(const Info &info, const VecRealView &primal_x,
                              const VecRealView &primal_s, Jacobian<SoftType<Base>> &jac) override;
        Index eval_derivatives(const Info &info, const Scalar objective_scale,
                               const VecRealView &primal_x, const VecRealView &primal_s,
                               const VecRealView &lam, VecRealView &grad_x, VecRealView &grad_s,
                               Jacobian<SoftType<Base>> &jac,
                               Hessian<SoftType<Base>> &hess) override;
        Index eval_constraint_violation(const Info &info, const VecRealView &primal_x,
                                        const VecRealView &primal_s, VecRealView &res) override;
        Index eval_objective_gradient(const Info &info, const Scalar objective_scale,
                                      const VecRealView &primal_x, const VecRealView &primal_s,
                                      VecRealView &grad_x, VecRealView &grad_s) override;
        Index eval_objective(const Info &info, const Scalar objective_scale,
                             const VecRealView &primal_x, const VecRealView &primal_s,
                             Scalar &res) override;
        Index get_bounds(const Info &info, VecRealView &lower_bounds,
                         VecRealView &upper_bounds) override;
        Index get_initial_primal(const Info &info, VecRealView &primal_x) override;
        void get_primal_damping(const Info &info, VecRealView &damping) override;
        void apply_jacobian_s_transpose(const Info &info, const VecRealView &multipliers,
                                        const Scalar alpha, const VecRealView &y,
                                        VecRealView &out) override;
        void apply_retraction(const Info &info, const VecRealView &primal_x,
                              const VecRealView &delta_primal_x, const Scalar alpha,
                              VecRealView &primal_x_next) override;

    private:
        void eval_slack_gradient(const Info &info, const Scalar objective_scale,
                                 const VecRealView &primal_s, VecRealView &grad_s) const;
        static ProblemDims<SoftType<Base>> soft_dims(const NlpSp &nlp,
                                                     const std::vector<SoftConstraint> &soft);

        const NlpSp nlp_;
        const ProblemDims<SoftType<Base>> dims_;
        NlpDims nlp_dims_;
        // quadratic and linear weight of each soft slack
        VecRealAllocated Z_;
        VecRealAllocated z_;
    };

    typedef NlpSoft<OcpType> NlpOcpSoft;
    typedef NlpSoft<DenseType> NlpDenseSoft;
} // namespace fatrop

#endif // __fatrop_soft_nlp_soft_hpp__
