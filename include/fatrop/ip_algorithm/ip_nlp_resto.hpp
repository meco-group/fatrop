//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_ip_algorithm_ip_nlp_resto_hpp__
#define __fatrop_ip_algorithm_ip_nlp_resto_hpp__
#include "fatrop/common/fwd.hpp"
#include "fatrop/context/context.hpp"
#include "fatrop/linear_algebra/fwd.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/nlp/dims.hpp"
#include "fatrop/nlp/fwd.hpp"
#include "fatrop/nlp/nlp.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"
#include <memory>
namespace fatrop
{
    /**
     * @brief Resto NLP formulation for interior point methods.
     *
     * This class wraps the original NLP problem into the restoration problem, a problem of type
     * RestoType<ProblemType>.
     *
     * @tparam ProblemType The type of optimization problem being solved.
     */
    template <typename ProblemType> class IpNlpResto : public Nlp<RestoType<ProblemType>>
    {
        typedef std::shared_ptr<Nlp<ProblemType>> NlpSp;
        typedef ProblemInfo<RestoType<ProblemType>> RestoInfo;
        typedef Jacobian<RestoType<ProblemType>> RestoJacobian;
        typedef Hessian<RestoType<ProblemType>> RestoHessian;

    public:
        /**
         * @brief Construct a new IpNlpResto object.
         *
         * @param nlp Shared pointer to the resto NLP problem.
         */
        IpNlpResto(const NlpSp &nlp);

        /**
         * @brief Get the dimensions of the NLP problem.
         * @return const NlpDims& The dimensions of the NLP problem.
         */
        virtual const NlpDims &nlp_dims() const override;

        /**
         * @brief Get the dimensions of the specific problem type.
         * @return const ProblemDims<RestoType<ProblemType>>& The dimensions of the problem.
         */
        virtual const ProblemDims<RestoType<ProblemType>> &problem_dims() const override;

        /**
         * @brief Evaluate the Hessian of the Lagrangian.
         */
        virtual Index eval_lag_hess(const RestoInfo &info, const Scalar objective_scale,
                                    const VecRealView &primal_x, const VecRealView &primal_s,
                                    const VecRealView &lam, RestoHessian &hess) override;

        /**
         * @brief Evaluate the Jacobian of the constraints.
         */
        virtual Index eval_constr_jac(const RestoInfo &info, const VecRealView &primal_x,
                                      const VecRealView &primal_s, RestoJacobian &jac) override;

        /**
         * @brief Evaluate the objective gradient, constraint Jacobian and Lagrangian Hessian.
         */
        virtual Index eval_derivatives(const RestoInfo &info, const Scalar objective_scale,
                                       const VecRealView &primal_x, const VecRealView &primal_s,
                                       const VecRealView &lam, VecRealView &grad_x,
                                       VecRealView &grad_s, RestoJacobian &jac,
                                       RestoHessian &hess) override;

        /**
         * @brief Evaluate the constraint violation.
         */
        virtual Index eval_constraint_violation(const RestoInfo &info, const VecRealView &primal_x,
                                                const VecRealView &primal_s,
                                                VecRealView &res) override;

        /**
         * @brief Evaluate the gradient of the objective function.
         */
        virtual Index eval_objective_gradient(const RestoInfo &info, const Scalar objective_scale,
                                              const VecRealView &primal_x,
                                              const VecRealView &primal_s, VecRealView &grad_x,
                                              VecRealView &grad_s) override;

        /**
         * @brief Evaluate the objective function.
         */
        virtual Index eval_objective(const RestoInfo &info, const Scalar objective_scale,
                                     const VecRealView &primal_x, const VecRealView &primal_s,
                                     Scalar &res) override;

        /**
         * @brief Get the bounds of the problem.
         */
        virtual Index get_bounds(const RestoInfo &info, VecRealView &lower_bounds,
                                 VecRealView &upper_bounds) override;

        virtual Index get_initial_primal(const RestoInfo &info, VecRealView &primal_x) override;

        virtual void apply_retraction(const RestoInfo &info, const VecRealView &primal_x,
                                      const VecRealView &delta_primal_x, const Scalar alpha,
                                      VecRealView &primal_x_next) override;
        void set_xs_reference(const ProblemInfo<ProblemType> &info, const VecRealView &x_reference,
                              const VecRealView &s_reference);
        void set_zeta(const Scalar zeta) { zeta_ = zeta; };
        void set_rho(const Scalar rho) { rho_ = rho; };
        NlpSp get_orig_nlp() { return nlp_orig_; };

    private:
        /// Add the Hessian of the proximal term to Hx and Hs.
        void add_proximal_hessian(const RestoInfo &info, RestoHessian &hess);

        NlpSp nlp_orig_; ///< Shared pointer to the original NLP problem
        NlpDims dims_;
        ProblemDims<RestoType<ProblemType>> problem_dims_;
        VecRealAllocated x_reference_;
        VecRealAllocated dr_;
        VecRealAllocated proximal_hessian_; ///< zeta D_r^2, the Hessian of the proximal term
        Scalar zeta_ = 1.;
        Scalar rho_ = 1000.;

    public:
        // Register options
        void register_options(OptionRegistry &registry);
    };

} // namespace fatrop

#endif //__fatrop_ip_algorithm_ip_nlp_resto_hpp__
