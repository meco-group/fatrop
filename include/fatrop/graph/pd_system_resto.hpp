//
// Copyright (c) 2026 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_graph_pd_system_resto_hpp__
#define __fatrop_graph_pd_system_resto_hpp__

#include "fatrop/context/context.hpp"
#include "fatrop/graph/fwd.hpp"
#include "fatrop/graph/problem_type.hpp"
#include "fatrop/ip_algorithm/pd_system_resto.hpp"
#include "fatrop/resto/fwd.hpp"
#include "fatrop/linear_algebra/fwd.hpp"
#include "fatrop/linear_algebra/vector.hpp"

namespace fatrop
{
    /**
     * @brief Primal-Dual system for the restoration phase of a graph problem.
     *
     * Layout matches the dense restoration system exactly. Graph problems
     * have no path-equality block (@c info.dims.ng == 0) so the @c mult_eq
     * slice has size zero and the corresponding branches collapse; the
     * inequality-driven slack-equality constraints still drive the
     * @c (p, n) slacks used by the restoration objective.
     */
    template <> class LinearSystem<PdSystemResto<GraphProblem>>
    {
        friend class PdSolverResto<GraphProblem>;

    public:
        LinearSystem(const ProblemInfo<RestoType<GraphProblem>> &info,
                     Jacobian<RestoType<GraphProblem>> &jac, Hessian<RestoType<GraphProblem>> &hess,
                     const VecRealView &D_x, bool De_is_zero, const VecRealView &D_e,
                     const VecRealView &Sl_i, const VecRealView &Su_i, const VecRealView &Zl_i,
                     const VecRealView &Zu_i, VecRealView &rhs_f_x, VecRealView &rhs_f_s,
                     VecRealView &rhs_g, VecRealView &rhs_cl, VecRealView &rhs_cu);

        Index m() const { return m_; }
        static Index m(const ProblemInfo<RestoType<GraphProblem>> &info);

        void get_rhs(VecRealView &out);
        void set_rhs(const VecRealView &in);
        void apply_on_right(const VecRealView &x, Scalar alpha, const VecRealView &y,
                            VecRealView &out);

    private:
        const ProblemInfo<RestoType<GraphProblem>> &info_;
        const Index m_;
        Jacobian<RestoType<GraphProblem>> &jac_;
        Hessian<RestoType<GraphProblem>> &hess_;
        const VecRealView D_x_;
        bool De_is_zero_;
        const VecRealView D_e_;
        const VecRealView Sl_i_;
        const VecRealView Su_i_;
        const VecRealView Zl_i_;
        const VecRealView Zu_i_;
        VecRealView rhs_f_x_;
        VecRealView rhs_f_s_;
        VecRealView rhs_g_;
        VecRealView rhs_cl_;
        VecRealView rhs_cu_;
    };
} // namespace fatrop

#endif // __fatrop_graph_pd_system_resto_hpp__
