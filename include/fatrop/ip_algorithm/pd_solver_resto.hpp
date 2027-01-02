//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_ip_algorithm_pd_solver_resto__
#define __fatrop_ip_algorithm_pd_solver_resto__

#include "fatrop/ip_algorithm/pd_system_orig.hpp"
#include "fatrop/ip_algorithm/pd_system_resto.hpp"
#include "fatrop/linear_algebra/linear_solver.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/nlp/fwd.hpp"
#include "fatrop/resto/fwd.hpp"
#include <memory>

namespace fatrop
{
    template <typename ProblemType> class PdSolverOrig;

    /**
     * @brief Primal-dual solver for the restoration phase.
     *
     * Eliminates the p and n slacks of the restoration phase, which turns the system into the
     * primal-dual system of the problem itself with a modified D_e and g, and solves that one
     * in place, on the inner part of the vector [inner, p, n, zl_pn, zu_pn], with
     * PdSolverOrig<ProblemType>.
     *
     * @tparam ProblemType The type of optimization problem being solved.
     */
    template <typename ProblemType>
    class PdSolverResto
        : public LinearSolver<PdSolverResto<ProblemType>, PdSystemResto<ProblemType>>
    {
    public:
        PdSolverResto(const ProblemInfo<RestoType<ProblemType>> &info,
                      const std::shared_ptr<PdSolverOrig<ProblemType>> &orig_solver);
        LinsolReturnFlag solve_once_impl(LinearSystem<PdSystemResto<ProblemType>> &ls,
                                         VecRealView &x);
        void reduce(LinearSystem<PdSystemResto<ProblemType>> &ls);
        void dereduce(LinearSystem<PdSystemResto<ProblemType>> &ls, VecRealView &x);
        void solve_rhs_impl(LinearSystem<PdSystemResto<ProblemType>> &ls, VecRealView &x);

    private:

        const std::shared_ptr<PdSolverOrig<ProblemType>> orig_solver_;
        VecRealAllocated D_e_orig_;
        VecRealAllocated rhs_g_orig_;
        VecRealAllocated X_inverse_; ///< [p; n]
        VecRealAllocated ss_;        ///< [p; n]
    };
} // namespace fatrop

#endif //__fatrop_ip_algorithm_pd_solver_resto__
