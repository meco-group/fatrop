//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_pd_solver_resto_hpp__
#define __fatrop_soft_pd_solver_resto_hpp__

#include "fatrop/ip_algorithm/pd_solver_resto.hpp"
#include "fatrop/linear_algebra/fwd.hpp"
#include "fatrop/linear_algebra/linear_solver.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/soft/fwd.hpp"
#include "fatrop/soft/pd_system_orig.hpp"
#include "fatrop/soft/pd_system_resto.hpp"
#include <memory>

namespace fatrop
{
    /**
     * @brief Restoration phase solver of a problem with soft constraints.
     *
     * Eliminates the p and n slacks and solves the remaining soft-constraint system in place
     * with PdSolverOrig<SoftType<Base>>.
     */
    template <typename Base>
    class PdSolverResto<SoftType<Base>>
        : public LinearSolver<PdSolverResto<SoftType<Base>>, PdSystemResto<SoftType<Base>>>
    {
    public:
        PdSolverResto(const ProblemInfo<RestoType<SoftType<Base>>> &info,
                      const std::shared_ptr<PdSolverOrig<SoftType<Base>>> &orig_solver);
        LinsolReturnFlag solve_once_impl(LinearSystem<PdSystemResto<SoftType<Base>>> &ls,
                                         VecRealView &x);
        void reduce(LinearSystem<PdSystemResto<SoftType<Base>>> &ls);
        void dereduce(LinearSystem<PdSystemResto<SoftType<Base>>> &ls, VecRealView &x);
        void solve_rhs_impl(LinearSystem<PdSystemResto<SoftType<Base>>> &ls, VecRealView &x);

    private:
        const std::shared_ptr<PdSolverOrig<SoftType<Base>>> orig_solver_;
        VecRealAllocated X_inverse_;
        VecRealAllocated ss_;
        VecRealAllocated D_e_orig_;
        VecRealAllocated rhs_g_orig_;
    };
} // namespace fatrop

#endif // __fatrop_soft_pd_solver_resto_hpp__
