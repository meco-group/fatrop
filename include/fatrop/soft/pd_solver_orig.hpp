//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_pd_solver_orig_hpp__
#define __fatrop_soft_pd_solver_orig_hpp__

#include "fatrop/ip_algorithm/pd_solver_orig.hpp"
#include "fatrop/linear_algebra/fwd.hpp"
#include "fatrop/linear_algebra/linear_solver.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/soft/fwd.hpp"
#include "fatrop/soft/pd_system_orig.hpp"
#include <memory>

namespace fatrop
{
    /**
     * @brief Primal-dual solver of a problem with soft constraints.
     *
     * Eliminates the soft slacks and their bound multipliers. This only adds to D_e and g of the
     * constraints they relax, so what remains is the primal-dual system of the base problem,
     * which PdSolverOrig<Base> solves in place.
     */
    template <typename Base>
    class PdSolverOrig<SoftType<Base>>
        : public LinearSolver<PdSolverOrig<SoftType<Base>>, PdSystemType<SoftType<Base>>>
    {
    public:
        PdSolverOrig(const ProblemInfo<SoftType<Base>> &info,
                     const std::shared_ptr<AugSystemSolver<SoftType<Base>>> &aug_system_solver);
        LinsolReturnFlag solve_once_impl(LinearSystem<PdSystemType<SoftType<Base>>> &ls,
                                         VecRealView &x);
        void reduce(LinearSystem<PdSystemType<SoftType<Base>>> &ls);
        void dereduce(LinearSystem<PdSystemType<SoftType<Base>>> &ls, VecRealView &x);
        void solve_rhs_impl(LinearSystem<PdSystemType<SoftType<Base>>> &ls, VecRealView &x);

    private:
        const std::shared_ptr<PdSolverOrig<Base>> base_solver_;
        VecRealAllocated sigma_inverse_;
        VecRealAllocated ss_;
        VecRealAllocated D_e_base_;
        VecRealAllocated rhs_g_base_;
    };
} // namespace fatrop

#endif // __fatrop_soft_pd_solver_orig_hpp__
