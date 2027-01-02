//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_aug_system_solver_hpp__
#define __fatrop_soft_aug_system_solver_hpp__

#include "fatrop/soft/fwd.hpp"
#include "fatrop/soft/problem_info.hpp"

namespace fatrop
{
    /**
     * @brief Augmented system solver of a problem with soft constraints.
     *
     * After the soft slacks are eliminated, the augmented system is the one of the base
     * problem.
     */
    template <typename Base> class AugSystemSolver<SoftType<Base>> : public AugSystemSolver<Base>
    {
    public:
        AugSystemSolver(const ProblemInfo<SoftType<Base>> &info) : AugSystemSolver<Base>(info.base)
        {
        }
    };
} // namespace fatrop

#endif // __fatrop_soft_aug_system_solver_hpp__
