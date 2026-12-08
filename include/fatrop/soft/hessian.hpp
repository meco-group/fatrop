//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_hessian_hpp__
#define __fatrop_soft_hessian_hpp__

#include "fatrop/linear_algebra/fwd.hpp"
#include "fatrop/nlp/hessian.hpp"
#include "fatrop/soft/dims.hpp"
#include "fatrop/soft/problem_info.hpp"

namespace fatrop
{
    /**
     * @brief Lagrangian Hessian of a problem with soft constraints.
     *
     * The soft slacks enter the Lagrangian linearly, apart from their diagonal cost Hessian
     * which is passed as primal damping, so this is the Hessian of the base problem.
     */
    template <typename Base> struct Hessian<SoftType<Base>> : public Hessian<Base>
    {
        Hessian(const ProblemDims<SoftType<Base>> &dims) : Hessian<Base>(dims.base) {}
        using Hessian<Base>::apply_on_right;
        void apply_on_right(const ProblemInfo<SoftType<Base>> &info, const VecRealView &x,
                            Scalar alpha, const VecRealView &y, VecRealView &out) const
        {
            Hessian<Base>::apply_on_right(info.base, x, alpha, y, out);
        }
    };
} // namespace fatrop

#endif // __fatrop_soft_hessian_hpp__
