//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_jacobian_hpp__
#define __fatrop_soft_jacobian_hpp__

#include "fatrop/linear_algebra/fwd.hpp"
#include "fatrop/nlp/jacobian.hpp"
#include "fatrop/soft/dims.hpp"
#include "fatrop/soft/problem_info.hpp"

namespace fatrop
{
    /**
     * @brief Constraint Jacobian of a problem with soft constraints.
     *
     * The soft slacks only enter the Jacobian w.r.t. the slacks, so the Jacobian w.r.t. x is
     * the one of the base problem.
     */
    template <typename Base> struct Jacobian<SoftType<Base>> : public Jacobian<Base>
    {
        Jacobian(const ProblemDims<SoftType<Base>> &dims) : Jacobian<Base>(dims.base) {}
        using Jacobian<Base>::apply_on_right;
        using Jacobian<Base>::transpose_apply_on_right;
        void apply_on_right(const ProblemInfo<SoftType<Base>> &info, const VecRealView &x,
                            Scalar alpha, const VecRealView &y, VecRealView &out) const
        {
            Jacobian<Base>::apply_on_right(info.base, x, alpha, y, out);
        }
        void transpose_apply_on_right(const ProblemInfo<SoftType<Base>> &info,
                                      const VecRealView &mult_eq, Scalar alpha,
                                      const VecRealView &y, VecRealView &out) const
        {
            Jacobian<Base>::transpose_apply_on_right(info.base, mult_eq, alpha, y, out);
        }
    };
} // namespace fatrop

#endif // __fatrop_soft_jacobian_hpp__
