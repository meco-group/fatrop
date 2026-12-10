//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_hessian_hpp__
#define __fatrop_soft_hessian_hpp__

#include "fatrop/linear_algebra/fwd.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/nlp/hessian.hpp"
#include "fatrop/soft/dims.hpp"
#include "fatrop/soft/problem_info.hpp"

namespace fatrop
{
    /**
     * @brief Lagrangian Hessian of a problem with soft constraints.
     *
     * The Hessian of the base problem, whose Hs covers the slacks s of the base problem, plus
     * the diagonal Ht of the soft slack cost.
     */
    template <typename Base> struct Hessian<SoftType<Base>> : public Hessian<Base>
    {
        Hessian(const ProblemDims<SoftType<Base>> &dims)
            : Hessian<Base>(dims.base), Ht(dims.soft_rows.size())
        {
            Ht = 0.;
        }
        /// Diagonal of the Hessian with respect to the soft slacks t.
        VecRealAllocated Ht;
        void set_zero()
        {
            Hessian<Base>::set_zero();
            Ht = 0.;
        }
        using Hessian<Base>::apply_on_right;
        void apply_on_right(const ProblemInfo<SoftType<Base>> &info, const VecRealView &x,
                            Scalar alpha, const VecRealView &y, VecRealView &out) const
        {
            Hessian<Base>::apply_on_right(info.base, x, alpha, y, out);
        }
    };
} // namespace fatrop

#endif // __fatrop_soft_hessian_hpp__
