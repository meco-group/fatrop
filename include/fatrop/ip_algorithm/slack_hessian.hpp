//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_ip_algorithm_slack_hessian_hpp__
#define __fatrop_ip_algorithm_slack_hessian_hpp__

#include "fatrop/context/context.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/nlp/hessian.hpp"
#include "fatrop/nlp/problem_info.hpp"

namespace fatrop
{
    /**
     * @brief Add the diagonal d, over all slack variables s, to the Hessian with respect to s.
     *
     * The Hessian of a problem keeps this diagonal in Hs. Layers that add slack variables with
     * a Hessian of their own overload this function.
     */
    template <typename ProblemType>
    void slack_hessian_add_diagonal(const ProblemInfo<ProblemType> & /*info*/,
                                    Hessian<ProblemType> &hess, const VecRealView &d)
    {
        hess.Hs = hess.Hs + d;
    }
} // namespace fatrop

#endif // __fatrop_ip_algorithm_slack_hessian_hpp__
