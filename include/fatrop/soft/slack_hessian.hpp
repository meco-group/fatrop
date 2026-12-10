//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_slack_hessian_hpp__
#define __fatrop_soft_slack_hessian_hpp__

#include "fatrop/ip_algorithm/slack_hessian.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/problem_info.hpp"
#include "fatrop/soft/hessian.hpp"
#include "fatrop/soft/problem_info.hpp"

namespace fatrop
{
    /// Add d, over the slacks [s, t], to Hs of the base problem and to Ht.
    template <typename Base>
    void slack_hessian_add_diagonal(const ProblemInfo<SoftType<Base>> &info,
                                    Hessian<SoftType<Base>> &hess, const VecRealView &d)
    {
        hess.Hs = hess.Hs + d.block(info.offset_soft_slack, 0);
        hess.Ht = hess.Ht + d.block(info.number_of_soft_slack_variables, info.offset_soft_slack);
    }

    template <typename Base>
    void slack_hessian_add_diagonal(const ProblemInfo<RestoType<SoftType<Base>>> &info,
                                    Hessian<RestoType<SoftType<Base>>> &hess,
                                    const VecRealView &d)
    {
        const ProblemInfo<SoftType<Base>> &soft_info = info;
        Hessian<SoftType<Base>> &soft_hess = hess;
        slack_hessian_add_diagonal(soft_info, soft_hess, d);
    }
} // namespace fatrop

#endif // __fatrop_soft_slack_hessian_hpp__
