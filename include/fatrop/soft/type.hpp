//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_type_hpp__
#define __fatrop_soft_type_hpp__

/**
 * @file type.hpp
 * @brief Defines the SoftType structure for problems with soft constraints.
 *
 * SoftType<Base> is the problem type of a problem of type Base (OcpType, DenseType, ...) of
 * which selected inequality constraints are soft:
 *     L - s_l <= g_ineq(x) <= U + s_u,   s_l >= 0,   s_u >= 0,
 * with the cost 0.5 Zl s_l^2 + zl s_l + 0.5 Zu s_u^2 + zu s_u added to the objective.
 *
 * It is a layer on top of Base, like the restoration phase: the slacks s_l and s_u are
 * appended to the slack vector of the base problem and eliminated before the primal-dual
 * solver of the base problem is called.
 */

namespace fatrop
{
    struct OcpType;
    struct DenseType;

    template <typename Base> struct SoftType
    {
    };

    typedef SoftType<OcpType> OcpSoftType;
    typedef SoftType<DenseType> DenseSoftType;
} // namespace fatrop

#endif // __fatrop_soft_type_hpp__
