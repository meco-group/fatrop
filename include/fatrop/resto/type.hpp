//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_resto_type_hpp__
#define __fatrop_resto_type_hpp__

namespace fatrop
{
    /**
     * @brief Tag of the restoration phase problem built on top of a problem of type @p Base.
     *
     * The restoration problem has the variables and constraints of @p Base, plus the slack
     * variables p and n of the constraints that allow dual damping. Its dims, info, Jacobian
     * and Hessian derive from the ones of @p Base.
     */
    template <typename Base> struct RestoType
    {
    };
} // namespace fatrop

#endif // __fatrop_resto_type_hpp__
