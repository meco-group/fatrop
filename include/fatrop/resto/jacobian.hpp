//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_resto_jacobian_hpp__
#define __fatrop_resto_jacobian_hpp__

#include "fatrop/nlp/jacobian.hpp"
#include "fatrop/resto/dims.hpp"

namespace fatrop
{
    /**
     * @brief Constraint Jacobian of the restoration problem: the Jacobian of the base problem.
     *
     * The p and n columns, like the slack columns, are fixed by the reformulation; see
     * fatrop/resto/slack_jacobian.hpp.
     */
    template <typename Base> struct Jacobian<RestoType<Base>> : public Jacobian<Base>
    {
        using Jacobian<Base>::Jacobian;
    };
} // namespace fatrop

#endif // __fatrop_resto_jacobian_hpp__
