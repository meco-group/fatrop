//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_resto_hessian_hpp__
#define __fatrop_resto_hessian_hpp__

#include "fatrop/nlp/hessian.hpp"
#include "fatrop/resto/dims.hpp"

namespace fatrop
{
    /**
     * @brief Hessian of the restoration problem: the p and n variables enter linearly, so it is
     *        the Hessian of the base problem.
     */
    template <typename Base> struct Hessian<RestoType<Base>> : public Hessian<Base>
    {
        using Hessian<Base>::Hessian;
    };
} // namespace fatrop

#endif // __fatrop_resto_hessian_hpp__
