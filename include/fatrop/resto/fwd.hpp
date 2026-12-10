//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_resto_fwd_hpp__
#define __fatrop_resto_fwd_hpp__

#include "fatrop/nlp/fwd.hpp"

namespace fatrop
{
    template <typename Base> struct RestoType;
    template <typename Base> struct ProblemDims<RestoType<Base>>;
    template <typename Base> struct ProblemInfo<RestoType<Base>>;
    template <typename Base> struct Jacobian<RestoType<Base>>;
    template <typename Base> struct Hessian<RestoType<Base>>;
} // namespace fatrop

#endif // __fatrop_resto_fwd_hpp__
