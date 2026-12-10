//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_resto_dims_hpp__
#define __fatrop_resto_dims_hpp__

#include "fatrop/nlp/dims.hpp"
#include "fatrop/resto/fwd.hpp"
#include "fatrop/resto/type.hpp"

namespace fatrop
{
    /**
     * @brief Dimensions of the restoration problem: the ones of the base problem.
     */
    template <typename Base> struct ProblemDims<RestoType<Base>> : public ProblemDims<Base>
    {
        explicit ProblemDims(const ProblemDims<Base> &base) : ProblemDims<Base>(base) {}
    };
} // namespace fatrop

#endif // __fatrop_resto_dims_hpp__
