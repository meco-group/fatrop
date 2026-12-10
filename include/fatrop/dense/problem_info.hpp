//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_dense_problem_info_hpp__
#define __fatrop_dense_problem_info_hpp__

#include "fatrop/context/context.hpp"
#include "fatrop/dense/dims.hpp"
#include "fatrop/dense/type.hpp"
#include "fatrop/nlp/problem_info.hpp"
#include <vector>

namespace fatrop
{
    /**
     * @brief Specialization of ProblemInfo for dense NLP problems.
     *
     * A dense problem has a single primal vector and no stage structure, so it adds nothing to
     * the shared layout of ProblemInfoBase. The equality constraints are [g_eq, g_eq_slack].
     */
    template <> struct ProblemInfo<DenseType> : public ProblemInfoBase
    {
        ProblemInfo(const ProblemDims<DenseType> &dims);

        const ProblemDims<DenseType> dims;
    };
} // namespace fatrop

#endif // __fatrop_dense_problem_info_hpp__
