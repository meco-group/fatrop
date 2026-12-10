//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_dims_hpp__
#define __fatrop_soft_dims_hpp__

#include "fatrop/common/exception.hpp"
#include "fatrop/context/context.hpp"
#include "fatrop/soft/fwd.hpp"
#include <vector>

namespace fatrop
{
    /**
     * @brief Dimensions of a problem with soft constraints.
     *
     * Each soft slack relaxes one bound of one inequality constraint of the base problem.
     */
    template <typename Base> struct ProblemDims<SoftType<Base>>
    {
        /**
         * @param base Dimensions of the base problem.
         * @param soft_rows For each slack, the inequality constraint it relaxes, counted over
         * all inequality constraints of the base problem.
         * @param soft_upper For each slack, true if it relaxes the upper bound, false for the
         * lower bound.
         */
        ProblemDims(const ProblemDims<Base> &base, const std::vector<Index> &soft_rows,
                    const std::vector<bool> &soft_upper)
            : base(base), soft_rows(soft_rows), soft_upper(soft_upper)
        {
            check_problem_dimensions();
        }
        void check_problem_dimensions() const
        {
            fatrop_assert_msg(soft_rows.size() == soft_upper.size(),
                              "soft_rows and soft_upper differ in size.");
        }

        const ProblemDims<Base> base;          ///< Dimensions of the base problem.
        const std::vector<Index> soft_rows;    ///< Inequality constraint of each soft slack.
        const std::vector<bool> soft_upper;    ///< Whether each soft slack relaxes the upper bound.
    };
} // namespace fatrop

#endif // __fatrop_soft_dims_hpp__
