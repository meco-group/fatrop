//
// Copyright (c) 2026 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_graph_problem_info_hpp__
#define __fatrop_graph_problem_info_hpp__

#include "fatrop/context/context.hpp"
#include "fatrop/graph/block_sparsity.hpp"
#include "fatrop/graph/dims.hpp"
#include "fatrop/graph/problem_type.hpp"
#include "fatrop/nlp/problem_info.hpp"

#include <memory>
#include <vector>

namespace fatrop
{
    /**
     * @brief Specialisation of @c ProblemInfo for graph-structured NLPs.
     *
     * Uses the shared layout of ProblemInfoBase; the only equality constraints are the slack
     * rows. Adds the block sparsity pattern of the Hessian.
     */
    template <> struct ProblemInfo<GraphProblem> : public ProblemInfoBase
    {
        ProblemInfo(const ProblemDims<GraphProblem> &dims);

        const ProblemDims<GraphProblem> dims;

        /// Block sparsity pattern of the Hessian. Owned because it is needed
        /// by the linear solver after construction; references would dangle if
        /// the original @c dims object went out of scope first.
        std::shared_ptr<BlockSparsityPattern> sparsity;
    };
} // namespace fatrop

#endif // __fatrop_graph_problem_info_hpp__
