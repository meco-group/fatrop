//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "fatrop/graph/aug_system_solver.hpp"
#include "fatrop/graph/dims.hpp"
#include "fatrop/graph/hessian.hpp"
#include "fatrop/graph/jacobian.hpp"
#include "fatrop/graph/nlp_graph.hpp"
#include "fatrop/graph/pd_solver_orig.hpp"
#include "fatrop/graph/pd_solver_resto.hpp"
#include "fatrop/graph/pd_system_orig.hpp"
#include "fatrop/ip_algorithm/pd_system_resto.hpp"
#include "fatrop/graph/problem_info.hpp"
#include "fatrop/graph/problem_type.hpp"
#include "../instantiate/instantiate_solver.hpp"

namespace fatrop
{
    FATROP_INSTANTIATE_SOLVER(GraphProblem)
} // namespace fatrop
