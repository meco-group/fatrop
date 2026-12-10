//
// Copyright (c) 2026 Lander Vanroye, KU Leuven
//

#include "fatrop/graph/hessian.hpp"
#include "fatrop/graph/jacobian.hpp"
#include "fatrop/graph/nlp_graph.hpp"
#include "fatrop/graph/pd_solver_orig.hpp"
#include "fatrop/graph/pd_solver_resto.hpp"
#include "fatrop/graph/pd_system_orig.hpp"
#include "fatrop/graph/pd_system_resto.hpp"
#include "fatrop/graph/problem_info.hpp"
#include "fatrop/graph/problem_type.hpp"
#include "fatrop/ip_algorithm/ip_linesearch.hxx"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"

using namespace fatrop;

template class fatrop::IpLinesearch<PdSolverOrig<GraphProblem>, GraphProblem>;
template class fatrop::IpLinesearch<PdSolverResto<GraphProblem>, RestoType<GraphProblem>>;
