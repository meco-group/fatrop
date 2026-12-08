//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/soft/pd_solver_resto.hxx"

using namespace fatrop;

template class fatrop::LinearSolver<PdSolverResto<OcpSoftType>, PdSystemResto<OcpSoftType>>;
template class fatrop::PdSolverResto<OcpSoftType>;

template class fatrop::LinearSolver<PdSolverResto<DenseSoftType>, PdSystemResto<DenseSoftType>>;
template class fatrop::PdSolverResto<DenseSoftType>;
