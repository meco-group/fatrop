//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/soft/pd_solver_orig.hxx"

using namespace fatrop;

template class fatrop::LinearSolver<PdSolverOrig<OcpSoftType>, PdSystemType<OcpSoftType>>;
template class fatrop::PdSolverOrig<OcpSoftType>;

template class fatrop::LinearSolver<PdSolverOrig<DenseSoftType>, PdSystemType<DenseSoftType>>;
template class fatrop::PdSolverOrig<DenseSoftType>;
