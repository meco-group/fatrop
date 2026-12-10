//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/ip_algorithm/ip_linesearch.hxx"

using namespace fatrop;

template class fatrop::IpLinesearch<PdSolverOrig<OcpSoftType>, OcpSoftType>;
template class fatrop::IpLinesearch<PdSolverResto<OcpSoftType>, RestoType<OcpSoftType>>;

template class fatrop::IpLinesearch<PdSolverOrig<DenseSoftType>, DenseSoftType>;
template class fatrop::IpLinesearch<PdSolverResto<DenseSoftType>, RestoType<DenseSoftType>>;
