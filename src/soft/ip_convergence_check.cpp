//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/ip_algorithm/ip_convergence_check.hxx"

using namespace fatrop;

template class fatrop::IpConvergenceCheck<OcpSoftType>;
template class fatrop::IpConvergenceCheck<RestoType<OcpSoftType>>;

template class fatrop::IpConvergenceCheck<DenseSoftType>;
template class fatrop::IpConvergenceCheck<RestoType<DenseSoftType>>;
