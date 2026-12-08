//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/ip_algorithm/ip_convergence_check.hxx"
#include "fatrop/ip_algorithm/ip_convergence_check_resto.hxx"

using namespace fatrop;

template class fatrop::IpConvergenceCheckResto<OcpSoftType>;

template class fatrop::IpConvergenceCheckResto<DenseSoftType>;
