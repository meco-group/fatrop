//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/ip_algorithm/ip_algorithm.hxx"

using namespace fatrop;

template class fatrop::IpAlgorithm<OcpSoftType>;
template class fatrop::IpAlgorithm<RestoType<OcpSoftType>>;

template class fatrop::IpAlgorithm<DenseSoftType>;
template class fatrop::IpAlgorithm<RestoType<DenseSoftType>>;
