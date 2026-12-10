//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/ip_algorithm/ip_iterate.hpp"
#include "fatrop/ip_algorithm/ip_data.hxx"

using namespace fatrop;

template class fatrop::IpData<OcpSoftType>;
template class fatrop::IpData<RestoType<OcpSoftType>>;

template class fatrop::IpData<DenseSoftType>;
template class fatrop::IpData<RestoType<DenseSoftType>>;
