//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/ip_algorithm/ip_mu_update.hxx"

using namespace fatrop;

template class fatrop::IpMonotoneMuUpdate<OcpSoftType>;
template class fatrop::IpMonotoneMuUpdate<RestoType<OcpSoftType>>;

template class fatrop::IpMonotoneMuUpdate<DenseSoftType>;
template class fatrop::IpMonotoneMuUpdate<RestoType<DenseSoftType>>;
