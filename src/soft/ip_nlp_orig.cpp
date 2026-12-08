//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/ip_algorithm/ip_nlp_orig.hxx"

using namespace fatrop;

template class fatrop::IpNlpOrig<OcpSoftType>;

template class fatrop::IpNlpOrig<DenseSoftType>;
