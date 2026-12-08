//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/soft/pd_system_resto.hxx"

using namespace fatrop;

template class fatrop::LinearSystem<PdSystemResto<OcpSoftType>>;

template class fatrop::LinearSystem<PdSystemResto<DenseSoftType>>;
