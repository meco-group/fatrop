//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/soft/pd_system_orig.hxx"

using namespace fatrop;

template class fatrop::LinearSystem<PdSystemType<OcpSoftType>>;

template class fatrop::LinearSystem<PdSystemType<DenseSoftType>>;
