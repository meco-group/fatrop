//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/ip_algorithm/ip_search_dir.hxx"

using namespace fatrop;

template class fatrop::IpSearchDirImpl<PdSolverOrig<OcpSoftType>, OcpSoftType>;
template class fatrop::IpSearchDirImpl<PdSolverResto<OcpSoftType>, RestoType<OcpSoftType>>;

template class fatrop::IpSearchDirImpl<PdSolverOrig<DenseSoftType>, DenseSoftType>;
template class fatrop::IpSearchDirImpl<PdSolverResto<DenseSoftType>, RestoType<DenseSoftType>>;
