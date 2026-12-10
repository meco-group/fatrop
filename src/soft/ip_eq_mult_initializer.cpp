//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/ip_algorithm/ip_eq_mult_initializer.hxx"

using namespace fatrop;

template class fatrop::IpEqMultInitializer<PdSolverOrig<OcpSoftType>, OcpSoftType>;
template class fatrop::IpEqMultInitializer<PdSolverOrig<OcpSoftType>, RestoType<OcpSoftType>>;

template class fatrop::IpEqMultInitializer<PdSolverOrig<DenseSoftType>, DenseSoftType>;
template class fatrop::IpEqMultInitializer<PdSolverOrig<DenseSoftType>, RestoType<DenseSoftType>>;
