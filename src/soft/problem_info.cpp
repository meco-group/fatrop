//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/soft/problem_info.hxx"

using namespace fatrop;

template struct fatrop::ProblemInfo<OcpSoftType>;

template struct fatrop::ProblemInfo<DenseSoftType>;
