#include "fatrop/ip_algorithm/ip_algorithm.hxx"
#include "fatrop/ocp/type.hpp"

#include "fatrop/ocp/hessian.hpp"
#include "fatrop/ocp/jacobian.hpp"
#include "fatrop/ocp/problem_info.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"

template class fatrop::IpAlgorithm<fatrop::OcpType>;
template class fatrop::IpAlgorithm<fatrop::RestoType<fatrop::OcpType>>;
