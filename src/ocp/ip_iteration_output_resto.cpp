#include "fatrop/ip_algorithm/ip_iteration_output_resto.hxx"
#include "fatrop/ocp/type.hpp"
// todo avoid that i have to include this here
#include "fatrop/ocp/jacobian.hpp"
#include "fatrop/ocp/hessian.hpp"
#include "fatrop/ocp/problem_info.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"

template class fatrop::IpIterationOutputResto<fatrop::OcpType>;
