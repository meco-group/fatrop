#include "fatrop/ip_algorithm/ip_iterate.hxx"
#include "fatrop/ocp/hessian.hpp"
#include "fatrop/ocp/jacobian.hpp"
#include "fatrop/ocp/nlp_ocp.hpp"
#include "fatrop/ocp/type.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"

using namespace fatrop;
// explicit template instantiation
template class fatrop::IpIterate<OcpType>;
template class fatrop::IpIterate<RestoType<OcpType>>;
