#include "fatrop/ip_algorithm/ip_search_dir.hxx"
#include "fatrop/ocp/nlp_ocp.hpp"
#include "fatrop/ocp/type.hpp"
#include "fatrop/ocp/jacobian.hpp"
#include "fatrop/ocp/hessian.hpp"
#include "fatrop/ocp/pd_solver_orig.hpp"
#include "fatrop/ocp/pd_system_orig.hpp"
#include "fatrop/ocp/pd_solver_resto.hpp"
#include "fatrop/ocp/pd_system_resto.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"

using namespace fatrop;
// explicit template instantiation
template class fatrop::IpSearchDirImpl<PdSolverOrig<OcpType>, OcpType>; 
template class fatrop::IpSearchDirImpl<PdSolverResto<OcpType>, RestoType<OcpType>>; 