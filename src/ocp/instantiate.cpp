//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "fatrop/ocp/aug_system_solver.hpp"
#include "fatrop/ocp/dims.hpp"
#include "fatrop/ocp/hessian.hpp"
#include "fatrop/ocp/jacobian.hpp"
#include "fatrop/ocp/nlp_ocp.hxx"
#include "fatrop/ocp/pd_solver_orig.hpp"
#include "fatrop/ocp/pd_solver_resto.hpp"
#include "fatrop/ocp/pd_system_orig.hpp"
#include "fatrop/ip_algorithm/pd_system_resto.hpp"
#include "fatrop/ocp/problem_info.hpp"
#include "fatrop/ocp/type.hpp"
#include "../instantiate/instantiate_solver.hpp"

namespace fatrop
{
    FATROP_INSTANTIATE_SOLVER(OcpType)
    FATROP_INSTANTIATE_QP(OcpType)
    template class NlpOcpTpl<OcpAbstractDynamic>;
} // namespace fatrop
