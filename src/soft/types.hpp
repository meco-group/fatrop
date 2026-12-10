//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

// The base problem types the soft-constraint layer is instantiated for.

#ifndef __fatrop_src_soft_types_hpp__
#define __fatrop_src_soft_types_hpp__

#include "fatrop/dense/aug_system_solver.hpp"
#include "fatrop/dense/hessian.hpp"
#include "fatrop/dense/jacobian.hpp"
#include "fatrop/dense/nlp_dense.hpp"
#include "fatrop/dense/pd_solver_orig.hpp"
#include "fatrop/dense/pd_solver_resto.hpp"
#include "fatrop/dense/pd_system_orig.hpp"
#include "fatrop/dense/pd_system_resto.hpp"
#include "fatrop/dense/problem_info.hpp"
#include "fatrop/resto/dims.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"
#include "fatrop/ocp/aug_system_solver.hpp"
#include "fatrop/ocp/hessian.hpp"
#include "fatrop/ocp/jacobian.hpp"
#include "fatrop/ocp/nlp_ocp.hpp"
#include "fatrop/ocp/pd_solver_orig.hpp"
#include "fatrop/ocp/pd_solver_resto.hpp"
#include "fatrop/ocp/pd_system_orig.hpp"
#include "fatrop/ocp/pd_system_resto.hpp"
#include "fatrop/ocp/problem_info.hpp"
#include "fatrop/soft/aug_system_solver.hpp"
#include "fatrop/soft/hessian.hpp"
#include "fatrop/soft/jacobian.hpp"
#include "fatrop/soft/nlp_soft.hpp"
#include "fatrop/soft/pd_solver_orig.hpp"
#include "fatrop/soft/pd_solver_resto.hpp"
#include "fatrop/soft/pd_system_orig.hpp"
#include "fatrop/soft/pd_system_resto.hpp"
#include "fatrop/soft/problem_info.hpp"
#include "fatrop/soft/slack_hessian.hpp"
#include "fatrop/soft/slack_jacobian.hpp"

#endif // __fatrop_src_soft_types_hpp__
