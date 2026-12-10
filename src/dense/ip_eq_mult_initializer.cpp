#include "fatrop/dense/hessian.hpp"
#include "fatrop/dense/jacobian.hpp"
#include "fatrop/dense/nlp_dense.hpp"
#include "fatrop/dense/pd_solver_orig.hpp"
#include "fatrop/dense/pd_system_orig.hpp"
#include "fatrop/dense/type.hpp"
#include "fatrop/ip_algorithm/ip_eq_mult_initializer.hxx"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"

using namespace fatrop;

template class fatrop::IpEqMultInitializer<PdSolverOrig<DenseType>, DenseType>;
template class fatrop::IpEqMultInitializer<PdSolverOrig<DenseType>, RestoType<DenseType>>;
