#include "fatrop/dense/hessian.hpp"
#include "fatrop/dense/jacobian.hpp"
#include "fatrop/dense/problem_info.hpp"
#include "fatrop/dense/type.hpp"
#include "fatrop/ip_algorithm/ip_mu_update.hxx"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"

template class fatrop::IpMonotoneMuUpdate<fatrop::DenseType>;
template class fatrop::IpMonotoneMuUpdate<fatrop::RestoType<fatrop::DenseType>>;
