//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_fwd_hpp__
#define __fatrop_soft_fwd_hpp__

#include "fatrop/soft/type.hpp"

namespace fatrop
{
    template <typename T> struct ProblemDims;
    template <typename Base> struct ProblemDims<SoftType<Base>>;
    template <typename T> struct ProblemInfo;
    template <typename Base> struct ProblemInfo<SoftType<Base>>;
    template <typename T> struct Jacobian;
    template <typename Base> struct Jacobian<SoftType<Base>>;
    template <typename T> struct Hessian;
    template <typename Base> struct Hessian<SoftType<Base>>;
    template <typename T> class PdSolverOrig;
    template <typename Base> class PdSolverOrig<SoftType<Base>>;
    template <typename ProblemType> class AugSystemSolver;
    template <typename Base> class AugSystemSolver<SoftType<Base>>;
    template <typename T> class PdSolverResto;
    template <typename Base> class PdSolverResto<SoftType<Base>>;
    template <typename Base> class NlpSoft;
} // namespace fatrop

#endif // __fatrop_soft_fwd_hpp__
