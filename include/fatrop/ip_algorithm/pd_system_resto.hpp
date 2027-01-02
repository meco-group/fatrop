//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//
#ifndef __fatrop_ip_algorithm_pd_system_resto__
#define __fatrop_ip_algorithm_pd_system_resto__
#include "fatrop/context/context.hpp"
#include "fatrop/ip_algorithm/pd_system_orig.hpp"
#include "fatrop/linear_algebra/linear_system.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/nlp/fwd.hpp"
#include "fatrop/resto/fwd.hpp"
namespace fatrop
{
    template <typename ProblemType> class PdSystemResto
    {
    };
    template <typename ProblemType> class PdSolverResto;

    /**
     * @brief Primal-dual system of the restoration phase, for any problem type.
     *
     * The primal-dual system of the problem itself (the inner system) extended with the p and n
     * slacks of the restoration phase. Its vector is [inner, p, n, zl_pn, zu_pn]: the vector of
     * the inner system followed by the parts of p and n.
     *
     *    [ K_inner        [+I -I]^T  0       0    ] [ inner ] = [ -rhs_inner ]
     *    [ [+I -I]          D_pn    -I       I    ] [ pn    ] = [ -f_pn      ]
     *    [   0              Zl_pn   Sl_pn    0    ] [ zl_pn ] = [ -cl_pn     ]
     *    [   0             -Zu_pn    0     Su_pn  ] [ zu_pn ] = [ -cu_pn     ]
     *
     * p and n couple only to the constraints that allow dual damping, which is [+I -I] above.
     * The vectors D_x, Sl_i, ... are over the restoration variables [x, s, p, n].
     */
    template <typename ProblemType> class LinearSystem<PdSystemResto<ProblemType>>
    {
        friend class PdSolverResto<ProblemType>;

    public:
        LinearSystem(const ProblemInfo<RestoType<ProblemType>> &info,
                     Jacobian<RestoType<ProblemType>> &jac, Hessian<RestoType<ProblemType>> &hess,
                     const VecRealView &D_x, bool De_is_zero, const VecRealView &D_e,
                     const VecRealView &Sl_i, const VecRealView &Su_i, const VecRealView &Zl_i,
                     const VecRealView &Zu_i, VecRealView &rhs_f_x, VecRealView &rhs_f_s,
                     VecRealView &rhs_g, VecRealView &rhs_cl, VecRealView &rhs_cu);
        Index m() const { return m_; }
        static Index m(const ProblemInfo<RestoType<ProblemType>> &info);
        void get_rhs(VecRealView &out);
        void set_rhs(const VecRealView &in);
        /// out = alpha * y + A x
        void apply_on_right(const VecRealView &x, Scalar alpha, const VecRealView &y,
                            VecRealView &out);

    private:
        /// The inner system, with the given D_e and constraint right-hand side.
        LinearSystem<PdSystemType<ProblemType>> inner_system(bool De_is_zero,
                                                             const VecRealView &D_e,
                                                             VecRealView &rhs_g);

        const ProblemInfo<RestoType<ProblemType>> &info_;
        const Index m_;
        Jacobian<RestoType<ProblemType>> &jac_;
        Hessian<RestoType<ProblemType>> &hess_;
        const VecRealView D_x_;
        bool De_is_zero_;
        const VecRealView D_e_;
        const VecRealView Sl_i_;
        const VecRealView Su_i_;
        const VecRealView Zl_i_;
        const VecRealView Zu_i_;
        VecRealView rhs_f_x_;
        VecRealView rhs_f_s_;
        VecRealView rhs_g_;
        VecRealView rhs_cl_;
        VecRealView rhs_cu_;
    };
} // namespace fatrop
#endif //__fatrop_ip_algorithm_pd_system_resto__
