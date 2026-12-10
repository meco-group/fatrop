//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_pd_system_resto_hpp__
#define __fatrop_soft_pd_system_resto_hpp__

#include "fatrop/context/context.hpp"
#include "fatrop/ip_algorithm/pd_system_resto.hpp"
#include "fatrop/linear_algebra/fwd.hpp"
#include "fatrop/linear_algebra/vector.hpp"
#include "fatrop/resto/fwd.hpp"
#include "fatrop/soft/fwd.hpp"

namespace fatrop
{
    /**
     * @brief Restoration phase system of a problem with soft constraints.
     *
     * The soft-constraint system extended with the p and n slacks of the restoration phase,
     * which add p - n to every constraint. The vector is [soft vector, p, n, zl_pn, zu_pn].
     */
    template <typename Base> class LinearSystem<PdSystemResto<SoftType<Base>>>
    {
        friend class PdSolverResto<SoftType<Base>>;

    public:
        LinearSystem(const ProblemInfo<RestoType<SoftType<Base>>> &info,
                     Jacobian<RestoType<SoftType<Base>>> &jac,
                     Hessian<RestoType<SoftType<Base>>> &hess, const VecRealView &D_x,
                     bool De_is_zero, const VecRealView &D_e, const VecRealView &Sl_i,
                     const VecRealView &Su_i, const VecRealView &Zl_i, const VecRealView &Zu_i,
                     VecRealView &rhs_f_x, VecRealView &rhs_f_s, VecRealView &rhs_g,
                     VecRealView &rhs_cl, VecRealView &rhs_cu);
        Index m() const { return m_; }
        static Index m(const ProblemInfo<RestoType<SoftType<Base>>> &info);
        void get_rhs(VecRealView &out);
        void set_rhs(const VecRealView &in);
        void apply_on_right(const VecRealView &x, Scalar alpha, const VecRealView &y,
                            VecRealView &out);
        /// The soft-constraint system, with D_e and rhs_g replaced.
        LinearSystem<PdSystemType<SoftType<Base>>> soft_system(bool De_is_zero,
                                                               const VecRealView &D_e,
                                                               VecRealView &rhs_g);

    private:
        const ProblemInfo<RestoType<SoftType<Base>>> &info_;
        const Index m_;
        Jacobian<RestoType<SoftType<Base>>> &jac_;
        Hessian<RestoType<SoftType<Base>>> &hess_;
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

#endif // __fatrop_soft_pd_system_resto_hpp__
