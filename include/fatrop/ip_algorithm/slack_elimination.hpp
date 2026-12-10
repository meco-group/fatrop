//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_ip_algorithm_slack_elimination_hpp__
#define __fatrop_ip_algorithm_slack_elimination_hpp__

#include "fatrop/linear_algebra/vector.hpp"

// Slacks v with only a lower bound, that appear in a single constraint row r with coefficient
// sign. With their bound multipliers zl, their rows in the primal-dual system are
//
//   D v + sign lam_r - zl = -f
//   Zl v + Sl zl          = -cl
//
// The p (sign +1) and n (sign -1) slacks of the restoration phase are of this kind, and so
// are soft-constraint slacks (+1 for a lower bound, -1 for an upper bound).
//
// Eliminating zl gives X v + sign lam_r = -ss with X = D + Sl^{-1} Zl and ss = f + Sl^{-1} cl.
// Eliminating v then adds X^{-1} to D_e[r] and -sign X^{-1} ss to g[r]. The upper bound
// multipliers zu of these slacks are zero and are left as they are.

namespace fatrop
{
    namespace internal
    {
        /// Compute X^{-1} and ss.
        inline void slack_reduce(const VecRealView &D, const VecRealView &Sl,
                                 const VecRealView &Zl, const VecRealView &f,
                                 const VecRealView &cl, VecRealView &X_inverse, VecRealView &ss)
        {
            X_inverse = Sl / (Sl * D + Zl);
            ss = f + 1.0 / Sl * cl;
        }

        /// The same, with D an expression such as D_x + H.
        template <typename DType>
        inline void slack_reduce(const VecReal<DType> &D, const VecRealView &Sl,
                                 const VecRealView &Zl, const VecRealView &f,
                                 const VecRealView &cl, VecRealView &X_inverse, VecRealView &ss)
        {
            X_inverse = Sl / (Sl * D + Zl);
            ss = f + 1.0 / Sl * cl;
        }

        /// Recover v and zl. On entry v holds sign lam_r.
        inline void slack_dereduce(const VecRealView &X_inverse, const VecRealView &ss,
                                   const VecRealView &Sl, const VecRealView &Zl,
                                   const VecRealView &cl, VecRealView &v, VecRealView &zl)
        {
            v = X_inverse * (-1. * ss - v);
            zl = 1.0 / Sl * (-1. * cl - Zl * v);
        }

        /// out_v += D v - zl + zu, out_zl += Zl v + Sl zl, out_zu += -Zu v + Su zu
        inline void slack_apply_on_right(const VecRealView &D, const VecRealView &Sl,
                                         const VecRealView &Su, const VecRealView &Zl,
                                         const VecRealView &Zu, const VecRealView &v,
                                         const VecRealView &zl, const VecRealView &zu,
                                         VecRealView &out_v, VecRealView &out_zl,
                                         VecRealView &out_zu)
        {
            out_v = out_v + D * v - zl + zu;
            out_zl = out_zl + Zl * v + Sl * zl;
            out_zu = out_zu - Zu * v + Su * zu;
        }

        /// The same, with D an expression such as D_x + H.
        template <typename DType>
        inline void slack_apply_on_right(const VecReal<DType> &D, const VecRealView &Sl,
                                         const VecRealView &Su, const VecRealView &Zl,
                                         const VecRealView &Zu, const VecRealView &v,
                                         const VecRealView &zl, const VecRealView &zu,
                                         VecRealView &out_v, VecRealView &out_zl,
                                         VecRealView &out_zu)
        {
            out_v = out_v + D * v - zl + zu;
            out_zl = out_zl + Zl * v + Sl * zl;
            out_zu = out_zu - Zu * v + Su * zu;
        }
    } // namespace internal
} // namespace fatrop

#endif // __fatrop_ip_algorithm_slack_elimination_hpp__
