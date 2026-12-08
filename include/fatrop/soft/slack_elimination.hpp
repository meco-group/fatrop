//
// Copyright (C) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_soft_slack_elimination_hpp__
#define __fatrop_soft_slack_elimination_hpp__

#include "fatrop/linear_algebra/vector.hpp"

// Slacks v that appear in a single constraint row r, with coefficient sign. With the bound
// multipliers zl and zu of v, their rows in the primal-dual system are
//
//   D v + sign lam_r - zl + zu = -f
//   Zl v + Sl zl               = -cl
//  -Zu v + Su zu               = -cu
//
// The soft slacks (sign +1 for a lower bound, -1 for an upper bound) and the p (+1) and
// n (-1) slacks of the restoration phase are of this kind.

namespace fatrop
{
    namespace internal
    {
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

        /// Eliminating zl and zu gives Sigma v + sign lam_r = -ss, with
        /// Sigma = D + Zl/Sl + Zu/Su and ss = f + cl/Sl - cu/Su. Eliminating v then adds
        /// 1/Sigma to D_e[r] and -sign ss/Sigma to g[r].
        inline void slack_reduce(const VecRealView &D, const VecRealView &Sl, const VecRealView &Su,
                                 const VecRealView &Zl, const VecRealView &Zu,
                                 const VecRealView &f, const VecRealView &cl,
                                 const VecRealView &cu, VecRealView &sigma_inverse,
                                 VecRealView &ss)
        {
            sigma_inverse = 1. / (D + Zl / Sl + Zu / Su);
            ss = f + cl / Sl - cu / Su;
        }

        /// Recover v, zl and zu. On entry v holds sign lam_r.
        inline void slack_dereduce(const VecRealView &sigma_inverse, const VecRealView &ss,
                                   const VecRealView &Sl, const VecRealView &Su,
                                   const VecRealView &Zl, const VecRealView &Zu,
                                   const VecRealView &cl, const VecRealView &cu, VecRealView &v,
                                   VecRealView &zl, VecRealView &zu)
        {
            v = -1. * sigma_inverse * (ss + v);
            zl = (-1. * cl - Zl * v) / Sl;
            zu = (-1. * cu + Zu * v) / Su;
        }
    } // namespace internal
} // namespace fatrop

#endif // __fatrop_soft_slack_elimination_hpp__
