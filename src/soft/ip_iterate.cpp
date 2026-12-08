//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/ip_algorithm/ip_iterate.hxx"

namespace fatrop
{
    template <> const VecRealView IpIterate<OcpSoftType>::constr_viol_ineq()
    {
        return constr_viol().block(info_->number_of_g_eq_slack, info_->offset_g_eq_slack);
    }
    template class IpIterate<OcpSoftType>;

    template <> const VecRealView IpIterate<DenseSoftType>::constr_viol_ineq()
    {
        return constr_viol().block(info_->number_of_g_eq_slack, info_->offset_g_eq_slack);
    }
    template class IpIterate<DenseSoftType>;
} // namespace fatrop
