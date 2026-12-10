//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "types.hpp"
#include "fatrop/ip_algorithm/ip_iterate.hxx"

namespace fatrop
{
    template class IpIterate<OcpSoftType>;
    template class IpIterate<RestoType<OcpSoftType>>;

    template class IpIterate<DenseSoftType>;
    template class IpIterate<RestoType<DenseSoftType>>;
} // namespace fatrop
