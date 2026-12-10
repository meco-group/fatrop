//
// Copyright (c) Lander Vanroye, KU Leuven.
// This file is part of fatrop.
//
// This file contains work derived from Ipopt (https://github.com/coin-or/Ipopt),
// Copyright (C) 2004, 2010 International Business Machines and others.
// Ipopt is licensed under the Eclipse Public License 2.0 (EPL-2.0).
//
// This file is licensed under the Eclipse Public License 2.0.
// See LICENSE-EPL-2.0.txt for the full license text.
//

#ifndef __fatrop_ip_convergence_check_resto_hpp__
#define __fatrop_ip_convergence_check_resto_hpp__

#include "fatrop/ip_algorithm/fwd.hpp"
#include "fatrop/nlp/fwd.hpp"
#include "fatrop/ip_algorithm/ip_convergence_check.hpp"
#include "fatrop/resto/type.hpp"
namespace fatrop
{
    template <typename ProblemType>
    class IpConvergenceCheckResto : public IpConvergenceCheck<RestoType<ProblemType>>
    {
        typedef IpConvergenceCheck<RestoType<ProblemType>> Base;
        typedef std::shared_ptr<IpData<ProblemType>> IpDataSp;
        typedef std::shared_ptr<IpData<RestoType<ProblemType>>> IpDataRestoSp;
        typedef ProblemInfo<ProblemType> ProblemInfoType;
        typedef IpIterate<ProblemType> IpIterateType;
        typedef IpIterate<RestoType<ProblemType>> IpIterateRestoType;
        typedef std::shared_ptr<IpLineSearchBase> IpLineSearchSp;
        typedef std::weak_ptr<IpLineSearchBase> IpLineSearchWp;

    public:
        IpConvergenceCheckResto(const IpDataSp &data_orig, const IpDataRestoSp &data_resto);
        IpConvergenceStatus check_converged() override;
        void register_options(OptionRegistry &registry) override;
        void reset() override;
        inline void set_required_infeasibility_reduction(const Scalar &val);
        inline void set_constr_viol_tol(const Scalar &val);
        inline void set_line_search_orig(const IpLineSearchSp &line_search);

    private:
        Scalar kappa_resto_ = 0.9;
        Scalar constr_viol_tol_ = 1e-4;
        bool first_resto_iter_;
        Index successive_resto_iter_;
        IpDataSp data_orig_;
        IpDataRestoSp data_resto_;
        IpLineSearchWp line_search_orig_;
    };

    template <typename ProblemType>
    void
    IpConvergenceCheckResto<ProblemType>::set_required_infeasibility_reduction(const Scalar &val)
    {
        kappa_resto_ = val;
    }
    template <typename ProblemType>
    void IpConvergenceCheckResto<ProblemType>::set_constr_viol_tol(const Scalar &val)
    {
        constr_viol_tol_ = val;
    }
    template <typename ProblemType>
    void IpConvergenceCheckResto<ProblemType>::set_line_search_orig(const IpLineSearchSp &line_search)
    {
        line_search_orig_ = line_search;
    }

} // namespace fatrop

#endif // __fatrop_ip_convergence_check_resto_hpp__