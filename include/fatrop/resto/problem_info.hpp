//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_resto_problem_info_hpp__
#define __fatrop_resto_problem_info_hpp__

#include "fatrop/context/context.hpp"
#include "fatrop/nlp/problem_info.hpp"
#include "fatrop/resto/dims.hpp"

namespace fatrop
{
    /**
     * @brief Layout of the restoration problem.
     *
     * The restoration problem adds the slack variables p and n, one of each per equality
     * constraint, after the slack variables of the base problem. Only the constraints with
     * @c constraint_allows_dual_damping use them, the others have them fixed at zero.
     */
    template <typename Base> struct ProblemInfo<RestoType<Base>> : public ProblemInfo<Base>
    {
        explicit ProblemInfo(const ProblemDims<RestoType<Base>> &dims) : ProblemInfo<Base>(dims)
        {
            const Index n_s = this->number_of_slack_variables;
            const Index n_eq = this->number_of_eq_constraints;
            number_of_slack_variables_resto = n_s + 2 * n_eq;

            pd_resto_offset_primal = 0;
            pd_resto_offset_slack = pd_resto_offset_primal + this->number_of_tangent_variables;
            pd_resto_offset_mult = pd_resto_offset_slack + number_of_slack_variables_resto;
            pd_resto_offset_zl = pd_resto_offset_mult + n_eq;
            pd_resto_offset_zu = pd_resto_offset_zl + number_of_slack_variables_resto;
            pd_resto_offset_zp = pd_resto_offset_zl + n_s;
            pd_resto_offset_zn = pd_resto_offset_zp + n_eq;

            offset_slack_p = this->offset_slack + n_s;
            offset_slack_n = offset_slack_p + n_eq;
            offset_s = 0;
            offset_p = n_s;
            offset_n = offset_p + n_eq;
        }

        /// Number of slack variables, including p and n
        Index number_of_slack_variables_resto;

        /// Offsets in the primal-dual system [x, s, p, n, lam, zl, zu]
        Index pd_resto_offset_primal;
        Index pd_resto_offset_slack;
        Index pd_resto_offset_mult;
        Index pd_resto_offset_zl;
        Index pd_resto_offset_zu;
        Index pd_resto_offset_zp;
        Index pd_resto_offset_zn;

        /// Offsets of p and n in the combined [x, s, p, n] vector
        Index offset_slack_p;
        Index offset_slack_n;

        /// Offsets of s, p and n in the slack vector [s, p, n]
        Index offset_s;
        Index offset_p;
        Index offset_n;
    };
} // namespace fatrop

#endif // __fatrop_resto_problem_info_hpp__
