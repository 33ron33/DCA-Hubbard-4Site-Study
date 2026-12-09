// Copyright (C) 2026 UT-Battelle, LLC
// All rights reserved.
//
// See LICENSE for terms of usage.
// See CITATION.md for citation guidelines, if DCA++ is used for scientific publications.
//
// Full accumulated sign of the CT-AUX solver.
//
// In the last DCA iteration with JACK_KNIFE error computation the accumulated sign is collected as a
// leave-one-out sum, S - S_i, so that it matches the leave-one-out single-particle measurement M. The
// observables that are collected with an ordinary (full) sum over the ranks, and the printed average
// sign, must instead be normalized by the full sum S = sum_j S_j.

#ifndef DCA_PHYS_DCA_STEP_CLUSTER_SOLVER_CTAUX_FULL_ACCUMULATED_SIGN_HPP
#define DCA_PHYS_DCA_STEP_CLUSTER_SOLVER_CTAUX_FULL_ACCUMULATED_SIGN_HPP

namespace dca {
namespace phys {
namespace solver {
namespace ctaux {
// dca::phys::solver::ctaux::

// Returns the accumulated sign summed over all ranks.
// In: concurrency
//     collected_sign: the accumulated sign as collected for M, after the sums have been resolved
//                     (leave-one-out sum if leave_one_out is true, otherwise the full sum).
//     local_sign:     this rank's accumulated sign.
//     leave_one_out:  whether collected_sign is a leave-one-out sum. Must be equal on all ranks: if
//                     true, the call performs a collective reduction.
// Without leave-one-out collection the collected sign is already the full sum and is returned
// unchanged, without communication.
template <class Concurrency, typename SignType>
SignType fullAccumulatedSign(const Concurrency& concurrency, const SignType& collected_sign,
                             SignType local_sign, const bool leave_one_out) {
  if (!leave_one_out)
    return collected_sign;

  concurrency.sum(local_sign);
  return local_sign;
}

}  // namespace ctaux
}  // namespace solver
}  // namespace phys
}  // namespace dca

#endif  // DCA_PHYS_DCA_STEP_CLUSTER_SOLVER_CTAUX_FULL_ACCUMULATED_SIGN_HPP
