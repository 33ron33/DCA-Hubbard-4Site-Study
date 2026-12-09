// Copyright (C) 2026 UT-Battelle, LLC
// All rights reserved.
//
// See LICENSE for terms of usage.
// See CITATION.md for citation guidelines, if DCA++ is used for scientific publications.
//
// Tests the accumulated-sign handling of the CT-AUX solver's collect_measurements(): the sign is
// collected as a leave-one-out sum for the jackknife (normalizes M), while the full-sum observables and
// the printed sign use dca::phys::solver::ctaux::fullAccumulatedSign (the production helper).
//
// The collection sequence below is the one in CtauxClusterSolver::collect_measurements():
//   delayedSum(total_time); delayedSum(Gflop);   [ordinary sums, always scheduled first]
//   sign = local; leaveOneOutSum(sign, true) [jackknife] or delayedSum(sign);
//   M = local;    leaveOneOutSum(M, true)    [jackknife] or delayedSum(M);
//   delayedSum(full-sum observables); resolveSums();
//   full = fullAccumulatedSign(concurrency, sign, local, jackknife);
//   M /= sign; observables /= full; printed sign = full / total measurements.
//
// Valid for any number of MPI processes (registered with 4; also run with 1 and 3).

#include "dca/phys/dca_step/cluster_solver/ctaux/full_accumulated_sign.hpp"

#include <complex>
#include <vector>

#include "gtest/gtest.h"

#include "dca/parallel/mpi_concurrency/mpi_collective_sum.hpp"
#include "dca/testing/minimalist_printer.hpp"

using dca::phys::solver::ctaux::fullAccumulatedSign;

class MPIAccumulatedSignTest : public ::testing::Test {
protected:
  using Domain = dca::func::dmn_0<dca::func::dmn<2, int>>;
  using RealF = dca::func::function<double, Domain>;

  MPIAccumulatedSignTest() {
    n_ = sum_interface_.get_size();
    rank_ = sum_interface_.get_id();
  }

  // Unequal accumulated signs (sum of measurement signs) and observations per rank.
  static double sign(int i) {
    return 5. - 2. * (i % 4);  // 5, 3, 1, -1, 5, ...: all leave-one-out sums nonzero
  }
  static double obs(int i) {
    return 8. + 2. * i;  // 8, 10, 12, 14, ...
  }
  double total(double (*f)(int)) const {
    double s = 0;
    for (int i = 0; i < n_; ++i)
      s += f(i);
    return s;
  }
  double totalWeighted() const {
    double s = 0;
    for (int i = 0; i < n_; ++i)
      s += sign(i) * obs(i);
    return s;
  }

  // As in collect_measurements(), an ordinary delayed sum (total_time_) is scheduled before the sign.
  // On a single rank leaveOneOutSum schedules nothing, and resolveSums() throws on an empty batch.
  void scheduleOrdinarySums() {
    time_ = 1.;
    sum_interface_.delayedSum(time_);
  }

  int n_;
  int rank_;
  double time_ = 0;
  dca::parallel::MPICollectiveSum sum_interface_;
};

TEST_F(MPIAccumulatedSignTest, SimultaneousFullAndLeaveOneOutSign) {
  const double local = sign(rank_);
  double collected = local;
  scheduleOrdinarySums();
  sum_interface_.leaveOneOutSum(collected, true);
  sum_interface_.resolveSums();
  const double full = fullAccumulatedSign(sum_interface_, collected, local, true);

  const double S = total(sign);
  EXPECT_DOUBLE_EQ(S, full);
  // leaveOneOutSum is a no-op on a single rank.
  EXPECT_DOUBLE_EQ(n_ > 1 ? S - local : local, collected);
}

TEST_F(MPIAccumulatedSignTest, FullSumObservablesUseFullSign) {
  // Sign-weighted full-sum observable, e.g. charge cluster moment: A_i = S_i * x_i.
  const double local = sign(rank_);
  double collected = local;
  RealF A;
  A(0) = sign(rank_) * obs(rank_);
  A(1) = sign(rank_);  // sign-weighted constant 1

  scheduleOrdinarySums();
  sum_interface_.leaveOneOutSum(collected, true);
  sum_interface_.delayedSum(A);
  sum_interface_.resolveSums();
  const double full = fullAccumulatedSign(sum_interface_, collected, local, true);
  A /= full;

  EXPECT_DOUBLE_EQ(totalWeighted() / total(sign), A(0));
  EXPECT_DOUBLE_EQ(1., A(1));
  if (n_ > 1)  // the defect being fixed: dividing by the leave-one-out sign
    EXPECT_NE(totalWeighted() / (total(sign) - local), A(0));
}

TEST_F(MPIAccumulatedSignTest, LeaveOneOutMeasurementKeepsLeaveOneOutSign) {
  const double local = sign(rank_);
  double collected = local;
  RealF M;
  M(0) = sign(rank_) * obs(rank_);
  M(1) = sign(rank_);

  scheduleOrdinarySums();
  sum_interface_.leaveOneOutSum(collected, true);
  sum_interface_.leaveOneOutSum(M, true);
  sum_interface_.resolveSums();
  const double full = fullAccumulatedSign(sum_interface_, collected, local, true);
  M /= collected;

  const double S = total(sign), A = totalWeighted();
  if (n_ > 1) {
    EXPECT_DOUBLE_EQ((A - sign(rank_) * obs(rank_)) / (S - local), M(0));
  }
  else {
    EXPECT_DOUBLE_EQ(obs(0), M(0));
  }
  EXPECT_DOUBLE_EQ(1., M(1));
  EXPECT_DOUBLE_EQ(S, full);
}

TEST_F(MPIAccumulatedSignTest, EqualSignsPrintedSign) {
  // Sign 1, equal workloads (25,000 measurements per rank).
  const int meas_per_rank = 25000;
  const double local = meas_per_rank;
  double collected = local;
  RealF A;
  A(0) = local * 0.1325;  // constant observable
  scheduleOrdinarySums();
  sum_interface_.leaveOneOutSum(collected, true);
  sum_interface_.delayedSum(A);
  sum_interface_.resolveSums();
  const double full = fullAccumulatedSign(sum_interface_, collected, local, true);
  A /= full;

  const double total_meas = double(meas_per_rank) * n_;
  EXPECT_DOUBLE_EQ(1., full / total_meas);  // corrected printed sign
  EXPECT_DOUBLE_EQ(0.1325, A(0));
  if (n_ > 1)
    EXPECT_DOUBLE_EQ(double(n_ - 1) / n_, collected / total_meas);  // old printed sign (0.75 at n = 4)
}

TEST_F(MPIAccumulatedSignTest, NonJackknifeUnchanged) {
  // Ordinary collection: the collected sign is the full sum and is returned unchanged.
  const double local = sign(rank_);
  double collected = local;
  RealF A, M;
  A(0) = M(0) = sign(rank_) * obs(rank_);
  scheduleOrdinarySums();
  sum_interface_.delayedSum(collected);
  sum_interface_.delayedSum(M);
  sum_interface_.delayedSum(A);
  sum_interface_.resolveSums();
  const double full = fullAccumulatedSign(sum_interface_, collected, local, false);

  EXPECT_EQ(collected, full);  // bitwise: same object value, no new reduction
  EXPECT_DOUBLE_EQ(total(sign), full);
  M /= collected;
  A /= full;
  EXPECT_EQ(M(0), A(0));
  EXPECT_DOUBLE_EQ(totalWeighted() / total(sign), A(0));
}

TEST_F(MPIAccumulatedSignTest, ComplexPhase) {
  // Complex phase (complex_g0 builds): the same logic with std::complex<double>.
  using C = std::complex<double>;
  const C local(sign(rank_), 0.5 * rank_);
  C collected = local;
  scheduleOrdinarySums();
  sum_interface_.leaveOneOutSum(collected, true);
  sum_interface_.resolveSums();
  const C full = fullAccumulatedSign(sum_interface_, collected, local, true);

  C S = 0;
  for (int i = 0; i < n_; ++i)
    S += C(sign(i), 0.5 * i);
  EXPECT_DOUBLE_EQ(S.real(), full.real());
  EXPECT_DOUBLE_EQ(S.imag(), full.imag());
}

int main(int argc, char** argv) {
  int result = 0;

  MPI_Init(&argc, &argv);
  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  ::testing::InitGoogleTest(&argc, argv);

  ::testing::TestEventListeners& listeners = ::testing::UnitTest::GetInstance()->listeners();
  if (rank != 0) {
    delete listeners.Release(listeners.default_result_printer());
    listeners.Append(new dca::testing::MinimalistPrinter);
  }

  result = RUN_ALL_TESTS();

  MPI_Finalize();

  return result;
}
