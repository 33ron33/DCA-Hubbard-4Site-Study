// Copyright (C) 2026 UT-Battelle, LLC
// All rights reserved.
//
// See LICENSE for terms of usage.
// See CITATION.md for citation guidelines, if DCA++ is used for scientific publications.
//
// Deterministic tests of the MPI leave-one-out sums and of the jackknife error, using the
// leave-one-out pattern of the CT-AUX solver (numerator function and accumulated sign collected in
// one delayed batch, then divided).
//
// This test only passes for 4 MPI processes.
//
// Rank observations x_i = 8, 10, 12, 14. Full mean 11. Leave-one-out means 12, 34/3, 32/3, 10.
// Jackknife standard error sqrt((n-1)/n * sum_i (xbar_(i) - xbar)^2) = sqrt(5/3).

#include "dca/parallel/mpi_concurrency/mpi_collective_sum.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <numeric>

#include "gtest/gtest.h"

#include "dca/testing/minimalist_printer.hpp"

namespace {
constexpr int n_ranks = 4;
constexpr std::array<double, n_ranks> x{8., 10., 12., 14.};
constexpr std::array<double, n_ranks> loo_mean{12., 34. / 3., 32. / 3., 10.};
constexpr double x_sum = 44.;
constexpr double x_mean = 11.;
const double jackknife_se = std::sqrt(5. / 3.);  // = 1.2909944487358056
}  // namespace

class MPIJackknifeTest : public ::testing::Test {
protected:
  using Domain = dca::func::dmn_0<dca::func::dmn<2, int>>;
  using RealF = dca::func::function<double, Domain>;
  using CmplxF = dca::func::function<std::complex<double>, Domain>;

  MPIJackknifeTest() {
    size_ = sum_interface_.get_size();
    rank_ = sum_interface_.get_id();
  }

  void SetUp() override {
    ASSERT_EQ(n_ranks, size_) << "This test requires exactly 4 MPI processes.";
  }

  int size_;
  int rank_;
  dca::parallel::MPICollectiveSum sum_interface_;
};

TEST_F(MPIJackknifeTest, ReferenceValues) {
  // Pins the numbers quoted above independently of MPI.
  for (int i = 0; i < n_ranks; ++i)
    EXPECT_DOUBLE_EQ(loo_mean[i], (x_sum - x[i]) / (n_ranks - 1));
  double ss = 0.;
  for (int i = 0; i < n_ranks; ++i)
    ss += (loo_mean[i] - x_mean) * (loo_mean[i] - x_mean);
  EXPECT_DOUBLE_EQ(jackknife_se, std::sqrt(double(n_ranks - 1) / n_ranks * ss));
  EXPECT_NEAR(1.290994449, jackknife_se, 1e-9);
}

TEST_F(MPIJackknifeTest, LeaveOneOutSumScalarImmediateAndDelayed) {
  double immediate = x[rank_];
  sum_interface_.leaveOneOutSum(immediate);

  double delayed = x[rank_];
  sum_interface_.leaveOneOutSum(delayed, true);
  sum_interface_.resolveSums();

  double avg = x[rank_];
  sum_interface_.leaveOneOutAvg(avg);

  EXPECT_DOUBLE_EQ(x_sum - x[rank_], immediate);
  EXPECT_DOUBLE_EQ(x_sum - x[rank_], delayed);
  EXPECT_DOUBLE_EQ(loo_mean[rank_], avg);
}

TEST_F(MPIJackknifeTest, LeaveOneOutSumRealFunctionImmediateAndDelayed) {
  RealF immediate, delayed;
  immediate(0) = delayed(0) = x[rank_];
  immediate(1) = delayed(1) = 1.;

  sum_interface_.leaveOneOutSum(immediate);
  sum_interface_.leaveOneOutSum(delayed, true);  // Regression: the delayed path summed everything.
  sum_interface_.resolveSums();

  EXPECT_DOUBLE_EQ(x_sum - x[rank_], immediate(0));
  EXPECT_DOUBLE_EQ(n_ranks - 1., immediate(1));
  EXPECT_DOUBLE_EQ(x_sum - x[rank_], delayed(0));
  EXPECT_DOUBLE_EQ(n_ranks - 1., delayed(1));
}

TEST_F(MPIJackknifeTest, LeaveOneOutSumComplexFunctionImmediateAndDelayed) {
  CmplxF immediate, delayed;
  immediate(0) = delayed(0) = std::complex<double>(x[rank_], -2. * x[rank_]);
  immediate(1) = delayed(1) = std::complex<double>(1., 0.5);

  sum_interface_.leaveOneOutSum(immediate);
  sum_interface_.leaveOneOutSum(delayed, true);
  sum_interface_.resolveSums();

  for (const CmplxF* f : {&immediate, &delayed}) {
    EXPECT_DOUBLE_EQ(x_sum - x[rank_], (*f)(0).real());
    EXPECT_DOUBLE_EQ(-2. * (x_sum - x[rank_]), (*f)(0).imag());
    EXPECT_DOUBLE_EQ(n_ranks - 1., (*f)(1).real());
    EXPECT_DOUBLE_EQ(0.5 * (n_ranks - 1.), (*f)(1).imag());
  }
}

TEST_F(MPIJackknifeTest, MixedDelayedBatchKeepsOrdinarySums) {
  // Ordinary and leave-one-out reductions resolved together: only the leave-one-out entries
  // drop the local value.
  RealF full_f, loo_f;
  full_f(0) = loo_f(0) = x[rank_];
  full_f(1) = loo_f(1) = rank_;
  double full_s = x[rank_], loo_s = x[rank_];
  CmplxF full_c, loo_c;
  full_c(0) = loo_c(0) = std::complex<double>(x[rank_], 1.);
  full_c(1) = loo_c(1) = std::complex<double>(0., x[rank_]);

  sum_interface_.delayedSum(full_f);
  sum_interface_.leaveOneOutSum(loo_f, true);
  sum_interface_.delayedSum(full_s);
  sum_interface_.leaveOneOutSum(loo_s, true);
  sum_interface_.delayedSum(full_c);
  sum_interface_.leaveOneOutSum(loo_c, true);
  sum_interface_.resolveSums();

  const double rank_sum = n_ranks * (n_ranks - 1) / 2.;
  EXPECT_DOUBLE_EQ(x_sum, full_f(0));
  EXPECT_DOUBLE_EQ(rank_sum, full_f(1));
  EXPECT_DOUBLE_EQ(x_sum, full_s);
  EXPECT_DOUBLE_EQ(x_sum, full_c(0).real());
  EXPECT_DOUBLE_EQ(n_ranks, full_c(0).imag());
  EXPECT_DOUBLE_EQ(x_sum, full_c(1).imag());

  EXPECT_DOUBLE_EQ(x_sum - x[rank_], loo_f(0));
  EXPECT_DOUBLE_EQ(rank_sum - rank_, loo_f(1));
  EXPECT_DOUBLE_EQ(x_sum - x[rank_], loo_s);
  EXPECT_DOUBLE_EQ(x_sum - x[rank_], loo_c(0).real());
  EXPECT_DOUBLE_EQ(n_ranks - 1., loo_c(0).imag());
  EXPECT_DOUBLE_EQ(x_sum - x[rank_], loo_c(1).imag());
}

TEST_F(MPIJackknifeTest, JackknifeErrorOfLeaveOneOutEstimatesReal) {
  RealF f;
  f(0) = loo_mean[rank_];
  f(1) = 3.;  // identical on all ranks -> zero error

  const RealF f_copy(f);
  const auto err_keep = sum_interface_.jackknifeError(f, false);
  EXPECT_DOUBLE_EQ(f_copy(0), f(0));
  EXPECT_DOUBLE_EQ(jackknife_se, err_keep(0));
  EXPECT_NEAR(0., err_keep(1), 1e-14);

  const auto err = sum_interface_.jackknifeError(f, true);
  EXPECT_DOUBLE_EQ(jackknife_se, err(0));
  EXPECT_DOUBLE_EQ(x_mean, f(0));  // average of leave-one-out means = full mean
  EXPECT_DOUBLE_EQ(3., f(1));
}

TEST_F(MPIJackknifeTest, JackknifeErrorOfLeaveOneOutEstimatesComplex) {
  // Real and imaginary parts are treated independently.
  CmplxF f;
  f(0) = std::complex<double>(loo_mean[rank_], -3. * loo_mean[rank_]);
  f(1) = std::complex<double>(2., loo_mean[rank_]);

  const auto err = sum_interface_.jackknifeError(f, true);
  EXPECT_DOUBLE_EQ(jackknife_se, err(0).real());
  EXPECT_DOUBLE_EQ(3. * jackknife_se, err(0).imag());
  EXPECT_NEAR(0., err(1).real(), 1e-14);
  EXPECT_DOUBLE_EQ(jackknife_se, err(1).imag());
  EXPECT_DOUBLE_EQ(x_mean, f(0).real());
  EXPECT_DOUBLE_EQ(-3. * x_mean, f(0).imag());
  EXPECT_DOUBLE_EQ(x_mean, f(1).imag());
}

// CT-AUX pattern (ctaux_cluster_solver.hpp, collect_measurements): sign * M and the accumulated sign
// are collected with leaveOneOutSum(.., true) in one delayed batch, then M /= sign.
TEST_F(MPIJackknifeTest, CtauxPatternEqualSigns) {
  const double sign_local = 25000.;  // equal workloads, sign 1
  CmplxF M;                          // sign-weighted sum: sign_local * observation
  M(0) = std::complex<double>(sign_local * x[rank_], -sign_local * x[rank_]);
  M(1) = std::complex<double>(sign_local * 2., 0.);
  double sign = sign_local;

  sum_interface_.leaveOneOutSum(sign, true);
  sum_interface_.leaveOneOutSum(M, true);
  sum_interface_.resolveSums();
  M /= std::complex<double>(sign, 0.);

  EXPECT_DOUBLE_EQ(sign_local * (n_ranks - 1), sign);
  EXPECT_DOUBLE_EQ(loo_mean[rank_], M(0).real());  // not the n/(n-1)-scaled full mean
  EXPECT_DOUBLE_EQ(-loo_mean[rank_], M(0).imag());
  EXPECT_DOUBLE_EQ(2., M(1).real());

  const auto err = sum_interface_.jackknifeError(M, true);
  EXPECT_DOUBLE_EQ(jackknife_se, err(0).real());
  EXPECT_DOUBLE_EQ(jackknife_se, err(0).imag());
  EXPECT_NEAR(0., err(1).real(), 1e-14);
  EXPECT_DOUBLE_EQ(x_mean, M(0).real());
  EXPECT_DOUBLE_EQ(-x_mean, M(0).imag());
}

TEST_F(MPIJackknifeTest, CtauxPatternUnequalSigns) {
  // Unequal accumulated signs (e.g. unequal workloads or sign problems). Each rank's
  // leave-one-out estimate is (sum_j A_j - A_i) / (sum_j S_j - S_i), A_j = S_j * x_j.
  constexpr std::array<double, n_ranks> S{5., 3., 2., -1.};
  std::array<double, n_ranks> A;
  for (int i = 0; i < n_ranks; ++i)
    A[i] = S[i] * x[i];
  const double S_sum = std::accumulate(S.begin(), S.end(), 0.);
  const double A_sum = std::accumulate(A.begin(), A.end(), 0.);
  std::array<double, n_ranks> ratio;
  for (int i = 0; i < n_ranks; ++i)
    ratio[i] = (A_sum - A[i]) / (S_sum - S[i]);
  const double ratio_avg = std::accumulate(ratio.begin(), ratio.end(), 0.) / n_ranks;
  double ss = 0.;
  for (int i = 0; i < n_ranks; ++i)
    ss += (ratio[i] - ratio_avg) * (ratio[i] - ratio_avg);
  const double expected_err = std::sqrt(double(n_ranks - 1) / n_ranks * ss);

  RealF M;
  M(0) = A[rank_];
  M(1) = S[rank_];  // sign-weighted constant 1
  double sign = S[rank_];

  sum_interface_.leaveOneOutSum(sign, true);
  sum_interface_.leaveOneOutSum(M, true);
  sum_interface_.resolveSums();
  M /= sign;

  EXPECT_DOUBLE_EQ(S_sum - S[rank_], sign);
  EXPECT_DOUBLE_EQ(ratio[rank_], M(0));
  EXPECT_DOUBLE_EQ(1., M(1));

  const auto err = sum_interface_.jackknifeError(M, true);
  EXPECT_DOUBLE_EQ(expected_err, err(0));
  EXPECT_NEAR(0., err(1), 1e-14);
  EXPECT_DOUBLE_EQ(ratio_avg, M(0));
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
