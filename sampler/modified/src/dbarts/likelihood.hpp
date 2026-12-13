// Modified for BARTMCMC on 2026-12-13 to support posterior tree deviance (PTD).
#ifndef DBARTS_LIKELIHOOD_HPP
#define DBARTS_LIKELIHOOD_HPP

#include <cstddef>

namespace dbarts {
  struct BARTFit;
  struct Node;
  
  double computeLogLikelihoodForBranch(const BARTFit& fit, std::size_t chainNum, const Node& branch, const double* y, double sigma);
  double computePosteriorTreeDeviance(const BARTFit& fit, std::size_t chainNum, const double* y);
}

#endif
