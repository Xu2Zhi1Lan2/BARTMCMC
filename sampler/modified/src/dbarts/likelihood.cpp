// Modified for BARTMCMC on 2026-12-13 to support posterior tree deviance (PTD).
#include "config.hpp"
#include "likelihood.hpp"

#include <cstddef>
#include <cmath>
#include <limits>
#include <vector>

#include <external/io.h>
#include <dbarts/bartFit.hpp>
#include <dbarts/model.hpp>
#include <dbarts/state.hpp>
#include "node.hpp"
#include "tree.hpp"

namespace dbarts {
  using std::size_t;
  
  double computeLogLikelihoodForBranch(const BARTFit& fit, size_t chainNum, const Node& branch, const double* y, double sigma)
  {
    NodeVector bottomVector(branch.getBottomVector());
    size_t numBottomNodes = bottomVector.size();
    
    double logProbability = 0.0;
    for (size_t i = 0; i < numBottomNodes; ++i) {
      const Node& bottomNode(*bottomVector[i]);
      
      if (bottomNode.getNumObservations() == 0) return -10000000.0;
      
      logProbability += fit.model.muPrior->computeLogIntegratedLikelihood(fit, chainNum, fit.state[chainNum].k, bottomNode, y, sigma * sigma);
    }
    
    return logProbability;
  }

  double computePosteriorTreeDeviance(const BARTFit& fit, size_t chainNum, const double* y)
  {
    const State& state = fit.state[chainNum];
    const size_t n = fit.data.numObservations;
    const size_t m = fit.control.numTrees;

    // Butcher's binary-outcome PTD is proportional to minus twice the
    // log prior probability of the tree ensemble.
    double logTreePrior = 0.0;
    for (size_t treeNum = 0; treeNum < m; ++treeNum)
      logTreePrior += fit.model.treePrior->computeTreeLogProbability(fit, state.trees[treeNum]);
    if (fit.control.responseIsBinary) return -2.0 * logTreePrior;

    const NormalPrior* normalPrior = dynamic_cast<const NormalPrior*>(fit.model.muPrior);
    if (normalPrior == NULL || state.sigma <= 0.0 || state.k <= 0.0)
      return std::numeric_limits<double>::quiet_NaN();

    std::vector<NodeVector> leaves(m);
    std::vector<size_t> offsets(m + 1, 0);
    for (size_t treeNum = 0; treeNum < m; ++treeNum) {
      leaves[treeNum] = state.trees[treeNum].getBottomNodes();
      offsets[treeNum + 1] = offsets[treeNum] + leaves[treeNum].size();
    }
    const size_t numLeaves = offsets[m];
    if (numLeaves == 0) return std::numeric_limits<double>::quiet_NaN();

    // Map each observation to one global leaf index for every tree.
    std::vector<size_t> observationLeaves(n * m, numLeaves);
    for (size_t treeNum = 0; treeNum < m; ++treeNum) {
      for (size_t leafNum = 0; leafNum < leaves[treeNum].size(); ++leafNum) {
        const Node& leaf = *leaves[treeNum][leafNum];
        if (leaf.isTop()) {
          for (size_t observationNum = 0; observationNum < n; ++observationNum)
            observationLeaves[observationNum * m + treeNum] = offsets[treeNum] + leafNum;
          continue;
        }
        for (size_t j = 0; j < leaf.getNumObservations(); ++j) {
          if (leaf.observationIndices[j] >= n) {
            ext_printf("PTD invalid observation index %llu (n=%llu)\n",
                       static_cast<unsigned long long>(leaf.observationIndices[j]),
                       static_cast<unsigned long long>(n));
            return std::numeric_limits<double>::quiet_NaN();
          }
          observationLeaves[leaf.observationIndices[j] * m + treeNum] = offsets[treeNum] + leafNum;
        }
      }
    }
    for (size_t i = 0; i < observationLeaves.size(); ++i) {
      if (observationLeaves[i] == numLeaves) {
        ext_printf("PTD missing observation-to-leaf mapping at %llu\n",
                   static_cast<unsigned long long>(i));
        return std::numeric_limits<double>::quiet_NaN();
      }
    }

    const double sigmaSq = state.sigma * state.sigma;
    const double priorSd = normalPrior->getScale() / state.k;
    const double tau = priorSd * priorSd;
    const double inverseTau = 1.0 / tau;

    // A = tau^-1 I + X' D^-1 X and b = X' D^-1 y, where
    // D_ii = sigma^2 / weight_i. Storage is row-major and only the lower
    // triangle is used by the Cholesky factorization below.
    std::vector<double> a(numLeaves * numLeaves, 0.0);
    std::vector<double> b(numLeaves, 0.0);
    double logDetD = 0.0;
    double yDinvY = 0.0;
    for (size_t leaf = 0; leaf < numLeaves; ++leaf)
      a[leaf * numLeaves + leaf] = inverseTau;

    for (size_t i = 0; i < n; ++i) {
      const double weight = fit.data.weights == NULL ? 1.0 : fit.data.weights[i];
      const double dInv = weight / sigmaSq;
      const double d = sigmaSq / weight;
      logDetD += std::log(d);
      yDinvY += y[i] * y[i] * dInv;

      for (size_t tree1 = 0; tree1 < m; ++tree1) {
        const size_t leaf1 = observationLeaves[i * m + tree1];
        b[leaf1] += dInv * y[i];
        for (size_t tree2 = 0; tree2 <= tree1; ++tree2) {
          const size_t leaf2 = observationLeaves[i * m + tree2];
          const size_t row = leaf1 >= leaf2 ? leaf1 : leaf2;
          const size_t col = leaf1 >= leaf2 ? leaf2 : leaf1;
          a[row * numLeaves + col] += dInv;
        }
      }
    }

    // In-place lower-triangular Cholesky decomposition A = LL'.
    double logDetA = 0.0;
    for (size_t row = 0; row < numLeaves; ++row) {
      for (size_t col = 0; col <= row; ++col) {
        double value = a[row * numLeaves + col];
        for (size_t k = 0; k < col; ++k)
          value -= a[row * numLeaves + k] * a[col * numLeaves + k];
        if (row == col) {
          if (!(value > 0.0)) return std::numeric_limits<double>::quiet_NaN();
          a[row * numLeaves + col] = std::sqrt(value);
          logDetA += 2.0 * std::log(a[row * numLeaves + col]);
        } else {
          a[row * numLeaves + col] = value / a[col * numLeaves + col];
        }
      }
    }

    // Solve LL' z = b.
    std::vector<double> z(b);
    for (size_t row = 0; row < numLeaves; ++row) {
      for (size_t col = 0; col < row; ++col)
        z[row] -= a[row * numLeaves + col] * z[col];
      z[row] /= a[row * numLeaves + row];
    }
    for (size_t row = numLeaves; row > 0; --row) {
      const size_t i = row - 1;
      for (size_t col = i + 1; col < numLeaves; ++col)
        z[i] -= a[col * numLeaves + i] * z[col];
      z[i] /= a[i * numLeaves + i];
    }

    double bAinvB = 0.0;
    for (size_t i = 0; i < numLeaves; ++i) bAinvB += b[i] * z[i];

    // log|D + tau XX'| + y'(D + tau XX')^-1 y - 2 log pi(T).
    // The fixed n log(2 pi) term is omitted, as in the dissertation.
    return logDetD + static_cast<double>(numLeaves) * std::log(tau) + logDetA +
      yDinvY - bAinvB - 2.0 * logTreePrior;
  }
}
