# Run from the repository root after sampler/install.R.
args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args)) args[[1L]] else "simulation/Rlib"
library(dbarts, lib.loc = lib)

# Each predictor has cuts at 1 and 2. All three trees partition the data
# into singletons. Letters denote (root rule, left child rule).
# A = (x1 <= 2, x1 <= 1), B = (x1 <= 2, x2 <= 1),
# D = (x2 <= 2, x1 <= 1). A -> D changes a rule with a descendant.
x <- cbind(c(0, 1.5, 3), c(0, 3, 1.5))
y <- c(-0.5, 0.5, 0)
count_transitions <- function(seed, weights) {
  n <- 100100L
  ctl <- dbartsControl(n.trees = 1L, n.burn = 0L, n.samples = n, n.cuts = 2L,
                       n.threads = 1L, n.chains = 1L, keepTrees = TRUE,
                       rngSeed = seed, updateState = FALSE)
  sampler <- dbarts(x, y, control = ctl, n.samples = n,
                    tree.prior = cgm(2, 0.95, split.probs = weights),
                    node.prior = normal(2), resid.prior = fixed(1), sigma = 1,
                    proposal.probs = c(birth_death = 0.5, swap = 0.1,
                                       change = 0.4, birth = 0.5))
  draws <- sampler$run(updateState = FALSE)
  stopifnot(all(draws$sigma == 1))
  tt <- sampler$getTrees()
  last <- which(diff(c(tt$sample, 0)) != 0)
  first <- c(1L, head(last, -1L) + 1L)
  stopifnot(length(first) == n, all(tt$n > 0), all(tt$n[first] == 3L))
  # Encode the two rules of trees that split the left child.
  rules <- 10L * tt$var + round(tt$value)
  idx <- which(last - first == 4L)
  idx <- idx[tt$var[first[idx] + 1L] > 0]
  states <- integer(n)
  states[idx] <- 100L * rules[first[idx]] + rules[first[idx] + 1L]
  states <- states[-seq_len(100L)]
  from <- head(states, -1L)
  to <- tail(states, -1L)
  c(A = sum(from == 1211), B = sum(from == 1221), D = sum(from == 2211),
    AB = sum(from == 1211 & to == 1221), BA = sum(from == 1221 & to == 1211),
    AD = sum(from == 1211 & to == 2211), DA = sum(from == 2211 & to == 1211))
}

check_change <- function(weights) {
  # With default weights use the unweighted code path in the prior.
  split <- if (weights[1] == 0.5) NULL else weights
  counts <- rowSums(sapply(1:10, function(k) count_transitions(130L + 19L * k, split)))
  # Both directions have unit acceptance. The proposal picks change
  # with probability 0.4, one of two internal nodes and then a variable.
  # x2 has two compatible cuts, x1 has only one in the reverse move.
  expected <- 0.4 * 0.5 * rep(c(weights[2] / 2, weights[1]), 2)
  visits <- counts[c("A", "B", "A", "D")]
  observed <- counts[c("AB", "BA", "AD", "DA")] / visits
  target <- 2 * weights[1] / weights[2]
  ratio <- unname(counts["A"] / counts["B"])
  print(rbind(expected, observed))
  cat(sprintf("A/B frequency ratio %.4f (target %.4f)\n", ratio, target))
  # Conservative Monte Carlo tolerances for the fixed seeds.
  se <- sqrt(expected * (1 - expected) / visits)
  stopifnot(min(visits) > 3000, all(abs(observed - expected) < 6 * se),
            abs(ratio / target - 1) < 0.15)
}
check_change(c(0.5, 0.5))
check_change(c(0.4, 0.6))
message("Change move checks passed.")
