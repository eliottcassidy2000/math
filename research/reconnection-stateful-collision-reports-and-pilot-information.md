# Stateful pairing reports: no label names, no loss of likelihood

The [fixed-pool law](https://github.com/eliottcassidy2000/math/blob/982ae1b5889ef2093ab8d4546ae90ef083f68809/research/reconnection-pooling-exact-information-budget.md), [noisy read law](https://github.com/eliottcassidy2000/abstract-structures/blob/257b6c2e3964a7b6315d0d8a13341dcb82be99a5/marked-matching-walk/noisy-port-fourth-power-information.md), and [rotating-pool law](https://github.com/eliottcassidy2000/math/blob/8ece98298f0d85028c2db2236fb9668a82c6e5f4/research/reconnection-rotating-pools-projector-overlap.md) all use channels that do not know the previous raw labels. Allow the sender, not the receiver, to know them. The resulting budget changes even at the same critical scale.

## 1. An exact sufficient streaming report

For q equal-sized components compare iid uniform labels H and the symmetric Pólya urn R with initial weight η>0 per label and unit reinforcement. At time t report only C_t, the number of **previous** times the current label occurred. Do not report its name. The full likelihood ratio is exactly
```
dR/dH = product_t [q(η+C_t)/(qη+t−1)].
```
So the C_t report retains full total variation, not just its infinitesimal score, for every η and every finite word length. The total collision score is the sum of q C_t−(t−1), as in the static calculation. The reports do not identify the actual pairing or the label word. For arbitrary known positive initial weights, reporting the pair (initial weight of the current label, C_t) similarly retains the full likelihood against iid calibrated proportions, though that initial-weight class could itself be identifying.

This is a low communication cost, not a claim of low **acquisition** cost. With unary length 1+C_t and k draws, the mean number of transmitted bits per draw is
```
1 + ((k−1)/2) P(X_1=X_2).
```
The pair probability is 1/q for H and (η+1)/(qη+1) for R, by exchangeability or the urn product. Thus for k=O(q) and η bounded below, the communication averages O(1) bits a draw; at k/q→1 and η→∞, it tends to 3/2 under both. This does not contradict fourth-power loss or projector overlap: the report partition depends on the actual, not merely reported, past.

## 2. If raw labels are available only during a pilot

Under H, reveal the first a full labels. Let N_i be their occupancies and use a partition chosen from the pilot to report each of the next b labels. For a uniform q-label reference, put g(i)=qN_i−a and let Q be the conditional-mean projection onto that partition. If r is its number of nonempty bins, the exact variance of the predicted (whole-word) collision score is
```
binom(a,2)(q−1) + b E[||Qg||²] + binom(b,2) E[r−1].
```
The score splits into within-pilot, crossing, and within-tail pairs. Conditional on the pilot, the first part is fixed, the crossing part becomes a sum of Qg over tail draws, and the last part is the centered two-sample kernel on pooled tail labels. The latter is centered in either coordinate, so is orthogonal to the crossing part; conditional centering also makes both orthogonal to the first part. This proves the formula.

Grouping labels by their **pilot count** keeps the full crossing score, since g is constant on each such bin. This is necessary for retaining the full crossing score with a common partition, up to splitting bins. The number of bins is at most floor((1+sqrt(1+8a))/2), since r distinct nonnegative occupancies sum to at least 0+1+...+(r−1). Also E||g||²=a(q−1). Consequently when a/(a+b)→α and a+b is of order q, this simple scheme retains an exact asymptotic fraction 2α−α² of the original score variance, even with o(q) bins in the tail. The score claim alone does not establish a pilot-scheme TV limit. Checked by enumerating 32,798 full pilot/tail paths over q=2…5 and a,b=1…3.

## Historical crosswalk and scope

- The [Paley line occupancy experiment](https://github.com/eliottcassidy2000/math/blob/28d8309dff633b0eff5e4282d7f0e49fbf17909f/05-knowledge/results/paley_line_probe_critical_window_poisson_20261211.md) similarly has a count statistic that can distinguish a law while leaving underlying root identities unrecoverable. Its Poisson limit does not imply this urn's path likelihood; the exact factorization above is the reason no detection power is lost.
- The [Zeckendorf nonconsecutivity archive](https://github.com/eliottcassidy2000/math/blob/bf43e53e41a80db15bc8dc49950ab2098aaefad5/07-reflections/zeckendorf-non-consecutivity-pairing.md) keeps a mediator between two endpoints. Here the analogous missing coordinate is a state shared by both ends of a collision, not a graph-independent set; substituting a fixed marginal read for that state fails.
- The [chessboard weave census](https://github.com/eliottcassidy2000/math/blob/6df5f0c1b267d97d59209f77555b5484d7a32172/04-computation/experiments/chessboard_weave_20261006_census.out) records a ring-incidence matrix, with distinct destination-ring profiles despite common local reach counts. The concrete transfer is to expose the row category relevant to the test at each move. Unlike this symmetric urn, neither the chess walk nor the Gilbreath wall comes with an exchangeable likelihood depending only on encounter multiplicities. For Gilbreath the analogous next test must use a statistic computable from available prime marks, not assume access to the comparison bits it tries to replace.
