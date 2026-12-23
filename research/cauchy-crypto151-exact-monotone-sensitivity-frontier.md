# Exact exchangeable sensitivity moment extremizers for monotone cube cuts

Crypto rotation 000151 (192/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000151-majority-superquadratic-formulas) and opening tex/chains.tex on monotone maximal chains. This is an independent extremal theorem for Boolean cube cuts; it is not the source's formula-size proof or a result about secret sharing.

Let f be a nonconstant monotone Boolean function on the n-cube; s_f(x)=number of sensitive coordinates. Let mu be any exchangeable probability law with per-vertex mass p_k at weight k (so sum_k binom(n,k)p_k=1). For alpha>=1 define M_alpha(f)=E_mu s_f(x)^alpha.

## Exact optimum over monotone functions

For every such law and exponent,

    max_f M_alpha(f) = max_(0<=k<n) T_k,

where

    T_k = binom(n,k)(n-k)^alpha p_k
          + binom(n,k+1)(k+1)^alpha p_(k+1).

Each T_k is attained by threshold f=1[weight>=k+1]. If alpha>1 and all p_k>0, the only maximizers are thresholds at maximizing k (including ties).

Proof. Let E_k count sensitive edges between levels k and k+1. A monotone function switches exactly once along any maximal increasing chain from the empty set to the full set. A uniform chain crosses any given such edge with probability 1/[binom(n,k)(n-k)] (first choose its lower endpoint uniformly, then one of its n-k upward edges). Thus

    sum_k E_k/[binom(n,k)(n-k)] = 1.

At a false vertex of weight k all sensitive edges go upwards, so s<=n-k and s^alpha<=s(n-k)^(alpha-1). At a true vertex of weight k+1 they all go downwards, so s^alpha<=s(k+1)^(alpha-1). Grouping by edges gives

    M_alpha(f) <= sum_k [E_k/(binom(n,k)(n-k))] T_k <= max T_k.

A full threshold boundary saturates these inequalities, proving the formula. With alpha>1 and positive masses, an equality function must have every nonzero-sensitive vertex saturated. If one edge between k,k+1 is sensitive, its lower endpoint must have every upward edge sensitive, and those upper endpoints must have every downward edge sensitive; propagation fills the entire connected inclusion graph between the levels. All level-k vertices are therefore false and all level-(k+1) vertices true. Monotonicity fixes all remaining levels and gives exactly that threshold.

More quantitatively the deficit from max T is exactly the sum of two nonnegative parts: the chain-boundary probabilities weighted by max T-T_k and the sum over vertices with s>0 of p_|x| s(x)[L(x)^(alpha-1)-s(x)^(alpha-1)], where L=n-|x| on false vertices, L=|x| on true vertices. This separates badly located boundaries from unsaturated local boundary degrees.

## For fair bits, majority is optimal for 1<=alpha<=3, uniquely among non-tied thresholds and among all cuts when alpha>1

For uniform mu, T_k is n/2^n times binom(n-1,k) [(n-k)^beta+(k+1)^beta], beta=alpha-1. Its symmetry is k<->n-1-k. We show strict increase until the middle (allowing the symmetric central tie). Put a=n-k and b=k+1 with a>=b+1. Adjacent ratio is

    T_(k+1)/T_k = (a-1)/b * ((a-1)^beta+(b+1)^beta)/(a^beta+b^beta).

When 0<=beta<=1, the power sum cannot decrease under this balancing step. When 1<=beta<=2, its loss ratio is bounded by the loss ratio at beta=2. For fixed c=(a+b)/2, write S_beta(t)=(c+t)^beta+(c-t)^beta for 0<=t<c. The logarithmic derivative in t is beta/(c-t) times (R^(beta-1)-1)/(R^beta+1), R=(c+t)/(c-t)>=1. It is nondecreasing in beta>=1: differentiate the fraction, obtaining a nonnegative numerator log(R)(R^(beta-1)+R^beta). Integrating between the two imbalance values proves the claimed comparison of ratios (at the central mirrored step the sums simply agree).

For beta=2, set delta=a-b-1>=0. The required inequality is

    (b+delta)[(b+delta)^2+(b+1)^2]
      >= b[(b+1+delta)^2+b^2].

Equality at delta=0, derivative of the difference with respect to delta is 2b²+4b delta+3delta²+1>0. Hence T increases strictly except at the symmetric central tie, and for alpha>1 the maximizers are precisely the middle threshold(s). In particular the exponent 2.5 from the source's monotone sensitivity motif lies within this exact majority-extremal interval.

For larger alpha the formula remains exact, but the optimum can move toward the tails. For any n>=3 the OR/AND endpoint has sensitivity n at a vertex; all interior thresholds have smaller largest sensitivity, so for sufficiently large alpha only the endpoint thresholds maximize. The result does not assume a single crossover.

## Verification

Enumerated every monotone function via its minimal true antichain for n=1..5 (7778 total including constants), and evaluated the 15 combinations of Bernoulli p in {.2,.5,.8} and alpha in {1,1.5,2.5,3,5}. All 116,670 scores satisfy the exact threshold frontier. Separately checked central optimality through n=12 at beta=0,.5,1,1.5,2. Algebra proves arbitrary exchangeable laws and all n.

## Archive crosswalk

* [Signed maximal-chain carry crossing law](https://github.com/eliottcassidy2000/math/commit/67af2ba8da26f47e35d5ede5372230905e89c77c) counts how many physical weight-bit transitions one chain can hit. For a monotone threshold the transition count is exactly one, yielding the normalized chain-edge measure here.
* [Guarded complement Sperner budget](https://github.com/eliottcassidy2000/math/commit/f0a6e3ff51a27837aa66473dbc161d6e94871ced) prices disjoint block interfaces by reciprocal central binomial capacities. The present sensitivity bound also has an exact probability budget, but on uniform chain edge crossings rather than guard intervals.
* [Robust tournament exit lists/Ferrers safe chains](https://github.com/eliottcassidy2000/abstract-structures/commit/57106ec94ae16cd04df7c650ece2c7f3254a6625) uses chains in an out-neighborhood inclusion poset. The Boolean monotone cut proof isolates precisely the property that must be replaced for a general tournament poset: a known chain-edge measure, and connectedness of the adjacent-level bipartite graphs.
* [Peer weighted spectral sensitivity composition](https://github.com/eliottcassidy2000/math/commit/5c556a4e2e52089bb24e29ce454a2b6ddd092fa3) gives an exact operator norm for disjoint-block Boolean predicates. The new result is instead an exchangeable moment extremum, which can serve as a separate calibration on a monotone outer predicate.

The sharp moment extremum is established. Formula-size additivity, arbitrary tournament structures, and Chan–Pak/Erdős #151 remain open.
