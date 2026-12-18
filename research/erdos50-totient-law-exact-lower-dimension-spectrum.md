# The totient law has an exact spectrum of lower local dimensions

Let ν be the law of X=Σ B_p log(p/(p−1)), with independent P(B_p=1)=1/p. Define d_-(x)=liminf_(r↓0) log ν([x−r,x+r])/log r. For each s∈[0,1] and every open interval I⊂(0,∞),
```
dim_H {x∈I : d_-(x)=s} = s.
```
Equivalently the set where the centered slope has upper logarithmic exponent β has Hausdorff dimension 1−β for 0≤β≤1. This separates the strength of a slope spike from how many addresses exhibit it. It does not settle [Erdős 50](https://www.erdosproblems.com/50): a positive finite derivative would lie in the exponent-zero stratum, whose dimension is one.

## Upper bound for any measure

For any t>s each point with d_-(x)≤s has arbitrarily small centered intervals with ν-mass ≥ r^t. Select disjoint such intervals by the 5r covering lemma; their fivefold enlargements cover the bounded stratum and the sum of their t-costs is bounded by an absolute constant times total ν-mass. Thus dim_H{d_-≤s}≤s after taking t↓s. Also {d_-<s} is a countable union of such lower-dimensional sets, with cutoffs t<s.

## Lower bound using Weil's prime cylinders

For 0<s<1, take A=1+1/s>2 and use the [one-prime-per-scale construction](https://github.com/eliottcassidy2000/math/blob/9e76eb41ed59d1876ef4c6b08a1af85f8215c59c/research/weil-erdos50-full-dimension-explicit-no-finite-slope-set.md) inside I. Thus L_j=log P_j and L_(j+1)=A L_j. Specify one prime in each [P_j,2P_j], together with a fixed finite initial core. At a point of this construction, the first j choices and the absence of all other selections up to Y≈P_(j+1) give mass at least exp(−Σ_(i≤j)L_i+o(L_j)) in a centered window of radius r≈1/P_(j+1). Since Σ_(i≤j)L_i/L_(j+1)→s, every constructed point has d_-≤s.

Use the same product measure σ that picks each prime in its interval uniformly. It has an all-exponents Frostman estimate σ(B(x,r))=O_t(r^t) for every t<s, as in the linked proof: each level-j cylinder has mass 1/N_j, log N_j=Σ_(i≤j)L_i+o(L_j), and distinct such cylinders are separated by ≫P_j^−2. Interpolate between P_(j+1)^−1 and P_j^−1 using the bound (1+rP_j²)/N_j. Therefore σ gives no mass to any set of dimension strictly below s. The countable union {d_-<s} is σ-null, which extracts the *exact* level s with full σ-mass. Its dimension is at least s.

## Endpoints

For s=1, use the same construction with L_(j+1)=2L_j+√L_j, not constant A. Then P_(j+1)/P_j²→∞, keeping the separation proof intact. Also both Σ_(i≤j)L_i/L_(j+1)→1 and Σ_(i≤j)L_i/L_j→2, since successive ratios tend to 2 and are at least 2. The core and interpolation estimates thus work with every t<1 and extract the exact level 1. For s=0 the [empty-block argument](https://github.com/eliottcassidy2000/math/blob/c054dd1545b5deabde5b72172e11ccd9fac67285/research/erdos50-heavy-prime-cylinders-liouville-and-maximal-local-spikes.md) gives a full-ν set, meeting every I because finite log cores are dense and have neighborhoods of positive ν-mass. The universal upper bound makes that level zero-dimensional. The logarithmic-to-totient coordinate change is locally bi-Lipschitz, so the spectrum is unchanged on each interior interval.
