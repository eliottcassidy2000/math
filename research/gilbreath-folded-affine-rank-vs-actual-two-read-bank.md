# An exact small bank for sparse folded languages, without filling the affine hull

The [folded NFA affine-rank calculation](https://github.com/eliottcassidy2000/math/blob/355e7aeedd5b479b85a4d43716bc384004fd27d9/research/gilbreath-wheel-folded-nfa-exact-affine-rank.md) measures the dimension of differences of feasible bit arrays. Rank is a sufficient read budget; it need not be necessary when the input is restricted to the actual language. This distinction is operational. For a finite set S⊂F₂^n of D distinct feasible folded reads, at most
```
min(affine rank(S), ceil(log₂(binomial(D,2)+1)))
```
nonadaptive XOR bits suffice to identify the whole bit array, and ceil(log₂D) is always necessary. For output certification short of full identification, only include cross-target pairs in binomial(D,2)'s place (or distinct nonzero difference vectors of those pairs, which can be much fewer).

To construct the bank deterministically, start with all distinct nonzero differences that must be separated. A uniform linear read is zero on exactly half of its possible coefficient vectors for each nonzero difference. Therefore a read leaves at most floor(K/2) of the K surviving differences. Obtain such a read by fixing its coefficients one at a time using conditional expectation: each constraint remains a fair bit while it involves any unfixed coefficient, and is otherwise determined. Then discard the differences on which the read is 1. Iterate until all required differences are discarded. This is polynomial in the explicitly listed difference set, not in a potentially exponentially smaller NFA. Applying basis reconstruction instead gives the affine-rank bound.

For the sharp conceptual separation, take S={0,e_1,...,e_n}: affine rank n, but the exact optimum is ceil(log₂(n+1)). Assign distinct nonzero binary column labels to each e_i, with zero label for 0. On a wheel graph this models an at-most-one moving discrepancy; it is not a claim that the reported 518-gap window has that geometry. A practical next test is to determine whether the late folded language can be counted/enumerated cheaply before paying for all 22 observed affine directions. On a trimmed acyclic NFA, depth-first enumeration can deduplicate words by walking its deterministic reachable-state subsets, and stop once the resulting bound no longer beats rank.

This result concerns XORs of actual bit-plane observations once those bits are available to query. It does not turn arbitrary Walsh checks into a single physical primality observation or prove Gilbreath.
