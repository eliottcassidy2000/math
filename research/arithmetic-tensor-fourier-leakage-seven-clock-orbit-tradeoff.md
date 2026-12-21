# Exact total minimizer can fail the per-orbit budgets

Use [exact orbitwise feasibility](https://github.com/eliottcassidy2000/math/blob/6e569f722ff968a484c3a13ec46a07c4707b390c/research/arithmetic-tensor-fourier-leakage-exact-orbit-budget.md) and [all-mass total optimality](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/research/arithmetic-tensor-fourier-leakage-exact-one-outlier-threshold.md). Take mass two, G=C7 and permutation multiplication by 2 on dual indices. Omit characters +1 and −2. The nontrivial good edges in the two orbits are then {2,4} and {3,6}. Every split measure is a pair of unit atoms at distance d=±1,±2,±3, so there are only three possible exact leakage vectors.

Put a=−log cos(π/7), b=−log cos(2π/7), c=−log cos(3π/7); then 0<a<b<c. Since a character k contributes the cost given by the absolute cosine at k·d, the required orbit budgets are:
```
distance     first orbit     second orbit     total
±1           b+c             a+c              a+b+2c
±2           a+c             a+b              2a+b+c
±3           a+b             b+c              a+2b+c
```
The first row is strictly dominated by the second. Rows two and three are exactly the two nondominated choices. Total optimization selects distance 2, but a first-orbit cap of a+b and a second-orbit cap of b+c allows distance 3 and forbids the total minimizer. A pair of caps (a+b,a+b) admits no split even though both caps are individually attainable. Thus taking the scalar optimum or the independent minima of the two charts can lose the actual joint feasibility.

Numerically the two nondominated vectors are about (1.607,0.577) and (0.577,1.975), with differences given exactly above. The assertion is about one marked register and explicit finite orbit constraints, not arithmetic comparison leakage for actual primes.
