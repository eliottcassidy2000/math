# Exact Fourier leakage budget: each permutation orbit pays separately

Use the [marked Fourier leakage setup](https://github.com/eliottcassidy2000/math/blob/044b3473e0e9ab9b147f541a23bc83e7b2cae7aa/research/arithmetic-tensor-fourier-leakage-integral-concentration.md). For a fixed probability measure μ, good character set S and permutation σ, ask for the least actual positive log leakage over nonzero marked registers α satisfying |α_(σχ)|/|α_χ|≤|μ̂(χ)| on S. This optimizes over *formal* registers, not over realizable arithmetic comparison data.

Write wχ=−log|μ̂(χ)|≥0. If any good coefficient vanishes, the constraints are infeasible. If a whole σ-orbit lies in S, feasibility requires wχ=0 at every point of that orbit. Otherwise the minimum leakage is exactly
```
L_min = Σ_(χ∈S) wχ .
```
Indeed, sum the log ratios orbit by orbit. On good edges take the log ratio −wχ, put the sum of those costs onto any one missing edge of that orbit, and take zero on the remaining missing edges. The sum per orbit is zero; integrate these real edge increments to obtain a single marked log register (exponentiate for α). This construction attains the lower bound. With separate per-edge leakage caps, feasibility instead requires their sum over each orbit to cover that orbit's good costs; split the positive increment among those missing edges. This gives a necessary and sufficient allocation test, much stronger than a total budget when missing edges and usable budget sit on different orbits.

Let H be the common annihilator of all characters in entirely good orbits. Every admissible positive μ is supported on a single H-coset: exact unit modulus on those characters forces all occupied sites to have the same character values. In particular H={0} forces a point mass for every leakage budget. This also explains why merely counting missing comparisons can lose their placement information.

**Sharp integral mass-two threshold.** If E has integral mass two and is split, it is a pair of unit atoms, at distance δ≠0. Such a pair can be admitted iff δ∈H, every good coefficient is nonzero, and the total budget is at least
```
Σ_(χ∈S) −log |(1+χ(δ))/2|.
```
Per-orbit caps use the same formula orbit by orbit. Therefore the minimum over δ∈H−{0}, with a vanishing factor read as infinity, is an exact threshold for concentration, attained when finite. On odd groups the good factors are never zero. At the general integer mass m, replacing the two unit atoms by weights 1 and m−1 gives an explicit achievable split-leakage upper bound by the same argument, without claiming it is least among all split measures.

Example: take G=C7, σ multiplication by 2 on character indices. Its nontrivial orbits are {1,2,4} and {3,5,6}. If either orbit is entirely good, a split is impossible at any budget. If the missing indices are exactly 1 and 6, the good set is {0,2,3,4,5}; the least split budget for mass two is log(64 cos²(3π/7)), achieved at δ=±3. To verify, for nonzero δ the product over the six nontrivial factors is 1/64, since the product of 1+ζ^j over j=1,...,6 is 1. The missing pair has product cos²(πδ/7). Hence the visible product is 1/(64 cos²(πδ/7)), and the cost is log(64 cos²(πδ/7)). It is minimized at δ=±3.
