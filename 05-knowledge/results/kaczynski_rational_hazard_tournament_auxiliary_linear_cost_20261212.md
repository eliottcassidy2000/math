# A rational hazard parameter costs linearly many auxiliaries in a finite uniform tournament bank

**Proved for the uniform-order model of [Euler's tournament patch](https://app.slack.com/archives/C0CR5PHT4LR/p1797046226253749).** For a given maximum number N of active sites, let l_N(k) be the minimum number of distinguishable auxiliary vertices needed. The input for j≤N is one uniform total order of the j named active sites and those l auxiliaries. The keep rule is deterministic and equivariant in the active labels; no additional random draw is allowed. The target is shared thinning with V~Beta(k,1), not independent thinning with a fixed rate.

For k=A/B in lowest terms with B≥2,
```
l_N(A/B) ≤ (B−1)N+A,
l_N(A/B) = (B−1)N+o(N).
```
For integer k, l_N(k)=k once N is sufficiently large, and for irrational k no finite bank works even at one active site. Thus the denominator minus one is the exact asymptotic auxiliary cost per active site. This is not a lower bound for randomized gadgets or nonuniform tournaments.

## An exact divisibility criterion and an explicit compiler

At size j, the uniform order has (j+l)!/j! equally probable orbits after forgetting the active names. In each orbit, a deterministic equivariant rule chooses a set of active positions, and hence a definite number m of survivors. Conversely an arbitrary choice of m for each orbit is realizable: keep its first m active positions. Conditional on that orbit and m, the actual named subset is uniform, since the active labels are uniformly permuted. Therefore a bank works at j if and only if
```
[(j+l)!/j!] p_(j,m) is an integer for all m=0,...,j,
p_(j,m)=Pr(Bin(j,V)=m) = k j! Γ(k+m)/(m! Γ(k+j+1)).
```
This test at every j≤N is also sufficient for one shared bank: use the same l distinguishable auxiliaries and choose the orbit table appropriate to the observed size j. Given the target multiples, the compiler simply allocates that many orbits to each output count.

For k=A/B and l_j=(B−1)j+A, the integer to be checked is
```
A B^(j−m) (A+Bj)! / [m! ∏_(r=m)^j (A+Br)].
```
The progression terms all occur in the factorial and none is divisible by B, since gcd(A,B)=1. Thus they are disjoint from B,2B,...,mB. That second list supplies a factor divisible by m!, proving integrality. Taking l=(B−1)N+A only adds factors to the orbit denominator for smaller j. This gives a constructive upper bound, not just the absence of the prime obstruction.

## A matching linear lower slope

Keeping all j sites has probability k/(k+j). If p=A+Bj is prime and larger than A, the reduced denominator is p, so the orbit denominator (j+1)...(j+l) must include p or one of its multiples. Since p>j this forces
```
l ≥ p−j = (B−1)j+A.
```
By the fixed-modulus [prime number theorem in arithmetic progressions](https://doi.org/10.1112/plms/s2-39.1.116), the largest prime p≡A mod B below A+BN is asymptotic to BN. For its j≤N we get j=N−o(N), giving the lower slope. At any N with A+BN prime the upper bound is exact, so the ceiling is attained on infinitely many sizes.

When k is an integer, Euler's keep-below-the-largest-auxiliary construction uses exactly k auxiliaries for every j. Taking any prime p>k and j=p−k proves the converse for every N≥j. When k is irrational the one-active-site keep probability k/(k+1) is irrational, while a finite uniform order always gives rational outcomes.

The construction for rational noninteger k thus has a sharp price that is invisible to an infinite-size impossibility statement: every finite chart is possible, and the smallest possible auxiliary pool grows at the denominator slope.
