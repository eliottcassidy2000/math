# A square-root branch alphabet from truncated inclusion-exclusion

The [complete endpoint-layer construction](https://github.com/eliottcassidy2000/math/blob/421f2049875a1f57a2a2f2b1f987bd1530ab10c8/research/gilbreath-complete-layered-shared-origin-near-linear-storage.md) and [Euler's exponential search tube](https://github.com/eliottcassidy2000/math/blob/af1c6dd38eac0fc723fef547c31b855463d87ea0/research/gilbreath-layered-branching-log-over-loglog.md) keep one exact normalized limit, one prescribed mask schedule, a common set of wheel omissions, and the first-hit mark on every seam. Their elementary search interval counted every subset of relevant primes. Truncating at the scale of the expected number of exclusions instead yields
```
m_j = floor(c sqrt(j / log j))
```
independently selectable endpoint colors per late block, for a sufficiently small fixed c>0. The shared address storage is O(N^(3/2)/sqrt(log N)), and the exact prefix entropy is
```
log(number of N-block prefixes)
 = (1/2)N log N − (1/2)N log log N + (log c − 1/2)N + o(N).
```
These are synthetic wheel-admissible tapes, not consecutive primes. The same endpoint-vector counting bound as in the original construction matches both leading terms at this storage order.

## Short inclusion-exclusion window

In a progression-index coordinate, suppose every prime p≤Z forbids a_p≤D residue classes, with at least one class allowed, and omit primes where the progression imposes no choice. Take D≥3 and assume Z≤D^C for a fixed C. Put u_p=a_p/p, μ=Σu_p, and β=∏(1−u_p), the ideal density. The elementary Chebyshev bounds θ(x)=O(x) and π(x)=O(x/log x), with partial summation, give
```
sum_{2D<p≤Z} 1/p = O(1).
```
For p≤2D the survival factor is at least 1/p; for p>2D use −log(1−u_p)≤2u_p. Consequently μ=O(D) and −log β=O(D), with constants depending only on C.

Stop inclusion-exclusion at an odd L=O(D), chosen above 4eμ and above a sufficiently large constant times D. The first omitted elementary symmetric term is at most μ^(L+1)/(L+1)! ≤ 4^(−L−1)≤β/2. The lower Bonferroni polynomial in the ideal densities is therefore at least β/2. For an actual interval of H progression indices, each set of i primes has at most D^i forbidden CRT classes, each counted with error at most one. The total absolute error through L is at most (1+sD)^L, where s is the number of primes. If L exceeds the number of primes use exact inclusion-exclusion instead. Thus any interval of length
```
H > 2(1+sD)^L / β
```
contains a legal index. In particular log H=O(D log Z). No sieve theorem at growing dimension is assumed.

## Apply it to the fully merged endpoint layers

Keep the original endpoint progressions, spacing divisibilities, prescribed small-wheel progression for the central mark, and the frozen hole per prime. At layer j the forbidden-class cap can be taken of order m_j², including at spacing changes; spacing perturbations have logarithmic size O_b,K(m_(j+1)² log(2m_(j+1))). The common union through j has size O_b(j m_j+m_j³+j). For the displayed choice all of these obey, with fixed-b constants,
```
D = O(c² j / log j),      Z = O(c j^(3/2) / sqrt(log j)),
log δ_j = O(c² j).
```
Choose D of that order as an integer upper bound and start sufficiently late, so log Z/log D is bounded independently of c. The new sieve gives log H=O(c²j), not O(j m_j log m_j / log j). Choose c small enough that both log sizes are strictly below j log(2)/2 by a fixed margin. They fit inside Euler's tube with deficit comparable to (sqrt 2)^j. Its whole layer-j interval remains strictly above twice the preceding layer; every recombined path therefore retains its first-hit mark. The perturbations and the deficit are o(2^j), preserving the same exact limit and common omissions.

Finally m_j³=o(j m_j), proving the storage assertion. Distinct endpoint vectors are distinct tapes as in the original argument. Sum log m_j over j, using log(N!)=N log N−N+o(N) and the mean log log j=log log N+o(1). This gives the entropy formula including the linear term.
