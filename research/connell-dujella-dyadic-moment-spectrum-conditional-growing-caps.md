# Exact dyadic moment spectrum and conditional growing caps on the Dujella curve

The [unconditional growing cap](https://github.com/eliottcassidy2000/math/blob/9b8f9ad39aa5c051283cf50780b6bfe6ceaeaffd/research/connell-dujella-effective-growing-dyadic-mean.md) gives the mean lower bound of order log log X. Its exact tail also yields the full Haar moment spectrum and a conditional growing-cap bound at every moment.

Let W be the 2-primary order, S=log₂ W. The fixed-precision densities satisfy P(S≥j)=24·2^(−j)−128·4^(−j) for j≥4, and S≥4. Hence for n≥4,
```
P(S=n) = 12·2^(-n) − 96·4^(-n).
```
For real θ<1 the Haar moment is
```
E[W^θ] = 12·2^(4(θ−1))/(1−2^(θ−1))
          − 96·2^(4(θ−2))/(1−2^(θ−2)).
```
For θ≥1 it is infinite. For θ<0 this is also the limit of the **untruncated prime averages**, unconditionally: the tail of the statistic is bounded uniformly by 2^(θN) when S≥N, and fixed caps are covered by finite-level equidistribution. This argument does not transfer an unbounded positive subcritical moment to the primes.

## GRH only for the dyadic division-field tower

Assume GRH for the Dedekind zeta functions of L_N=Q(E[2^N]). The certified image gives degree d_N=2^(4N−8), and the fixed ramification set gives log D_N=O_E(d_N log d_N), as in the growing-cap note. [Serre, Theorem 4](https://www.numdam.org/item/10.1007/BF02698692.pdf#page=13) gives a relative class error 
```
O_E(X^(-1/2) d_N (log X)^2)
```
against its Chebotarev main term for N=O(log X). The same relative error applies to *any nonnegative class weight*, by summing class by class with its own main term. Take any fixed 0<ε<1/8 and N=floor((1/8−ε)log₂ X). The relative error is o(1), indeed O_E(X^(−4ε)(log X)^2). The test min(W,2^N)^θ for θ≥0 is such a weight: the kernel at precision N determines the exact log-order whenever it is <N and detects every larger one.

For θ=1 its capped Haar mean is exactly 12N−36+64·2^(−N) for N≥3. Therefore the uncapped actual mean has liminf after division by log₂ X at least 3/2 (send ε to zero). For θ>1, sum the tail against the increment (2^θ−1)2^(θ(j−1)) from j=1 to N. The first tail term gives the leading capped moment
```
E[min(W,2^N)^θ] ~ 24(1−2^(−θ))/(1−2^(1−θ)) · 2^((θ−1)N).
```
The second tail term is smaller, whether θ is below, at, or above 2. Consequently the actual uncapped θ-moment grows at least as X^((θ−1)(1/8−ε)) times a positive constant depending only on θ. This is a lower bound from a growing cap, not an asymptotic or a claim about an unrestricted positive subcritical moment.
