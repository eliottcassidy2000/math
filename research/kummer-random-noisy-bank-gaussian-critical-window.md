# The random noisy Kummer bank has a Gaussian fault transition

[Gauss's sharp fixed-fault tail](https://github.com/eliottcassidy2000/math/blob/d8eaa3adf0c5927184cf3897a035f976680ed036/research/gilbreath-kummer-random-fault-bank-sharp-tail.md) extends to fault budgets growing with the bank. The transition is controlled by a finite Gaussian *orthant*, not the Gaussian of a single worst witness.

Let A be the finite allowed row group, C the nonzero annihilator of the nuisance, and K run through distinct relevant cyclic kernels (C not contained in K). Let b be the minimum index, K_1,...,K_M the kernels attaining it, and q=1−1/b. For n independent uniform rows and effective fault allowance w_n=2t_n+e_n, success is that every relevant kernel has more than w_n rows outside it. The model is the limiting auxiliary-prime density at each fixed n, as in the cited note.

* If w_n/n→δ<q the success probability tends to one; if δ>q it tends to zero.
* If (w_n−nq)/sqrt(n)→s, it tends to
```
Pr( Z_i>s for all i≤M )
Cov(Z_i,Z_j) = |K_i∩K_j|/|A| − 1/b².
```
For i=j this gives variance q(1−q). This follows by the multivariate CLT on the vector of row indicators. Kernels with larger index have strictly larger mismatch mean and make a vanishing contribution, by a binomial large-deviation bound. Each limiting coordinate has positive variance, so the orthant boundaries have zero probability even if the joint covariance is singular.

When b=p is prime, distinct minimum kernels are independent linear forms on the p-primary residue quotient, so their intersection has index p². The limiting Gaussian coordinates are independent, giving the exact curve
```
success → [1−Φ(s/√(q(1−q)))]^M.
```
In particular success at the exact central scale s=0 is 2^(−M), not usually 1/2. In the cubic two-mark, one-nuisance example b=3 and M=12, hence the limiting success at effective allowance 2n/3+o(sqrt(n)) is **1/4096**. For the [rational-prime Kummer split](https://github.com/eliottcassidy2000/math/blob/c4e226b3d1399e22ddbad221eb08a8f4686e42ec/research/kummer-unselected-noisy-bank-splitting-and-exact-probabilities.md) a minimum witness has prime order; higher-order b is relevant for general finite extensions. For example take A=(Z/9)^2 and C=3A. There are 12 index-nine kernels, grouped by the four projective reductions into groups of three. Within each group the two generators' cyclic subgroups intersect in order three, so correlation is 1/4. Between groups the intersection is trivial and the Gaussian blocks are independent. This gives an explicit correlated counterpart, not an example of a rational-prime Kummer quotient.

## Linear large-deviation scale below the threshold

If δ_n=w_n/n→δ∈(0,q), then failure is asymptotic to M times the single minimum-binomial tail. More explicitly,
```
Pr(failure) ~ M · [q(1−δ_n)/(q−δ_n)]
               · exp(−n D_KL(δ_n||q))/√(2π n δ_n(1−δ_n)).
```
For a minimum kernel K, the unique entropy-minimizing tilted row law for the event is uniform within K and its complement, giving masses 1−δ and δ respectively. For another minimum kernel K' put r=|K∩K'|/|K|<1. The tilted mass in K' equals (1−δ)r + δ(1−r)/(b−1), which is strictly below 1−δ because δ<1−1/b. The simultaneous failure of K' excludes that unique minimizer, leaving a strictly higher rate. This can be justified directly by counting finite row types; there are only polynomially many. Larger-index kernels likewise have strictly higher binomial rate. Inclusion-exclusion is therefore asymptotically just the sum over minimum kernels. Finally Stirling gives the boundary mass and the ratio of successive terms below it tends to δ(1−q)/(q(1−δ)), giving the displayed prefactor. This matches the minimum-kernel geometry from the fixed-fault regime without assuming exact independence of the entire witness bank.
