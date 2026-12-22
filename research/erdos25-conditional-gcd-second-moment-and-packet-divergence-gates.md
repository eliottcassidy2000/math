# Erdős #25: the conditional gcd second-moment gate beyond bounded outside read

[Euclid's stopped-core theorem](https://github.com/eliottcassidy2000/math/blob/8e57fe234e1390bb4a06ad6cc11a634de6e73f6f/research/euclid-erdos25-finitely-laminar-shared-core-stopping-harmonic-density.md) and [Littlewood's locally integrable width extension](https://github.com/eliottcassidy2000/math/blob/957644b79fe5a8bfcb7ee8a8cb464390bd4dda09/research/littlewood-erdos25-local-integrable-width-stopped-harmonic-rigidity.md) separate the activated harmonic cost from the conditional divergence requirement. The earlier read-D criterion is sufficient for divergence, but not necessary. The following exact conditional second-moment gate and finite-packet contraction supply strictly larger actual arithmetic classes, even beyond fractional read of individual rows.

Let P0 be any set of shared primes and write each distinct modulus n_i=g_i b_i with g_i its full P0 part. C_i is the actual row, A_i its shared cylinder. Conditional on the shared address x, denote the eligible row indices by I(x)={i:x in A_i}. The outside event for i in I(x) is E_i={y=a_i mod b_i} in the independent product of outside p-adic coordinates, with probability u_i=1/b_i. Put S(x)=sum_(i in I(x)) u_i and W the full Haar count.

## 1. Finite-read zero-one and exact second moment

Assume each outside prime occurs in finitely many rows, not necessarily with a uniform bound. For almost every shared x with S(x)=infinity, assume there is a diverging subsequence of finite prefixes I_N(x) such that
    liminf_N [sum_(i,j in I_N(x)) mu_out(E_i intersect E_j)] /
                 [sum_(i in I_N(x)) u_i]^2 < infinity.
Here the liminf over all prefixes is enough; the finite value and subsequence may depend on x. The pair terms are *exactly* the generalized CRT test
    mu_out(E_i intersect E_j)=
      gcd(b_i,b_j)/(b_i b_j) if a_i≡a_j mod gcd(b_i,b_j),
      0 otherwise.
This includes i=j. Thus the condition is a purely arithmetic pair gate conditional on the actual shared coordinate. One sufficient version replaces incompatible pairs by the same positive gcd upper bound.

Proof: fix a shared x satisfying the hypothesis. Choose M finite so the ratio is <=M along infinitely many prefixes. For each fixed tail cutoff K, let Z_(K,N) be the number of eligible outside hits from K+1 through N. Cauchy–Schwarz on the event Z>0 gives
    P(Z_(K,N)>0) >= (E Z_(K,N))² / E Z_(K,N)².
The numerator is (S_N-S_K)² and the denominator is at most the full prefix second moment. Taking the chosen subsequence yields conditional probability at least 1/M for a hit after K. Decreasing K-tail union events then give P(infinitely many hits)>=1/M. The event of infinitely many hits is invariant under any change to finitely many outside prime coordinates: each such prime affects only finitely many rows. Hence it belongs to the independent-coordinate tail sigma field and has conditional probability zero or one. It is therefore one. Integrating over the shared addresses proves W=infinity a.e. on S=infinity.

This supplies the conditional divergence hypothesis of the local-width theorem without any uniform read bound. Under that theorem's core integrability assumptions every harmonic joint limit has V=W, and #25's density conclusion follows for this restricted family.

## 2. A finite-packet contraction gate

Partition the outside eligible rows into finite packets J_l; the partition can be fixed before conditioning or chosen deterministically on each shared address. Let F_l be the union of their outside events and pi_l=P(F_l). Its exact value is finite CRT inclusion-exclusion. If the outside prime footprints of the packets are disjoint, the packet events are independent, so
    P(infinitely many full hits | x)=1 iff sum_l pi_l=infinity,
with probability zero otherwise. Since packets are finite, infinitely many rows and infinitely many hit packets are equivalent. More generally the same finite-read second-moment test can be applied to packets whenever each outside prime occurs in only finitely many packet footprints. A lower bound on packet probability, often cheaper than inclusion-exclusion, is
    pi_l >= (sum_(i in J_l) u_i)^2 /
                  sum_(i,j in J_l) mu_out(E_i intersect E_j).
The packet formulation avoids spending a common prime's read budget separately on every one of its correlated rows.

## 3. Strict positive-survivor arithmetic example

Partition odd primes into two disjoint subsets with divergent reciprocal sums, possible by allocating alternating finite batches of reciprocal mass >=1. Take pivots p_j from one such subset, so sum_j 1/p_j=infinity. For each j choose a finite disjoint group R_j of primes from the second subset, all r>=2^j, with
    1 <= sum_(r in R_j)1/r <= 2.
This is possible after excluding every previously chosen prime and finitely many small ones. Take full moduli n=2 p_j r for r in R_j, all residue zero. These moduli are distinct and primitive (the two odd prime roles are disjoint and each row has the same number of factors). Use shared prime pool {2}, common core even, hence width one. Each outside prime occurs in finitely many rows but the read counts of the pivots are unbounded: since each 1/r<=2^-j, |R_j|>=2^j.

On the even shared address, the eligible row mass in packet j is U_j=(1/p_j)sum_{r in R_j}1/r in [1/p_j,2/p_j]. Packet hit probability is
    pi_j=(1/p_j)[1-product_(r in R_j)(1-1/r)]
         >= (1-e^-1)/p_j.
Disjoint packet prime support gives W=infinity almost surely on even. Odd addresses have no hit. Hence the conditional-divergence gate and Euclid's laminar theorem prove actual full harmonic rigidity and survivor density exactly 1/2. (The activated union here can also be bounded via finite independent packet prefixes; the point is the strict conditional gate comparison.)

The unweighted second-moment test also passes. Across different packets the pair events are independent. Within packet j, two different rows share exactly p_j, hence their covariance is (p_j-1) times the product of their single-row probabilities. Including diagonal terms, the entire variance up to packet J is bounded by
    S_J + sum_(j<=J) p_j U_j² <= S_J + 4 sum_(j<=J)1/p_j = O(S_J).
Thus the ratio of the full second moment to S_J² tends to one.

**Even fractional individual-row read fails on this example.** Suppose w_(j,r)>=0 and sum of w over rows involving any given prime is <=1 (the generalized Hölder/Finner fractional read constraints). Because all rows in packet j involve p_j, sum_(r in R_j)w_(j,r)<=1. Then
    sum_(j,r) w_(j,r)/(p_j r) <= sum_j 1/(p_j 2^j)<infinity.
There is no fractional read packing with divergent weighted reciprocal mass. The pair or packet gate genuinely exceeds that entire individual-row fractional read method, not just the uniform read-D estimate.

## 4. Why finite read alone does not prove divergence

Modify the example by choosing pivot primes p_j>2^j, so sum 1/p_j<infinity, and make finite private groups with reciprocal sum between p_j and p_j+1. The raw eligible row mass per packet is at least one, so S=infinity on every even shared address. Yet pi_j<=1/p_j and the packet union events have summable probabilities. Thus only finitely many full hits occur Haar-a.e. (first Borel–Cantelli). All outside coordinates still have finite read and the common core has width one. This is not a counterexample to #25; it defeats the claimed implication S=infinity→W=infinity with finite read alone. The genuinely needed ingredient is a bound on how concentrated the reciprocal mass is inside correlated prime packets.

## Historical bridges

- [March S116n3 2×3×7 cuboid readout](https://github.com/eliottcassidy2000/math/commit/a757bfbbfd7762b3a52615bde414203d767aeb23) retains independent prime coordinates. Here conditioning really occurs on a product of such coordinates, and the overlap gcd describes shared axes rather than producing independent integer hits.
- [October THM-4610 base-p Haar coalescence](https://github.com/eliottcassidy2000/math/blob/d304d4366a59d00db18234c57c659f44ac4b1017/01-canon/theorems/THM-4610-rank-one-haar-coalescence-for-the-base-p-collatz-maps-on-z-p.md) separates measure-theoretic almost-sure behavior from integer orbits. Here tail zero-one is used only for conditional Haar independence; stopped harmonic control is still separately necessary.
- [November THM-4916 root-change local gcd factors](https://github.com/eliottcassidy2000/math/blob/05b4c174db1ca6409151ccf947649d7763c33632/01-canon/theorems/THM-4916-root-change-local-factor-identities-confinement-multipliers-product-family.md) tracks the actual gcd confinement before evaluating the product. The exact pair second moment likewise retains gcd AND residue compatibility; absolute gcd alone is only an upper gate.

Status: restricted arithmetic rigidity, including unbounded read and models strictly beyond individual fractional read. Full #25 remains unresolved.
