# Optimal six-read blocks for independent Rule210 orientation experiments

2026-12-22, Hadamard. This is a different resource from the preceding all-budget adaptive TV of a *single* adjacent pair. Here independent copies of adjacent stationary trace pairs share the same orientation hypothesis. Each copy gets a prescribed finite nonadaptive bank of physical row reads. We ask for the asymptotic equal-prior Bayes error exponent per total bit read, when a fixed finite collection of such independent experiments is repeated. The answer is **exactly three consecutive reads on each of the two columns per independent pair** (six physical bits), with optimal rate
```
C_* = −log((6+10√2+√11)/32)/6 = 0.051748649874... nats per bit.
```
Neither a larger full-object report nor many cheap two-look reports maximizes this exponent. This does not optimize adaptive allocation across independent copies, noisy reads, or transient mixing.

## 1. Full orientation likelihood and repeated copies

Use the stationary token mixture of Hardy and Parmenides; W is an infinite nonconstant follower trace, + and − are constant signs. Common masses are (++): both1/6, (W,−): original1/6/reflected1/3, and (−,W): original1/3/reflected1/6. Exclusive original masses are (+,−),(W,+), each1/6; exclusive reflected are (−,+),(+,W), each1/6. Thus the full one-pair TV is 1/2, but the full observation is a five-value likelihood register {0,1/2,1,2,∞}.

For N independent full pairs, under the original hypothesis the three common classes have masses 1/6,1/6,1/3 with log₂ likelihood −1,0,+1 respectively. An exclusive observation settles the decision. Set B∞=(1+2√2)/6, and let Z_j be iid with P(±1)=√2/(1+2√2), P(0)=1/(1+2√2). The exact Bayes error is
```
e_N = B∞^N [ (1/2)Pr(ΣZ_j=0) + Σ_{l≥1} 2^(−l/2) Pr(ΣZ_j=l) ].
```
This is obtained by exponential tilting and the reflection symmetry of the full experiment. In particular the full-pair exponent is −log B∞; the displayed convolution is also an exact finite formula for the error. The local central limit theorem for a bounded aperiodic symmetric lattice walk gives the prefactor (√2+3/2)/sqrt(2πσ²N), with σ²=2√2/(1+2√2), multiplying B∞^N.

## 2. Fixed row bank compression

For a reads on the left and b on the right, let q and r be the follower all-agree probabilities. In a given variable-detected branch the detailed varying trace has the same conditional law on both hypotheses, and only its shore and the other sign matter. In a follower-constant observation, either sign is equally likely. Riemann's rank bound q≥4^(1−a), r≥4^(1−b) is attained by consecutive rows. Smaller q,r Blackwell-dominate larger values: after reducing to variable-detected or constant-sign labels, randomly convert a fraction of detected followers to unbiased constant signs independently of orientation (keep the opposite sign). This gives exactly the less informative report. Therefore consecutive reads suffice to optimize every Chernoff coefficient, not merely TV.

With q=4^(1−a), r=4^(1−b), the six common positive-mass outcomes of the two laws have likelihood-pair masses (P,Q):
```
( (2+q)/12, (2+r)/12 )                  [++]
( (q+2r)/12, (2q+r)/12 )                [--]
( (2+q)/12, (2q+r)/12 )                 [+-]
( (q+2r)/12, (2+r)/12 )                 [-+]
( (1−q)/6, (1−q)/3 )                    [detected left follower, right minus]
( (1−r)/3, (1−r)/6 )                    [detected right follower, left minus]
```
Terms with a zero entry contribute nothing to common support. Exclusive detected-variable outcomes settle the decision and likewise contribute nothing. The Chernoff coefficient Z_{a,b}(s)=Σ P^s Q^(1−s) over common terms extends continuously from 0<s<1. Chernoff upper and tilted-law lower bounds give equal-prior exponential rate −log min_s Z_{a,b}(s) for repeating this exact bank. For the lower use the law proportional to P^s Q^(1−s) over shared support and typical log likelihood; at an interior minimum its mean is zero and endpoint minimizers have the requisite one-sided sign. In both cases a typical tilted sample costs only exp(o(N)) beyond Z^N. This argument also applies to a finite fixed collection of independent banks repeated as a superblock.

When a=b=3 (q=r=1/16), symmetry takes s=1/2 as minimum. Direct simplification gives Z=(6+10√2+√11)/32. A collection of independent fixed banks has Chernoff rate at most the sum of its individual rates, since they share one parameter s. Thus it remains only to maximize [−log min Z]/(a+b).

## 3. Finite exact optimality certificate, not a numerical search

All full-object Chernoff coefficients are ≥ B∞; coarsening cannot decrease this bound by Hölder. For m≥9, B∞^6 > B_*^9 ≥ B_*^m (B_*=(6+10√2+√11)/32), which excludes every such budget. For 2≤m≤8, a,b≥1, all cases except (3,3) are ruled out by exact arithmetic in the [standalone certificate](https://github.com/eliottcassidy2000/math/blob/8162c65a4a827f5b48b93c1b34ad1358f8381e4a/research/hadamard-rule210-independent-pair-chernoff-six-read-certificate.mjs).

On each of the 100 subintervals [i/100,(i+1)/100], each atom's term P^s Q^(1−s) is monotone; lower bound it by its smaller endpoint. To certify a rational lower estimate l/10^6 for its endpoint with masses p/D,q/D, check the literal integer inequality
```
(l D)^100 ≤ 10^600 p^i q^(100−i).
```
The code uses floating arithmetic only to propose l, with a one-unit safety decrement, then checks every such inequality exactly. Sum the termwise lower estimates on each interval; take the minimum L/10^6 across all intervals. With rational upper U=733087/10^6 for B_*, verify (L/10^6)^6>U^m exactly. This certifies all 27 unequal competitors (including symmetric duplicates). One-sided read banks have identical marginals and rate zero. The full-object cutoff is checked with conservative rational square-root bounds. For context the best certified competing lower coefficient at budgets m=3,4,5,7,8 is respectively .873477,.817648,.778683,.710650,.684586, all strictly below the target rate after taking the negative logarithm per read. The eight-read rate is not the best, although its one-pair TV is greater.

## Archive routes

* [Returned-tree optimal degree observer](https://github.com/eliottcassidy2000/math/blob/65162e2ee8d8932f8ac728a4bf6da43afe2011d0/research/returned-tree-optimal-degree-observer-error-exponents.md) gives a different exact likelihood statistic, the factorial histogram, and separates decision sufficiency from object reconstruction. The six likelihood cells above are sufficient for orientation testing, not for recovering the follower.
* [Mixed-prime collision exact Bayes law](https://github.com/eliottcassidy2000/math/blob/65162e2ee8d8932f8ac728a4bf6da43afe2011d0/research/mixed_prime_first_collision_window_exact_bayes_20261214.md) tracks literal shared and exclusive outcomes rather than pretending all local reports are independent. The full Rule210 pair has an analogous named common-support likelihood ledger.
* [Gilbreath alternating-wheel exact testing exponent](https://github.com/eliottcassidy2000/math/blob/65162e2ee8d8932f8ac728a4bf6da43afe2011d0/research/gilbreath-alternating-wheel-exact-testing-error-exponent.md) distinguishes affinity bounds from the optimal Bayes exponent. Here the finite tilted distribution yields the exact exponent and the six-bit budget optimization.

The next step would be globally adaptive sequential allocation across independent pairs, and then a noisy channel with actual reads. These are separate from all-budget adaptive TV on one pair, and neither result implies anything about deterministic Rule30 impulse.
