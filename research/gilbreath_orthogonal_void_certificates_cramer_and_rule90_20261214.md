# A single orthogonal “void test” for each Gilbreath input

**Status:** exact certificate and finite replay. No unconditional Cramér-scale prime gap bound, uniform prime moment estimate, or proof of Gilbreath is claimed.

## 1. Why three seemingly different hypotheses have the same form

In the [folded-endpoint moment criterion](https://github.com/eliottcassidy2000/math/blob/7c6d5c1e631e431f38e0731d53ef53bc6057b98f/research/gilbreath_fair_eight_copy_control_and_folded_endpoint_moments_20261214.md), there are three required exclusions: an empty interval of primes, a run of even Rule 90 outputs, and a run of zeros modulo an odd prime on disjoint integer cones. Count the **witnesses against** the bad event. Each bad event is a zero count. A real polynomial F with F(0)=1 has F(t)^2≥1_{t=0}; summing over candidate starts gives an integer exclusion when the energy is less than 1.

Let μ be a reference law on the witness count, with orthonormal polynomials φ_j for j≤k. Its unique optimal degree-k test by reference square energy is
```
 K(t,0)=Σ_{j=0}^k φ_j(t)φ_j(0),  D=K(0,0),  F(t)=K(t,0)/D.
```
Indeed the coefficient vector must pair to 1 with (φ_j(0))_j; Cauchy–Schwarz gives energy ≥1/D with equality for F. If v=(φ_j(0)) and G is the matrix of actual empirical products φ_iφ_j, the actual energy for M starts is exactly M/D · (vᵀ G v / vᵀ v). Only this **one direction** needs control. Full independent behavior, full moment-matrix convergence, and small individual correlations are all stronger than this reduction requires.

## 2. Prime gaps: one explicit Charlier square would suffice

On integer starts X≤x<2X set T_x=π(x+h)−π(x), h=ceil(λ log X), λ=floor(8 log X), and k=ceil(log X). For the reference Poisson(λ) law, define C_j(t;λ) by
```
 e^(−λz)(1+z)^t = Σ C_j(t;λ) z^j/j!.
```
The reference expectation of the product of two generating functions is exp(λzw), so E C_i C_j=δ_ij j!λ^j. At zero C_j=(−λ)^j, hence
```
 D_k(λ) = Σ_{j=0}^k λ^j/j!,
 F(t)   = [Σ_{j=0}^k (−1)^j C_j(t;λ)/j!] / D_k(λ)
        = Σ_{i=0}^k (−1)^i binom(t,i) D_(k−i)(λ)/D_k(λ).
```
A sufficient analytic estimate is, for every large dyadic X,
```
 (1/X) Σ_{X≤x<2X} F(T_x)^2  ≤  X / D_k(λ).
```
The right-hand side even permits an inflation factor X over the Poisson expectation. Stirling gives log D_k ≥ log(λ^k/k!)=(1+log 8+o(1))log X. The resulting sum is ≤X²/D_k<1, so every interval in that dyadic block contains a prime. Applying this at every dyadic scale bounds all sufficiently late consecutive gaps by O(log²p). The estimate is a signed combination of ordinary prime-tuple counts of orders ≤2k: expand the product of binomial polynomials and count subsets of the h offsets. This is an explicit target, not a justified Poisson approximation at this scale. [Gallagher's theorem](https://www.cambridge.org/core/journals/mathematika/article/on-the-distribution-of-primes-in-short-intervals/9D35EFB557A8F2F2BE4AD5E0908E4679) treats a fixed mean λ and fixed-order asymptotics under a uniform prime-tuple conjecture. It does not deliver this growing-order, substantially rarer void bound. The unconditional [Baker–Harman–Pintz short-interval theorem](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf) gives a power-scale rather than a logarithmic-scale cap.

### Exact-arithmetic test on six dyadic blocks

A sieve marked composites up to 2·2²²+3000. For each X, sliding the length-h window gives a histogram H_t. The recurrence C_{j+1}=(t−λ−j)C_j−λj C_{j−1}, with C_0=1 and C_1=t−λ, follows from the generating function. Evaluate A(t)=Σ(−1)^j(k!/j!)C_j(t;λ) with integer arithmetic. The exact comparison is Σ H_t A(t)² < A(0)², without conditioning on the sample first having zero voids. Reported decimals are rounded.

| log₂ X | h | k | min T_x | max T_x | sum F(T_x)² | inflation vs Poisson |
|---:|---:|---:|---:|---:|---:|---:|
| 13 | 649 | 10 | 59 | 77 | 1.1795e-9 | 0.15067 |
| 15 | 863 | 11 | 65 | 93 | 1.5673e-10 | 0.15622 |
| 17 | 1108 | 12 | 71 | 109 | 1.9958e-11 | 0.15293 |
| 19 | 1383 | 14 | 76 | 124 | 3.3433e-13 | 0.14623 |
| 21 | 1689 | 15 | 84 | 141 | 4.3924e-14 | 0.14971 |
| 22 | 1846 | 16 | 88 | 151 | 5.7278e-15 | 0.13897 |

Inflation is D_k·sum F(T_x)²/X, not the observed void frequency. These are only six finite blocks.

## 3. Rule 90 and odd divisibility: a low-degree cube test

Use K=ceil((log N)^4) witness bits X_i at each start. For the even plateau test X_i=1 for an odd Rule 90 output. For the integer plateau q test X_i=1 for a nonmultiple of q; take disjoint cones as in the preceding note. Under an independent reference law with p_i=P(X_i=1) in (0,1), the orthonormal multilinear functions are products of (X_i−p_i)/sqrt(p_i(1−p_i)). Here the degree-k kernel simplifies to
```
 F(x) = [Σ_{|A|≤k} ∏_{i∈A}(p_i−x_i)/(1−p_i)] / D,
 D    = Σ_{|A|≤k} ∏_{i∈A} p_i/(1−p_i).
```
If p_i≥ε then D≥binom(K,k)(ε/(1−ε))^k. For k=ceil(log N/loglog N) this is ≥N^(3−o(1)). Thus an empirical inflation ≤N (uniformly in the families of depths and odd primes) is sufficient to remove every void, even though the tests overlap across starts. Nonidentical p_i are allowed, including probabilities varying with the start: if each D is at least D_min, the mean inflation bound N still gives an energy at most N²/D_min. For odd-prime tests one may instead choose a fixed reference p in (0,1) and directly test the energy; an independent full-gap reference with its true p_i uses the endpoint 2-separation argument. No such prime-tape domination has been shown.

For parity p_i=1/2, F is the average of the Walsh characters supported on at most k of the K output sites. Its square is a signed correlation diagnostic in input coordinates: every output XOR mask pulls back by the polynomial (1+S)^r on half-gap bits, or (1+S)^(r+1) on mod-4 prime-sign bits, where S shifts by one. In output coordinates the coefficient of a character B is the nonnegative proportion of pairs (A,A′) of degree≤k with A Δ A′=B. This is an explicit *weighted sum* of prime-sign correlations of structured masks, not merely a collection of pair correlations, and some masks have very large weight as subsets of the original signs. The finite-group cube inequality is the classical moment bound behind [Peled–Yadin–Yehudayoff](https://arxiv.org/abs/0801.0059); the new use here is the same certificate at the three Gilbreath input interfaces.

## 4. What remains

The gap, parity and folded-integer energy inequalities have not been established uniformly for primes. The prime-gap theorem would already be a major result on its own. The other two bounds, combined with the gap cap, would feed the deterministic inverse theorem of [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1); an effective threshold and finite verification would still have to meet. A realistic next test is to split the prime Charlier and parity Walsh energies by small-prime residue phases and see which phase, order, and scales dominate the left tails rather than fitting ordinary low moments alone.
