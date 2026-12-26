# Conditional consecutive-prime chord spectrum with the interior composite guards retained

2026-12-26. Resolves a precise conditional version of the [mixed-power chord spectrum question](https://github.com/eliottcassidy2000/each-problem/commit/224c4f76ba880ee09fc7f27436f6bc591f623944). It is important to distinguish the integer-argument pure-point spectrum from the ordinal process of *actual consecutive* prime gaps. The results below are conditional on a stated uniform marked prime-tuple hypothesis, stronger than a fixed-shift pair/triple conjecture.

Let p_i be the increasing prime sequence, g_i=(p_(i+1)−p_i)/2 for odd primes, and
```
C(g)=product_(p|g,p>2) (p−1)/(p−2).
```
Denote ordinal Cesaro averages over starting primes p_i in [X,2X] by E_X. For positive integers k define
```
M*_k = product_(p>2) [1+(((p−1)/(p−2))^k−1)/(p−1)].
```
These products converge; partial products through p<=10^6 are M*_1≈1.7427252937, M*_2≈3.4607367322, M*_3≈7.6303431716 (truncated, not exact decimals).

**Hypothesis (marked uniform short-tuple Hardy–Littlewood).** For every fixed modulus q, reduced starting residue a_0, fixed tuple size k>=1 and bound A>0, take distinct shifts 0=h_0,h_1,...,h_(k−1) in [0,A log X] and prescribe h_j mod q. Uniformly over those shifts for which all a_0+h_j are units mod q,
```
# {p in [X,2X], p≡a_0 mod q, p+h_j all prime}
 = (X/q)/(log X)^k S_q(H) + o(X/(log X)^k),
S_q(H)=product_(p|q) (1−1/p)^(-k)
       product_(p not dividing q) (1−nu_p(H)/p)(1−1/p)^(-k).
```
Here nu_p counts the distinct residues of the shifts (and we include j=0). The shift range and q are held fixed in their indicated senses as X increases. Inadmissible tuples contribute zero for large X. For k=1 this is the usual marked prime number asymptotic. The hypothesis is the congruence-marked, Palm (root-prime sampled) version of the uniform hypotheses in Gallagher's [On the distribution of primes in short intervals](https://doi.org/10.1112/S0025579300016442); its prime-tuple terms are assumptions, not a claim of known uniformity.

**Conditional theorem.** For every fixed set of distinct ordinal offsets i_1,...,i_s>=0, the joint moments of the chord values converge to those of independent variables:
```
lim_X E_X product_j C(g_(i+i_j))^(k_j) = product_j M*_(k_j).
```
At the same ordinal index combine the powers instead. The individual limiting variable has the law of product_(p>2)((p−1)/(p−2))^Z_p, where the Z_p are independent with Pr(Z_p=1)=1/(p−1). Thus at fixed integer lags l,
```
B*_(k,j)(0)=M*_(k+j),
B*_(k,j)(l)=M*_k M*_j  (l!=0).
```
The corresponding limiting mixed spectral measure in **ordinal lag** is M*_k M*_j delta_0 plus (M*_(k+j)−M*_k M*_j) times normalized Lebesgue measure on the circle. The centered spectrum is white at leading order, unlike the pure-point arithmetic-integer argument spectrum. This says nothing about l increasing with X or lower-order prime-race bias. It is a conditional leading law, not an actual-prime proof.

## 1. Marked factorial moments enforce the composite guards

Fix q even and a_0 in its reduced residues. Under a uniformly sampled root prime in [X,2X] of residue a_0, consider the point process of future primes at scaled displacements (0,T] in units of log X, marked by their actual residues in (Z/q)^×. For a finite collection of disjoint interval-and-residue cells, compute their joint factorial moments. Every term in a factorial moment of total order r corresponds to r distinct future primes with literal displacements in the same specified cells, plus the root. The hypothesis applies with k=r+1 and A=T.

We need average S_q over the displacement tuples restricted to these cells. For each prime not dividing q, the expected normalized local factor under independent uniformly random displacement residues is 1: residue zero is occupied by the root, and the probability that any particular other residue remains unoccupied after r additional draws is (1−1/p)^r. Dividing expected unoccupied fraction by (1−1/p)^(r+1) proves the statement. On any fixed prime wheel excluding q, CRT and growing interval lengths yield this local expectation simultaneously, since each literal marked residue class mod q is uniform on the coprime wheel. Excluding repeated displacements costs O(1/log X) under these fixed-dimensional sampling ranges.

Here is a uniform integrability justification for removing the wheel cutoff. For p sufficiently large in r the local factor has logarithm O_r(1/p²)+O_r(1/p) times the indicator that p divides at least one nonzero pairwise difference of shifts. Under the constrained displacement sampling, the probability of such a divisibility for each fixed pair is O_{q,T,r}(1/p+1/log X) for p not dividing q. The nonzero differences are <=T log X, thus the expected absolute logarithmic tail beyond y is O(1/y+log log(2X)/log X). If a small-prime local factor vanishes, both the full and truncated products vanish. Also all fixed positive moments of the full and truncated factors have bounded averages: dominate them by a constant times products of functions of nonzero pairwise differences of the form product_{p|d}(1+O(1/p)), use Hölder over the finitely many pairs, and expand each one-variable weight in nonnegative squarefree divisor weights. Its Cesaro means of every fixed power are bounded since the divisor weights divided by their divisor are summable. The difference distribution has point probabilities O(1/log X), so the mean bound transfers. This proves L1 removal of the tail, not merely a pointwise bound on a truncated product. (For fixed r this is the same local method as [Kowalski's averages of Euler products](https://people.math.ethz.ch/~kowalski/singular-series-distribution.pdf), with finite root and congruence marks retained.)

The average of S_q is consequently (q/phi(q))^(r+1). The number of shift tuples has leading factor (log X/q)^r times the product of interval lengths (with the appropriate cell multiplicities), and root normalization is X/(phi(q)log X). Combining these gives the factorial moments of independent marked Poisson cell counts, with mean interval length divided by phi(q). Uniform tuple errors sum to o(1) after normalization for each fixed factorial moment. The root residue itself is asymptotically uniform.

These factorial moments determine the cell count laws (independent Poisson variables, moment determinate; tightness follows from the first moments and all fixed higher moments give uniform integrability). Taking arbitrarily fine disjoint interval cells gives the marked rate-one Poisson point process on every fixed window, with independent uniform reduced-residue marks. In particular events specifying the next consecutive primes include the prohibition of **all** other points between those marks, not a substitution of a pair or tuple main term for a consecutive-prime count. The point-process limit retains those empty-cell guards. Its first finitely many points have no ties and independent uniform marks, and the probability of having fewer than the requisite number of points in (0,T] tends to zero as T->infinity. Hence the root residue and any fixed number of its actual consecutive successors have the claimed asymptotically independent reduced-residue marks.

## 2. Exact local shared-endpoint structure and the chord consequence

At any odd prime p dividing the fixed wheel q, if R_j are the successive prime residues, their limiting distribution is iid uniform in F_p^×. Now g_i≡0 mod p iff R_i=R_(i+1), since 2 is invertible. For a chain of independent uniform states, the equality indicators of consecutive transitions are independent Bernoulli with probability 1/(p−1): conditional on the entire past through R_i, the next equality probability is constant. CRT makes these indicator families independent across the primes of a finite wheel. Therefore the finite-prime chord variables are independent across distinct fixed gap indices and each has the displayed finite product of moments.

This independence is special to the equality read used by the chord. Full marked gap residues do retain correlations from their common root. For example let psi_p(a)=1 if a=0 and −1/(p−1) otherwise, the additive Fourier transform of a uniform nonzero residue. For adjacent half-gap residues G_0,G_1, the local joint characteristic function is
```
E e_p(u G_0+v G_1)=psi_p(u/2) psi_p((u−v)/2) psi_p(v/2).
```
In particular two distinct nonzero frequency coefficients use three nonzero factors, rather than the four from multiplying marginals. The equality observer forgets this dependence; it is not valid to conclude that all modular difference coordinates are independent.

## 3. Removing the finite prime cutoff by an unconditional moment bound

This step is important: the marks are only known for fixed q, and C is not bounded. We use the standard uniform upper-bound sieve estimate for prime pairs with both endpoints <=3X,
```
# {p,p+2g prime, p+2g<=3X} <= C X C(g)/(log X)^2
```
uniformly for 1<=2g<=3X (absolute constants, with harmless small-prime exceptions). This is the usual two-form Selberg/Brun bound of the type quoted in equation (1) of [Goldston–Ledoan, The Jumping Champion Conjecture](https://arxiv.org/pdf/1102.4879). Only an upper bound is used here. For fixed r, all r successors of a root in [X,2X] are <=3X for sufficiently large X by the prime number theorem.

For each fixed exponent u, the mean of C(g)^u over integers g<=Z is bounded uniformly in Z: write it as the sum over squarefree divisors d|g with nonnegative weights product_(p|d)(((p−1)/(p−2))^u−1), and bound floor(Z/d)/Z by 1/d. The resulting Euler sum converges.

For a bin of actual gaps 2g in (H,2H], H>=log X, apply the pair sieve to all pairs (dropping consecutiveness for the upper bound) to get E_X[C(g)^u 1_bin] <=C_u H/log X. Also E_X[1_bin] <=C log X/H, because the sum of all literal consecutive gaps in the considered stretch is O(X). Both estimates hold at any fixed shifted gap index since those indices stay distinct and in the same O(X) range. Hölder with exponent 4 yields
```
E_X[C(g)^k 1_bin]
 <= (C_(4k) H/log X)^(1/4) (C log X/H)^(3/4)
 <= C_k (H/log X)^(-1/2).
```
Summing dyadic bins gives O_k(T^-1/2) for gap lengths above T log X, without any conjectural long-gap tail. This uses the actual composite-guarded gaps for the spacing/Markov estimate.

For lengths at most T log X, let C_y keep only odd primes <=y. By the same pair sieve and nonnegativity,
```
E_X[(C(g)^k-C_y(g)^k) 1_short]
 <= C/log X sum_(g<=T log X/2) (C(g)^(k+1)-C_y(g)^(k+1)).
```
For fixed T and y the upper limit of the right side is <=C T times the difference of the corresponding uniform-integer moments; this tends to zero as y grows by the divisor expansion. First send y->infinity at fixed T in the limsup, then T->infinity. This removes the cutoff in L^1 for every fixed power unconditionally. The same argument with higher powers implies L^r removal for every fixed r, since (A−B)^r<=A^r−B^r for 0<=B<=A and r>=1. Uniform moment bounds and Hölder/telescoping therefore remove the cutoff in any finite product at distinct indices. Combining with section 2 proves the conditional theorem.

## 4. Interpretation

The finite-dimensional chord law after sampling an actual prime is not the uniform-integer chord law: its activation probability is 1/(p−1), not 1/p. This corrects the wrong marginal model before comparing spectra. At leading order, the uniform-mark model predicts no nonzero ordinal-lag covariance of distinct chord values; any genuine long-range prime-gap claim needs quantitative subleading prime-tuple/avoidance control. A peak in a gap-size histogram or the integer-argument arithmetic Fourier series cannot establish that.

- [Uniform-integer pure-point mixed-power spectrum](https://github.com/eliottcassidy2000/each-problem/commit/224c4f76ba880ee09fc7f27436f6bc591f623944) gives a different observable.
- [Interior singular-series moments and prime-guard correction](https://github.com/eliottcassidy2000/each-problem/commit/183f36aad30051ddeae2c9a59d6b380042b9346d) keeps literal intermediate primes before exclusion.
- [Higher sieve polyspectral denominator tails](https://github.com/eliottcassidy2000/math/blob/2ef336a84d496e5f1250702fa461a0099599f538/research/ramanujan-higher-sieve-polyspectra-reduced-denominator-tail.md) and [Gilbreath residue-frequency readback](https://github.com/eliottcassidy2000/math/blob/2ef336a84d496e5f1250702fa461a0099599f538/research/euler-gilbreath-residue-bias-fourier-radical-readback.md): actual marked residue correlations are a different register from the equality-only chord.

No unconditional prime-gap limiting law, Hardy–Littlewood triangle-deficit bound, or Gilbreath proof follows.
