# Exact same-sign star profile and full dyadic denominators without grouping

Let s≥2, with prime bank p₁<⋯<pₛ, sum S and normalization H. Write B for the unit alternating cube, and T_i for the prime-weighted one-step shift on axis i. The legal signed trade
```
A(u) = −uB − sum_i T_i B,       u = 0,1,2,...
```
has the following exact cost in units of H:
```
S + [ (s+1−2^(s−1))u
      + sum_{T⊆[s], |T|≥2} (u − sum_{i∈T} p_i + max_{i∈T} p_i)_+ ] / 2^(s−1).
```
Here x_+=max(x,0). This extends the [three-axis same-sign profile](https://github.com/eliottcassidy2000/math/blob/edf39796a2e52517c7bd756735b6ee619fc5c78e/research/ramanujan_mixed_prime_three_single_shifts_exact_profile_20261214.md) to all dimensions and complements the [opposite-sign star construction](https://github.com/eliottcassidy2000/math/blob/48a426be8ba2ff7a790c22ce1c4de387766b1ae7/research/mixed_prime_star_cube_linear_cost_full_denominator_20261214.md). In particular the same-sign template realizes the full denominator for *odd* s≥3 without combining any sheets into product-sized blocks.

**Proof.** Outside the unit cube the singly shifted cubes are disjoint, with 2^(s−1) outside sites of cost p_i on axis i. An outside site has just one weight, and along every axis the contribution is its absolute weight: on the outside axis the outgoing prefix is zero, and along each other axis the line at the outside coordinate consists of a binary pair. Inside, write T for the occupied coordinates (those equal to one), q(T)=sum_{i∈T}p_i. The origin costs u. At a nonempty T each axis i∈T offers p_i+|q(T)−p_i−u|: on that line the weight at level two forces the outgoing prefix to have absolute value p_i, while the incoming absolute value is |q(T)−p_i−u|. Directions outside T start at level zero and offer only |q(T)−u|, already bounded by each candidate for i∈T. Taking the maximum gives q(T)−u+2(u−q(T)+max_{i∈T}p_i)_+. Sum the inside and outside costs and divide by 2^s.

**Earliest full denominator within this signed family.** For even s the linear numerator coefficient is odd (also at s=2); u=1 yields the full denominator. For odd s≥3 it is even. Up to u=p₂ only the threshold p₁ can be crossed, with multiplicity s−1 even. At u=p₂+1 the new threshold p₂ has multiplicity s−2 odd. No subset of size ≥3 contributes there because p₁+p₂>p₂+1. Hence the correction numerator is odd at p₂+1. This is the first *parameter* giving the full denominator, not necessarily the minimum cost over parameters or arbitrary trades. For example in the bank {2,3,5,7,11}, taking u=4 gives S−29/16 = **419/16**. Keeping all shifts single makes the cost depend additively on the larger primes; their positions still enter the later breakpoints. No claim on unrestricted Erdős #600.

## Optimizing within the same-sign family without enumerating subsets

Count the positive breakpoints by the polynomial
```
G(X) = sum_{j=1}^s ( product_{i<j} (1+X^p_i) − 1 ).
```
A nonempty predecessor subset contributes once, with j its fixed larger index. Prefix subset-sum DP computes G in O(sS) integer operations: keep the current product, add its positive-degree coefficients to G, then multiply by the next binomial. The numerator has forward difference s+1−2^(s−1) plus the cumulative coefficient count through u. Thus the objective is convex; for the full denominator retain only u with odd numerator. Testing u=0 through S suffices: beyond S all breakpoints have passed and the normalized slope is one, so parity cannot change there. The two scans (DP and forward differences) are pseudopolynomial in the prime sum, rather than exponential in the number of sheets.

For the first seven prime sheets the best full-denominator witness **in this family** is **51+9/64** at u=14, versus 54+49/64 at u=p₂+1. For nine sheets the best is **83+159/256** at u=29. The optimizing parameter need not be the first denominator-producing one.
