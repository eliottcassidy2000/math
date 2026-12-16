# The shared-start circle invariant for every powers-of-four tower

[Gauss's common-start theorem](https://github.com/eliottcassidy2000/math/blob/6e264a5a403605a1ed18aea0723d7162b973da7b/research/gilbreath-four-phase-common-start-amplitude-circle-exponent.md) reduces the joint primorial cost to a circle invariant δ(A): minimize over u the length of an arc containing 0 and all the points 1/2+du mod 1, d∈A. Here are exact values for every geometric tower, without testing the increasingly many circle breakpoints.

Let (A_{q,k}=\{1,q,\ldots,q^{k-1}\}), for integer q≥2 and k≥1.

- For **even q≥4**,
  (delta(A_{q,k})=(1-q^{-(k-1)})/[2(q-1)]).
- For **q=2**, the answers for k=1, k=2, and k≥3 are respectively (0,1/4,1/3).
- For **odd q**, δ is zero.

For powers of four, the exact common-start primorial exponent is therefore

    3/(7+2·4^(−(k−1))).

For k=1,2,3 this gives 1/3, 2/5, 8/19; the exponents increase to 3/7. These are fixed-amplitude-set asymptotics and joint wheel admissibility, not actual simultaneous consecutive-prime runs.

## The marked interval recurrence

For even q, write (x_i=1/2+q^i u\pmod1), i=0,…,k−1. An arc containing zero can be lifted to ([-a,b]) with (a,b≥0) and (a+b=\delta), keeping one chosen lift of each x_i. The recurrence is

    x_(i+1) = q x_i + 1/2 mod 1.

Whenever ((q+1)\delta<3/2), the actual small representatives must satisfy (x_{i+1}=q x_i±1/2), with the minus sign for positive x_i and the plus sign for negative x_i provided δ<1/2. An input (x_i=0) is impossible before the final step, since its successor would be 1/2. If there are both a positive and a negative input among x_0,…,x_(k−2), the two steps respectively imply

    q b + a ≥ 1/2,       q a + b ≥ 1/2.

Thus any mixture needs δ≥1/(q+1). This lower bound concerns the input marks; the final point may cross zero.

If all inputs are positive, backward iteration from the final point gives

    x_0 = [1−q^(−(k−1))]/[2(q−1)] + q^(−(k−1)) x_(k−1).

Since (x_{k-1}≥-a) and (x_0≤b), the arc must have span at least the constant term on the right. The all-negative case is its reflection. The bound is attained one-sided by taking (x_{k-1}=0) and iterating backward with (x_i=(x_{i+1}+1/2)/q); then choose (u=x_0−1/2).

For even q≥4 the one-sided candidate is below (1/(q+1)), so no shorter competing arc can mix signs. For q=2, k=2 the same reasoning gives 1/4. For k≥3, an arc shorter than 1/3 cannot mix signs, yet the one-sided lower bound is at least 3/8. The alternating orbit (1/6,-1/6,1/6,ldots) gives span 1/3. For odd q take (u=1/2); all points are zero.

## Why the powers of four really pass the zero-step wheel test

At every odd prime p the powers of four lie in the nonzero square subgroup. Thus the set of zero-step forbidden residues ({0\}\cup2A_{4,k}) has at most (1+(p-1)/2<p) residues. This verifies the remaining local hypothesis of the common-start theorem, and the amplitudes are coprime to 15. Substitution into (1/(3-4\delta)) gives the stated exponent. The same argument applies to any even square q coprime to 15, accounting at primes dividing q for the collapsed residues 0 and 2. The binary circle invariant is an instructive separate model: q=2 already fails the common-start small-prime condition at p=3 once k≥2.

The decreasing backward orbit is a genuine base-q spacing mechanism, not an inference from an observed list of tied optima. This separates the geometric four-power nesting from the other [power-of-four divisor and phase ladder](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/05-knowledge/results/twenty_aliquot_mod9_clock_and_tilings_20261204/README.md), where the same dilation appears in the arithmetic of an excess-two sigma equation.
