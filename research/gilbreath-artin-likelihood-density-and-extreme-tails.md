# The Artin-wheel likelihood has a smooth positive density and explicit tail scales

Combine the [unconditional independent-product limit](https://github.com/eliottcassidy2000/math/commit/62c48b3cdc394c57ed3703ada57e01ab1ada1355) with [the order-mass support test](https://github.com/eliottcassidy2000/abstract-structures/commit/0b83ff0db1552fd29ee75be0a709f167abacf573). Write L for the normalized limiting likelihood and S=log L. At a non-Artin prime p, let h=ord_p(2), m=p−h, and let J be the number of distinct previously vacant residues hit by the edits. Then
```
  g_p=log R_p=log((m−J)/m)−2log(1−1/p),        S=sum_p g_p,
  Pr(J=0)=h²/p², Pr(J=1)=m(2h+1)/p², Pr(J=2)=m(m−1)/p².
```
The g_p are independent. This concerns the arithmetic weight of admissible shapes, not occurrence of consecutive primes.

## Unconditional regularity

**S has a C-infinity density, positive everywhere in the interior of its support, and its support is a whole half-line (possibly the whole line).** The same holds in the positive coordinate L, after exponentiation, and under the normalized marked-origin weighting.

For a frequency T=|tau| large, consider primes p≡1 mod 8 in [4T,8T]. They are all non-Artin. Except for O(c² T/log T) of them, h>c sqrt T, for any sufficiently small fixed c>0: primes with h<=c sqrt T divide the nonzero integer product of (2^d−1) over d up to c sqrt T, whose logarithm is O(c² T). By the ordinary prime number theorem in fixed progressions, there are ≫T/log T primes in the stated interval and class. On a positive fraction of them both Pr(J=2)≫1 and Pr(J=1)≫1/sqrt T, since m>=p/2. The phase difference on these two outcomes is
```
     |tau| log((m−1)/(m−2)),
```
bounded above and below by absolute positive constants away from 2pi multiples. Expanding the squared characteristic function as a pair sum gives |E exp(i tau g_p)|² <= 1−c'/sqrt T for these primes. Multiplication therefore gives
```
             |E exp(i tau S)| <= exp(−c'' sqrt T/log T).
```
Fourier inversion with arbitrary polynomial factors proves smoothness.

Writing a_p,b_p for the smallest and largest local logs, the support's lower endpoint is a=sum a_p (possibly −infinity), and sum b_p diverges by the class 1 mod 8. To approximate any x>a, first choose M large so all moves b_p−a_p at p>M are tiny and the running lower endpoint is below x. Take N>M so the largest finite sum with minima on p<=M and maxima afterward exceeds x. From the all-minimum sum through N, add a prefix of the small increments until crossing x. The requested finite pattern has positive probability; the independent tail can be made arbitrarily small with positive probability. This fills the entire support, not just its endpoints. To get strict positivity, split the primes in two parts containing respectively the classes 1 and 9 mod 16. Both independent partial sums have smooth densities and whole half-line supports by the same arguments. For an interior x, choose a small neighborhood where the first density is positive and whose translate by x lies in the second support's interior. The convolution is then strictly positive at x. Multiplication by the positive likelihood for the origin-weighted law preserves these conclusions.

## Logarithmic tails from local extrema

A general elementary rule applies to both signs. If the cumulative maximal upward excursion for Y=±S satisfies F(y)=a_* log log y+c_*+o(1) with a_*>0, then
```
 log log(1 / Pr(Y>x)) ~ exp((x−c_*)/a_*).
```
If only F(y)=(a_*+o(1)) log log y is known, the corresponding statement is log log log(1/Pr(Y>x))/x -> 1/a_*. To prove it, for t>=1 bound the log moment by t F(t)+O(t/log t): the primes above t have total O(t² sum_(p>t) p^(-2)) by the second-order local estimate. For the lower bound on log moments one may force all maxima below t/(log t)^2 at cost O(t/(log t)^2) in log probability (each extremal probability is at least p^(-2)); the unforced factors have E exp(t g_p)>=1 or E exp(−t g_p)>=1 by convexity and E R_p=1. For the tail upper bound use Markov with t chosen just below F(t)=x. For the lower bound force all maxima up to y with F(y) just above x: their joint probability is at least exp(−C y), and the independent residual can be restricted to size o(1). Using an arbitrary fixed offset epsilon in the bounded-constant case and then sending epsilon to zero proves the asymptotic.

**Upper side under Hooley.** Let A be the Artin density and K the [Artin Mertens constant](https://github.com/eliottcassidy2000/math/commit/570e1c10b8e2c866aa09acb7e0e1a9623540221d). Here a_+=2(1−A), c_+=2 log(e^gamma K/2). Thus log log(1/Pr(L>z)) ~ (e^gamma K/2)^(-2/a_+) z^(1/a_+). The local mean and the power of that double logarithm are genuinely different scales.

**Lower side under fixed-index splitting-field GRH.** Let delta_j be the density of residual index j=(p−1)/ord_p(2), supplied by [Moree's near-primitive-root theorem](https://arxiv.org/abs/1112.5090) with its GRH input for the corresponding Kummer fields (not just squarefree first-index fields). Its Table 1 gives delta_2=3A/4>0, so the lower edge is zero under this hypothesis. Uniformly in j>=2 the maximal downward log has size 2/((j−1)p)+O(1/p²). For each fixed j use the prime density and partial summation; the indices j>J contribute at most 2/J times the full harmonic prime sum. Therefore
```
 a_− = 2 sum_(j>=2) delta_j/(j−1) > 0,
 log log log(1/Pr(L<1/z)) / log z -> 1/a_−.
```
Using Moree's Euler factors gives a_− approximately 0.71519 (summing the explicit Euler-product coefficients through 10^6 gives 0.715190565... and the remaining absolute error is at most 0.000002), versus a_+ approximately 1.25209. The two tails thus distinguish the order spectrum, not merely the density of primes that fail the Artin test. Unconditionally the support and density assertions above still hold with the lower edge characterized by the order-mass sum, not evaluated here.

**Unconditional upper-tail envelope.** The fixed cubic splitting test gives upper Artin density 5/12, hence the upper excursion has lower leading coefficient at least 7/6 and upper coefficient at most 2. The same Markov and forcing arguments, with these one-sided sums in place of a limit, give liminf log log log(1/Pr(L>z))/log z >= 1/2 and limsup <= 6/7. This does not assume that the Artin prime density exists.
