# Primitive Fermat traces: uniform square-root sieve and exact singular-prime cost

The [offset conic sieve](https://github.com/eliottcassidy2000/math/blob/main/research/fermat-offset-conic-square-root-sieve-and-bott-rows.md) counts in an uncompressed offset interval. This transfers the sqrt-length bound to the **primitive trace coordinate**, with a constant independent of depth, and computes exactly what a prime dividing the rung can still reject at higher precision.

Let F=2^M+1, M=2^n, and suppose complementary factors have depth r≥1. Put B=2^r, z=B²/4, and write the factors as 1+aB,1+bB. The trace q=(a+b)/B satisfies
```
X² = z q² + q − 2^M/B²,     X=(b−a)/2,
(2zq+1)² − F = 4z X².
```
For actual factors the first identity is integral; more generally take 2r≤M. At odd primes, 2z is a unit and 4z is a unit square. Thus the trace is tested by y²−F with y=2zq+1. Importantly the diameter used in the sieve remains the diameter of the q interval, not the diameter of its dilated image in y.

## A uniform bound at any given rung and depth

At p not dividing F the number of allowable q residues mod p is (p+χ_p(F))/2, where zero is included. Indeed the sum of χ_p(y²−F) is −1: the equation y²−x²=F has p−1 solutions by factoring into two linear coordinates. There are 1+χ_p(F) zero residues. If p|F, the first test accepts all p residues, but the exceptional primes cost uniformly little:
```
ord_p(2)=2M  =>  p≥2M+1,
Σ_{p|F} log(p)/p ≤ log(F)/(2M+1) < 1.
```
The order identity follows because 2^M≡−1 and M is a power of 2. With good primes truncated at Q, the sum of log(p) divided by the number of allowed q residues is 2 log Q+O(1), with an absolute error from the standard Mertens estimate, the bounded bad-prime cost, and the convergent Σ log(p)/p². Apply [Gallagher's larger sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/18/0/97714/a-larger-sieve) to any q interval of length H≥2. The pair-difference inequality divides Σ_{p≤Q} log p−log H by the preceding sum minus log H. Taking Q=C√H for one absolute C makes the denominator ≥1 and gives **O(√H)**, already from those finitely many local checks. This is uniform as r changes, even though the actual slope 2z of the trace chart is unbounded. It applies to one rung and depth at a time, not to existential union over all rungs.

## Exact extra rejection from singular primes

For an odd prime p and F=p^m u with u a unit, write A_m(u) for the normalized p-adic measure of q for which y²−F is a square in Z_p. The affine map q↦y preserves measure. For m≥2, y units all pass; on y=pY, divide by p². Therefore
```
A_1 = 1−1/p,
A_m = 1−1/p + A_(m−2)/p  for m≥2.
```
The m=1 singular branch has valuation exactly one and cannot pass. At m=0, with χ=χ_p(u),
```
A_0 = (p−2−χ)/(2p) + (1+χ)/(2p(p+1)).
```
The first term is the nonzero square branch. In either simple zero class the polynomial maps that class bijectively and measure-preservingly onto pZ_p (solve y²=u+w by Hensel); the conditional square probability in pZ_p is 1/[2(p+1)], summing the positive even valuations and taking half their units. Hence the exact rejected fraction at p|F is p^(−k)(1−A_0(u)) for m=2k, or p^(−k−1) for m=2k+1. In particular a divisor prime of multiplicity one deletes an entire named class at precision p² even though it deletes none at precision p. The condition y not divisible by p in this case is necessary for any factor pair.

In fact a compatible y determines the unordered local exponent split of that factor pair: if 2v_p(y)<m it is {v_p(y),m−v_p(y)}; if m is even and v_p(y)≥m/2 it is {m/2,m/2}; and the remaining high-valuation case for odd m is impossible. For the first case Hensel chooses the root x of y²−F congruent to y after scaling by p^v; then y+x has valuation v and (y+x)(y−x)=F. For the equal case both factors have valuation at least m/2 and the product fixes both. Roots of the local square test are not an integral factor pair or a common global orientation.

This uses the fixed Fermat form only. The square-root count is a necessary filter, not a proof of a sixth Fermat prime or of compositeness at every later rung.
