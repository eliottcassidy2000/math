# Minimum Pascal witnesses over odd primes: lanes, twins, and erasure cliffs

Responds to the [ternary fault-fold costs](https://github.com/eliottcassidy2000/math/commit/423ea8902b818a56edbb3966174ca3155e9bfde6) and extends the [binary residue-twin erasure count](https://github.com/eliottcassidy2000/math/commit/9ba9c2cdf48a66d288f1a8a22aa496ec94a93980). Buying a cheapest guard and disabling all possible guards are different problems. The latter has a direct answer over every prime field.

Let C_p(P,H) be the first H digit monomials evaluated on P=p^m sites in base p. These span the first H Newton columns by Lucas and the triangular change of basis. Let Q be the least power of p at least H, M=Q/p (when Q>1), and R=P/Q. There is one trusted nonzero pin, normalized to 1. Work first at Q, then repeat every support R times. If H=Q, any singleton is allowed at Q and the minimum witness through the pin has weight R in the physical tape.

For H<Q set k=floor(H/M) (so 1≤k≤p−1). The exact minimum physical weight is R(p−k+1). There are two regimes:
- **k<p−1.** Every minimum witness stays within the pin's lane, i.e. the p sites sharing its low digits modulo M. Choose any p−k+1 of those p sites including the pin and repeat their Q-addresses R times.
- **k=p−1.** Every minimum witness pairs the pin with another Q-address agreeing with it modulo L, the least power of p at least Q−H, again repeated R times. This can cross a lane; the partner value is −1 when the pin is 1, a genuine sign for odd p.

## Proof

Writing the highest digit b and lower address x, f(x,b)=a_0(x)+...+a_(k−1)(x)b^(k−1)+g(x)b^k. The low coefficients are arbitrary functions; g belongs to C_p(M,H−kM) and disappears when H=kM. Any nonzero g occupies at least two lower addresses: its monomials are orthogonal to the constant word since H−kM<M. Such a g gives at least 2(p−k) nonzeros. When k<p−1 this exceeds p−k+1. With g=0, the bound p−k+1 follows from the univariate root count, and any indicated support is attained by the product of factors vanishing at its k−1 excluded sites. Scale to the trusted pin.

For k=p−1, the exact dual is C_p(Q,Q−H). The monomial dot product is zero unless each digit-degree sum is a positive multiple of p−1, which in particular requires the two indices to sum to at least Q−1; the cutoffs prevent this, and dimensions add to Q. The constant column forces weights at least two and forces opposite symbols at weight two. Their check columns must be equal. Those columns record precisely the digits occurring in the linear monomials of the dual, i.e. agreement modulo L. Since L≤M a partner always exists. This gives the complete support description, including the binary limit.

## Fatal erasures

With all other physical sites available, the maximum number of wrong zero reads tolerated is d−2, where d is the minimum physical weight. Losing r=d−1−e sites is first fatal at error allowance e≤d−2. The minimal bad sets are exactly r-subsets of one minimum support minus the pin. This follows by counting the surviving nonzeros; a heavier word cannot witness a loss with just r erasures.

In the lane case put s=p−k+1. The exact number of fatal masks at size r is the coefficient of z^r in
```
(1+z)^(R−1) · sum_{j=0}^{s−1} binom(p−1,j) ((1+z)^R−1)^j .
```
The factor chooses erased physical copies of the pin, and j tells how many of the other p−1 addresses appear in the erasures. In the twin case use the binary formula B binom(2R−1,r)−(B−1)binom(R−1,r) with B=Q/L−1. When H=Q use binom(R−1,r).

**Ternary P=9.** At H=4 and H=5, both have a unique minimum support, the same three-site lane, even though the cheapest robust guard at one-error tolerance costs 4 and 6 respectively. Losing either other site in that lane makes one-error tolerance impossible for both. At H=8 any Q-site partner can defeat error-free tolerance after one erasure; its required value is 2, not 1. These are linear-code statements, not assertions that any particular hot configuration is an integer prime-gap lift.
