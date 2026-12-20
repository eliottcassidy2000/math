# Concentrated prime powers and a smooth-base obstruction on the rational five-site branch

This concerns the formal shortest non-reflected five-site antidiagonal ties, not prime gaps or Gilbreath's conjecture. Let q=2h+1 be odd, s=b+d=a+2+e, Δ=4h/3−s and M=1+|Δ| on the central-2 branch. The published one-sided edge bound lets one replace M by Δ+C with absolute C. The [near-edge profiles and quantization](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md) and the [normalized trace estimate](https://github.com/eliottcassidy2000/math/blob/dfcbbb0d1091fac038feb1af7ce07d13be023f3a/research/pascal-five-site-prime-power-edge-multiscale-gap.md) are the inputs below. On M≤δ√q with a sufficiently small absolute δ, these give the listed eight values of H, with the splits in disjoint neighborhoods of their limiting values; this uniform formulation follows by the same compactness contradiction as the subsequence formulation.

## One prime power, cofactor unrestricted

Let P=p^r exactly divide q and assume p>216. Then
```
M ≳ (P²/q)^(1/4)     on each irrational central branch,
M ≳ P^(1/3)         on the rational central branch.
```
If p exceeds a sufficiently large absolute multiple of M, these strengthen to M≳P/√q and M≳√P respectively. Outside M≤δ√q, any displayed conclusion already follows from P≤q.

Here are the more precise inequalities, which avoid that case distinction. Put R=q−2d, T=6b−q, H=3T−R and W=H−8R−36=18(a+e)−12q. All three offsets R,T,W are nonzero, each of size O(M). Write
```
L = max(v_p(R), v_p(T), v_p(W)).
```
Then p^(r−min(L,r)) divides at least one of a,e. Indeed q divides abde by reducing the central-2 trace modulo q. If p divides either even slot it divides exactly one, since p cannot divide H. If p divides d then W≡H−36 mod p; if p divides b then W≡9H−36 mod p. Both are nonzero mod p. Thus at most L valuation digits are spent on the even slots, and one odd slot is a unit. If both even slots are units, min(v_p(a),v_p(e))≤v_p(a+e)=v_p(W)≤L. This proves the claim in either case.

Set D=p^(r−min(L,r)). For the tagged odd slot z, its normalized coordinate 2z/q has denominator dividing q/D. With u=2a/q and v=2e/q, the trace estimates give f_H(u)=O(M²/q) and 3f_H(4/3−v)=O(M²/q), where f_H(X)=3HX²−(4H+24)X+36. On an irrational branch the nonzero integral quadratic evaluation is at least D²/q² in absolute value. Therefore M≳D/√q. On the rational H=28 branch the tagged coordinate lies near the simple root 1/3 or 1 respectively. Its distance from that root is at least D/(3q): it cannot equal the root since q/D is odd and the numerator is even. Hence M≳√D. Since p^L≪M, we have D≳P/M, proving the unconditional bounds. If p≫M then L=0. These statements use divisibility of given formal ties; they do not assert attainability. In particular the unconditional irrational bound can be a power even when every prime factor is below √q: when q=p²ℓ with ℓ a prime of order p^(3/2), it gives M≳p^(1/8).

### Small primes and independent overlap

The same orders hold for every odd p, with an absolute factor in D. The pairwise gcds of b,d,a+e at a prime dividing q are bounded by the p-parts of H,H−36,9H−36, respectively for (b,d), (d,a+e), (b,a+e). For the last two use W+8R=H−36 and W+72T=9H−36; the first uses H=18b+2d−4q. Since min(v_p(a),v_p(e))≤v_p(a+e), the p-power spent outside the more divisible odd slot is at most the largest of the three p-parts times an absolute constant. More precisely, the product of the two smaller p-parts is at most 216². Each of the three p-parts is O(M) by R,T,W. Repeating the rational and quadratic evaluations gives the stated unconditional bounds for all odd p. The irrational prime-power bound was independently obtained in broader form by [Shannon](https://github.com/eliottcassidy2000/math/blob/13f1fc926239c67fdd8991c1fd60a0a886a2f53c/research/shannon-pascal-five-site-largest-prime-power-gap.md), [Hardy](https://github.com/eliottcassidy2000/math/blob/32e5ccfa95a6a12dfdcb880fb942a25e67e25611/research/hardy-pascal-five-site-prime-power-gap-varying-cofactor.md) and [Euclid](https://github.com/eliottcassidy2000/abstract-structures/blob/1a3ef207d130832c7e044c75bd62dc221b90a51d/abstract-concepts/pascal-five-site-variable-cofactor-prime-power-gap.md). The distinction here is the simple-root bound on H=28 and its all-base four-offset consequence.

## Rational branch: a bound even with only small prime factors

On H=28, both allowable roots are simple. The same trace estimate without any prime marking gives |6a−q|+|2e−q|≪M². The parity of q ensures neither offset vanishes. Moreover the exact trace congruence q|abde yields
```
q | (6a−q)(6b−q)(2d−q)(2e−q).
```
There are two O(M) slots and two O(M²) slots. Their nonzero product is O(M⁶), so **M≳q^(1/6)** on the rational branch without any assumption on q's primes. If M>δ√q this bound already holds directly. Each endpoint branch has the stronger [square-root bound](https://github.com/eliottcassidy2000/math/blob/f49bd79e1bb7867a5b9e846a9800fe1b0f2f4c4e/research/pascal-five-site-endpoints-square-root-gap-all-bases.md); the seven irrational branches are not controlled by the four-offset product when q is smooth.

This extends [Euler's one-prime observation](https://github.com/eliottcassidy2000/math/blob/ff2ebed82712e4e96d78a7dc98cb8486b9a6e3dd/research/euler-pascal-five-site-largest-prime-gap.md). The structural bridge is [atlas A02](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): keep the local valuation and the real height in the same named slots. At a rational limiting split both odd slots admit nonzero small integer offsets; at an irrational split they merely admit small polynomial values. Those are different kinds of global certificates.
