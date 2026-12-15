# The composite-height lower-endpoint fence improves to 8.5696×10^45

This concerns only the hypothetical **odd first Gilbreath failure with a three-unit larger-parent loss**. If its marked plateau has composite height H, its first prime A must exceed **8.5696×10^45**. The previous explicit composite fence was [8×10^45](https://github.com/eliottcassidy2000/math/blob/1349abb92cf5386228e1ab43cc04a25669bb06f7/research/gilbreath-three-loss-explicit-lower-endpoint-2p2e34-composite-8e45.md). This improvement uses an exact wheel-based span for the composite branch rather than imposing any class equidistribution at its finite endpoint.

## Refine the composite span

There are L=345744867380 consecutive gaps, with M=L/2 disjoint pairs. In the composite branch H≥q² for q=345744867421, by the [factor cutoff and initial span argument](https://github.com/eliottcassidy2000/math/blob/3171171f95ad37dcabd47ce1cd7689c7ffd31858/research/gilbreath-three-loss-actual-prime-span-pair-wheel.md). If an odd prime p fails to divide H+2, the pair wheel forces at least floor(M/(p−1)) units of excess: p consecutive pair endpoints in a minimum-cost run cannot all be units modulo p. For p≤61 the actual plateau prime labels exceed p. Indeed any supporting interval starting at a prime ≤61 and containing L gaps includes the consecutive pair 61,67, whose half-gap 3 is not congruent to 1 mod H.

Let W59 and W61 be the products of the odd primes through 59 and 61. Split into three cases:

1. W59 does not divide H+2. A missing p≤59 gives span at least 2L+2q²(M+floor(M/58)).
2. W59 divides H+2 but W61 does not. Round H up to the first W59 multiple minus 2 at or above q², then apply p=61.
3. W61 divides H+2. Round H likewise with W61 and use the baseline span.

The exact case bounds are respectively 42042762381946530798998816910670222, 42241516519046429261515728158453588, and 60827783787484540947087291523098900. The first is the common span lower bound Y. These are conservative in that no claim is made about realizing exact quotient costs.

## Use the entire certified span

By the prior endpoint result it suffices to test 8×10^45<A≤8.5696×10^45. Both ends of (A,A+Y] are in the range of the ε=2.4530×10^−12 Chebyshev error in [Broadbent–Kadiri–Lumley–Ng–Wilk, Table 14, log threshold 100](https://arxiv.org/pdf/2002.11068#page=31). Since log(A+Y)<106, that interval contains at least
```
[Y−ε(2A+Y)]/106
```
primes. On the actual marked plateau it contains at most 2+Y/(H+2) primes by the pair bound. At the stated largest A and smallest H=q², the lower bound strictly exceeds the upper bound. That inequality stays true throughout the tested range. The result is unconditional given the structural three-loss branch conditions, but does not make a prime-height or arbitrary-failure claim.

```js
const L=345744867380n,M=L/2n,q=345744867421n,h=q*q;
const W59=961380175077106319535n,W61=61n*W59;
const next=W=>((h+1n)/W+1n)*W-2n;
const span=(x,p)=>2n*L+2n*x*(M+(p===0n?0n:M/(p-1n)));
const Y=span(h,59n);
if(Y!==42042762381946530798998816910670222n ||
   span(next(W59),61n)<Y || span(next(W61),0n)<Y) throw Error("span");
const A=85696n*10n**41n,den=10n**16n,num=24530n;
const thetaLowerScaled=Y*den-num*(2n*A+Y);
if(thetaLowerScaled*(h+2n)<=106n*den*(2n*(h+2n)+Y))
 throw Error("density gap");
```
