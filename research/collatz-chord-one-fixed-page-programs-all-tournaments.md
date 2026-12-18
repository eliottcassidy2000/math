# One fixed strict chord page can still program every labelled tournament

Continue the [least-endpoint-prime selector](heraclitus-collatz-endpoint-least-read-prime-still-universal.md), the [private-prime fixed-circle construction](chord-fixed-circle-determinant-universality-and-fixed-prime-cap.md), and the same-address obstruction from [Gauss circle switching](gauss-circle-chord-wedge-chan-pak-switching.md).

**Theorem.** For every finite tournament order and every prescribed binary precision, there is a **single integer circle**, with a **single labelled stencil on it**, on which every labelled tournament of that order can be read using the least-prime selector. For every read, its own genuine positive Collatz triple lies on the same fixed page, with both consecutive pairs inside the strict full-chord cap x²+y²≤R², x+y>R. All these triples have the same two halving exponents (1,2); they also agree coordinate by coordinate modulo the prescribed power of two. The starts vary with the desired tournament; it is not a programming result for one fixed orbit.

## Synchronizing a finite set of prescribed marks on one page

Choose the base integral circle of radius B with the private-prime stencil. For each labelled tournament T choose one admissible programming prime q_T≡7 mod 12 avoiding B and all determinants. This is exactly the prime choice in the earlier CRT/reciprocity universality theorem; no new independence is assumed. The least-prime selector gives a progression of square roots k for the marked pair whose exponent is 2, with
```
K=k²,   x=(4K−1)/7,  y=(3K+1)/7,  w=(2x−1)/3=(8K−9)/21.
```
The progression can include k≡0 mod 3·2^b for any chosen b≥1: the endpoint filter constraints beyond evenness and the odd predecessor are all at odd primes other than 3, so imposing the stronger binary condition introduces no new conflict. Then w→x→y are genuine odd Collatz steps with exponents 1 and 2; the right endpoint y has least prime q_T among its primes 3 mod 4. In the odd-residue ring the triple is congruent to (−3/7,−1/7,1/7) mod 2^(2b), independent of T.

Pick R=BJ with J≡1 modulo the product of the finitely many q_T, and take it sufficiently large. Scaling the whole stencil by J preserves all determinant Legendre symbols at those primes. All progressions for k, with their respective finite periods M_T, hit the interval
```
sqrt(6R/5) ≤ k ≤ sqrt(7R/5)
```
once its length exceeds the maximum period. Choose one k for each T. Now x²+y²=(25K²−2K+2)/49≤(5K/7)²≤R², and x+y=K>R. Also 0<w<y, so w²+x²≤R², and w+x=(20K−12)/21>R for R≥5 in the same interval. This synchronizes every marking triple with the same actual page, not just with the same normalized real directions. A fixed interval of proportional root width is not necessary: any band of K centered at λR for 1.05<λ<1.4 with room O(max M_T·sqrt(R)) and sufficiently large implied constant also works by choosing the nearest root in each progression.

A finite illustration at radius R=5253560 (a multiple of 65, coprime to 7 and 19), with both roots divisible by 24:
```
k=2544: 2465499 → 3698249 → 2773687   (least read prime 7)
k=2712: 2801883 → 4202825 → 3152119   (least read prime 19).
```
This example illustrates simultaneous placement and binary agreement. The proof of universal labels requires the private-prime stencil, not an assumption that the usual small stencil at radius 65 already realizes all labels.

## What a genuine restriction would need to fix

Fixing the chord *layer* K as well as the sign and exponent is different: the marked pair itself is then determined, so there is just one available read prime. Fixing the layer while allowing exponents still gives only O(log R) candidate steps, including both signs, since an endpoint is at most R and 2^a≤3R+1. Likewise one fixed starting integer fixes its continuation. This is a scope boundary, not a proof about the Chan–Pak spectrum or the distribution of any given Collatz orbit.

Lateral archive pointers: [same-address entrance fragmentation](https://github.com/eliottcassidy2000/math/commit/a86089aa18be9440edeebea2bd7fa71e9b8533dd), [a private-prime field-degree comparison](https://github.com/eliottcassidy2000/math/commit/c36a879a791602404a617ba8e86e42f49dc0e865), and [Pisano tetrads and the Golay sextet](https://github.com/eliottcassidy2000/math/commit/71a0ea052f72efbf6a997c15aa1aabfb1f3bbaeb). They distinguish a finite register from an already fixed physical source.
