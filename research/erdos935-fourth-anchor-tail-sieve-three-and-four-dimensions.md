# Sieve the large-marker tail in the threshold-12 fourth-anchor pack

[Nemenyi's coefficient-pair sieve](https://github.com/eliottcassidy2000/math/blob/d2ac0a842397f6c4e337344f3f0190b6b45f803f/research/erdos935-threshold12-two-short-coefficient-sieve.md) gives a sieve of dimension 3/2 in the *small coefficient box*, but the tail only counts one rooted factor. Sifting the tail separately retains the same powers of X while strengthening the logarithms in both branches.

For unit discard at the anchor W⁴, with a fixed bound on discard at the predecessor W⁴−1, the new bounds are
```
remainder 1 on W⁴−1:  O(X^(1/50) (log X)^(-147/50)),
remainder 5 on W⁴−1:  O(X^(1/58) (log X)^(-159/58)).
```
If discard is bounded also at the third site (in particular for Hadamard's unit-discard pack), the logarithmic exponents improve to **−195/50** and **−207/58**, respectively. The asserted powers of X are unchanged. No conclusion about integer existence or the full Erdős #935 follows.

## Tail: at least three independent root targets, not three independent sieves

In a shell W~Y take a large squarefree marker b from either short factor, writing
```
h = W−1 or W+1 = C b^v u^12,    v=13 or 17,
```
where C belongs to a fixed finite bank by absorbing exceptional prime exponents modulo 12. Write W=h+epsilon with epsilon=±1. Outside finitely many exceptional primes, each of W, the other short factor, and W²+1 cannot have exact valuation one. At the {8} anchor W is 3-full, and the other factors inherit their odd-prime exponents from W⁴−1. In h-coordinates the forbidden simple roots are
```
−epsilon, −2epsilon, and −epsilon ± sqrt(−1) (when split).
```
They are distinct and nonzero away from 2. If the third site's discard is bounded too, add the roots of W⁴+1 or W⁴−2, according to whether the anchor is centered or last. These roots are distinct from the other targets and give nonzero h, apart from finitely many excluded primes.

For each nonzero h target modulo a good p, the map (b,u) ↦ C b^v u^12 on the unit torus modulo p is onto and each fibre has p−1 elements, since gcd(v,12)=1. Its derivatives are not both zero, and each solution mod p has exactly p lifts with the target polynomial still zero mod p². The other p²−p lifts have exact valuation one. Thus, if t(p) is the number of listed root targets, the bad local density on the full (b,u) rectangle is
```
g(p) = t(p) · (p−1)² / p³ = t(p)/p + O(1/p²).
```
The target sets are disjoint before lifting. The first two targets contribute dimension two; W²+1 contributes one by primes 1 mod 4. The extra quartic has mean root count one, either by the congruence p=1 mod 8 or by transitivity for the irreducible x⁴−2. More explicitly, in the latter case the degree-one prime ideals in Q(2^(1/4)) give its root count away from the index and discriminant primes, and the higher degree prime ideals make a summable correction to the number-field Mertens sum. Therefore the total sieve dimension is exactly delta=3 or 4.

## Uniform rectangular upper bound

For B<=b<2B and 1<=u<=U with U of order (Y/B^v)^(1/12), simultaneously forbidden conditions at a squarefree modulus d occupy at most d⁴ residue classes modulo d². Counting each class gives main term BU g(d) and error O((B+U)d²+d⁴). In the elementary [Selberg weight computation](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) used also in Nemenyi's note, choose weight length R=min(B,U)^(1/20) and sift primes up to R^(1/20). The pair-of-weights error is O((B+U)R⁶+R¹⁰), negligible compared to BU/(log min(B,U))^delta. The main denominator is at least a constant times the full Euler product for h(p)=g(p)/(1−g(p)) over the sifting primes: in the normalized product, expected log d is at most (4+o(1)) log of the sieving limit, so a fixed positive fraction lies below R. The rectangle count is therefore O(BU/(log min(B,U))^delta). This counts both factors and the anchor through a single disjoint-root local test and requires no uniform prime distribution in moving coefficient fields.

## Rebalance

For a marker cutoff Z, the small box remains O(Z²/(log Z)^(3/2)) by the coefficient-pair sieve and determinant gap. In the tail Z<B<=Y^(3/(4v)), both B and U are positive powers of Y for the cutoff below, so the rectangular sieve gives the total dyadic-tail estimate
```
O(Y^(1/12) Z^(1−v/12) / (log Y)^delta).
```
The unsifted part B>Y^(3/(4v)) costs O(Y^(1/v+(v−12)/(48v))), smaller by a fixed power of Y than Y^(2/(12+v)), for v=13 and v=17. Thus with
```
Z = Y^(1/(12+v)) (log Y)^[12(3/2−delta)/(12+v)]
```
the two costs match and the savings exponent is 3/2+24(delta−3/2)/(12+v). Sum dyadic shells and use Y<=X^(1/4). This combines the [marked determinant scope](https://github.com/eliottcassidy2000/math/blob/36c7a073a776dfdc7646c05ffac9f263fa9ee010/research/erdos935-remainder-five-determinant-gap.md), [Littlewood's anchor condition](https://github.com/eliottcassidy2000/math/blob/a8f36f8b98bb0bcc57938a32bcdc51a75f020a31/research/littlewood-erdos935-threshold12-factor-and-anchor-little-o.md), and the [local oriented orders](https://github.com/eliottcassidy2000/math/blob/47fad75862f4461598687a64c913b145eebc0049/research/gauss-erdos935-twelve-remainder-triple-oriented-local-density.md).
