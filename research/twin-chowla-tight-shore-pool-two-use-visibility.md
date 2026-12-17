# Tight named shores force read-two after pooling all roots

The [pooled larger sieve](https://github.com/eliottcassidy2000/math/blob/e21ef408b48c0a8f70c087ee6efbab3ba7ae4719/research/ramanujan-pooled-chowla-live-prime-multiplicity-larger-sieve.md) applies without shore caps. Here the caps give a different bound, down to the visibility scale demonstrated by the [near-balanced reuse witnesses](https://github.com/eliottcassidy2000/math/blob/ff24abc7c850109e82a8ac534b782f4813c6edf4/research/twin-balanced-visibility-sharp-with-all-primitive-gates.md). The modulus can be squareful.

Fix odd q>1, an octave X<n<=2X of odd starts, T=(2X+2)/Y, and a cap R on both unitary root factors. Freeze the primes dividing q and the primes at most Y. Assume q>=T. For each live prime, its total multiplicity after pooling all eligible roots is at most the number of unitary divisors d of q in [q/R,R] with d<T. Each unordered admissible factor pair therefore costs at most two uses, or at most one if T<=sqrt(q).

## Why the same carrying factor cannot pay for two uses

A use of p>Y at one endpoint gives that endpoint as p d j, where d is the full factor assigned by the root to the carrying endpoint; the other factor is b=q/d. Because p is coprime to q, d divides the cofactor. Here j is a positive odd integer and j<T/d<=b. If carrying the left endpoint, p d j is -2 mod b; if carrying the right endpoint it is +2 mod b. For a fixed sign there is a unique possible j in (0,b), since p d is a unit modulo b. If both signs occur for the same d, their two odd j values add to a positive multiple of the odd integer b. The sum is even and strictly below 2b, impossible. If b=1 there is no possible j at all in (0,b). This proves the claim, without supposing the cofactor equals its assigned divisor.

## A short interval for the factor-pair marker

For an eligible unordered pair (d,b), the sum S=d+b is an integer in [2sqrt(q), R+q/R]. It identifies its unordered pair uniquely, since the product is fixed. If q=1 mod 4, S=q+1 mod 4 (use (d−1)(b−1)=0 mod 4); if q=3 mod 4, S=q+1 mod 8 because one factor is 1 and the other is 3 mod 4. Consequently the number of pairs is at most the number of points of the indicated arithmetic lattice in that real interval. In particular there is at most one pair if
```
(R−sqrt(q))²/R < 4  for q=1 mod 4,
(R−sqrt(q))²/R < 8  for q=3 mod 4.
```
This gives multiplicity at most two under cap slack asymptotic to any fixed constant below 2 q^(1/4), or below sqrt(8) q^(1/4) in the second residue class. If also q>=T², one prime cannot occur in two rows in this regime. Each row can read at most one live prime there: two distinct live primes would force q | n(n+2)/(p p') < T², including if both occur at the same endpoint. Thus those random live rows are independent after freezing. In the general read-two regime the usual read-two Hölder bound gives variance proxy 2 sum w_n² without restrictions on the number of primes per row.

The two-use result and factor two are both sharp under the tight cap: take q=35,R=7, X=1600,Y=440 and carrier p=449. The starts 2245 and 3143 are in the octave, with respective quotient pairs (449,321) and (449,629). Here 321=3·107 and 629=17·37, so all four gates pass and each row reads only 449 among the live primes. With all frozen signs positive the two outputs are identical, attaining the variance inflation two.

These are incidence and random-sign statements. They do not force cancellation of deterministic Möbius or Liouville values.
