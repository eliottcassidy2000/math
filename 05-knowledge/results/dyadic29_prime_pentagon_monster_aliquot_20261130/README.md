# The dyadic 29 triangle, the prime pentagon, and the Monster aliquot square

November 30, 2026. This extends the [prime Collatz pentagons](../prime_collatz_moore_atkin_lehner_20261130/README.md), the [quadratic pair returns](../moore_square_trades_20261129/DYNAMICS.md), the [Monster class-versus-valuation distinction](../monster_divisor_torsion_thresholds_20261129/README.md), and the [prior 66→78 aliquot grammar](../aliquot_66_five_fifteen_20261028/PROOFS.md). Write s(n)=σ(n)−n for the sum of proper divisors.

## 1. Why 5, 7 and 29 occur together in the quadratic return

Put y=4x at x↦x²−29/16. The resulting integer rule on this orbit is y↦(y²−29)/4, with

    −7 → 5 → −1 → −7.

On magnitudes, the first step agrees with the minus Collatz step 7→5, and the second with the plus step 5→1. The last one, 1→7, is a quadratic jump; it is not a Collatz step under either sign. The prime-only Collatz edge 5→7 replaces the two-step excursion through 1 and closes the minus two-cycle. Keeping this 5→7 but replacing the 7→5 return with the all-plus chain 7→11→17→13→5 makes the specified pentagon. This is a marked path replacement, not a conjugacy of the maps.

**Dyadic uniqueness.** Among maps g(y)=(y²−D)/A with A a positive power of two, the exact pattern −q→p→−1→−q with positive integers p,q>1 occurs only at (A,D,p,q)=(4,29,5,7). Indeed the last two arrows imply D=p²+A and Aq=p²+A−1; the first gives q²−p²=A(p+1). Substituting q yields

    (p−1)(p+1−A)(p−1+A)=A³.

All factors are positive (q>p implies p+1>A), hence all are powers of two. In particular (p−1)+A is a power of two, although both summands are already positive powers of two; therefore p−1=A. The product becomes 4A², forcing A=4. Thus the common magnitudes with the minus two-cycle are forced in this normalized dyadic template, not merely found by a search over c.

By contrast the inherited quadratic period-six example at −71/48 returns the three conjugate pairs but exchanges the two sheets. The exact rational triangle has a positive pair return; the marked prime pentagon has a negative branch return. The latter doubles to length ten, not to the quadratic six-cycle. These are the same sign mechanism with different base lengths.

## 2. An aliquot reading of the *return carry*, not of the prime vertices

For a signed accelerated cycle of length r and total halving exponent K, the affine return has numerator 3^r p+C at the marked starting prime p. Hence C=(2^K−3^r)p. In a length-five prime cycle, every prime is at least 5, so (14/5)^5≤2^K≤(16/5)^5 forces K=8. Thus the single translation defect is

    2^8−3^5=13.

For any pentagon starting at p≠13, C=13p and s(C)=p+14 by the distinct-prime formula. If marked at 13 instead, C=169 has s(C)=14: this is the exceptional prime-square reading, not the semiprime rule. In particular, for the three pentagons with their *minimum* marked, the full strings are

| Minimum | Branch product | Carry | Aliquot orbit beginning at the carry |
|---|---:|---:|---|
| 5 | − | 65 | 65→19→1→0 |
| 7 | + | 91 | 91→21→11→1→0 |
| 11 | − | 143 | 143→25→6→6→… |

The other one-minus pentagon is the one marked at 11, not a second description of the first. Thus its sign alone does not determine the aliquot fate; the return carry keeps a label which the sign lost. The middle reading gives the known tournament gap 21, while the 25 reading reaches a perfect number. These outputs are not asserted to be ordinary Hamilton-path counts of the Collatz cycles. Aliquot on the prime vertices alone would just read 1 everywhere and miss all of this.

## 3. A unique closed square covering the four Monster-only primes

Use the published order supports of the [Baby Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/) and the [Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/). On distinct Baby Monster support primes p,q, label the pair by s(pq)=p+q+1, and retain only the four Monster-only prime labels 29,41,59,71. The complete edge list is

    11—17 : 29       5—23 : 29
    17—23 : 41
    11—47 : 59
    23—47 : 71.

This is a square with one extra edge, not a freely assembled choice of representations. The three edges uniquely labelled 41,59,71 make a path from 17 to 11; there is just one 29-edge that closes it. The unique square is therefore 11—17—23—47—11, and 11 cannot be removed while retaining the square. Its 29-side is the actual 11→17 plus step in the one-minus Collatz pentagon. In particular the two inherited quadratic numerators are opposite sides: s(11·17)=29 and s(23·47)=71. The exceptional denominator change from 16 to 48 still comes from the quadratic pair equations, not from the aliquot map.

There is a general conservation law behind the arithmetic of this square. For four distinct primes a,b,c,d along the source square, the pair-products satisfy (ab)(cd)=(bc)(da), and the opposite aliquot totals satisfy s(ab)+s(cd)=s(bc)+s(da). The opposite products of the *aliquot* labels need not agree: their difference is (a−c)(d−b). Here the opposite sums are both 100 and the product difference is −360. This recovers the previous complementary pairing {29,71}/{41,59} as an exact square relation. It can be put on the four contact positions of a [score-neutral square switch](../score_neutral_tetrahedral_closure_tapes_20261130/README.md), which swaps the two opposite matchings. That is a named encoding of this conservation law, not a claim that tournament outdegree encodes the Monster order.

**Group-theoretic negative control.** None of the five source semiprimes is a Monster element order. In the ATLAS rows, 17A's centralizer has order 2856, divisible by neither 11 nor 23; the two classes of order 47 have centralizer order 94, divisible by neither 11 nor 23; and the two classes of order 23 have centralizer order 552, not divisible by 5. Indeed an element of order pq would give commuting p- and q-powers. The square is a new grammar on **order supports**, not a commuting-class square. The prior 4A—11A—2A—13A—3C—4A pentagon uses actual class edges and has the separate 5A alternative when order 5 is allowed. Aliquot iteration can also stay on actual Monster element orders for a while: 22→14→10→8→7→1 is one exact chain (e.g. 22A,14A,10A,8C,7A,1A are present, without asserting class-level transport).

## 4. The valuation clock detects the opposite factor

For the bare quotient R=|M|/|B|, the six labels {4,2,5,3,7,13} in the prior divisibility-exponent clock give 4→2→5→3→7→4 and 13→2. For the 2A-centralizer index I=R/2, the cycle collapses to 4↔2. Deleting the solitary 11 from either integer does not change the clock, because it is coprime to all six bases. Including 11 as a seventh base gives the exit 11→1 in this clock.

This is sharply different from normalized aliquot growth. Put J=I/11=2^4 O with O odd and 11∤O. Compare multiplying the *same* J by 11 and by 2. By multiplicativity of σ and s(n)/n=σ(n)/n−1,

    s(11J)/(11J) − s(J)/J = (31/176) σ(O)/O,
    s(2J)/(2J)  − s(J)/J = (1/32) σ(O)/O.

Thus **11 is invisible to the six-label clock**, but its effect on the normalized aliquot sum is 62/11 times the effect of the extra central factor 2. The count Ω(J)=24 is a third statistic, distinct from both and from the extraspecial 24-dimensional module in the 2B-centralizer. The useful comparison is between which factors each observable can recover, not between interchangeable occurrences of 24.

Run node replay.js for the dyadic orbit, exact signed returns and aliquot chains, the full support square, and the quotient observers.
