# The Pell nodes of the Beal two-cover read: quadratic recognition does not guarantee a cubic lift

**Status:** exact at each prime p>3; density by Chebotarev. This is about a finite set of special read values of the public covers, not the spectral height estimate.

**Source-first bridge.** The [joined-cover calculation](https://github.com/eliottcassidy2000/math/blob/6562723d9b717a22df00dc4ef43da073f2a550ce/research/beal-order-three-number-ledger-and-two-cover-mirror.md) produces an ordinary isolated node at (d,x)=(1,1) and two more at (3±2√2,−1). Its normalization reads the square root of −d; reading the actual original marked U requires one more cube root. The [archived Pell-square clock](https://github.com/eliottcassidy2000/math/blob/6843b70f/research/collatz-pell-square-exact-clock-all-prime-powers.md) also sees reciprocal Pell units. We compare residue powers of the same kind of unit, not equality of orbits or bounds for Collatz.

## All three levels of the read

The joined equation is (1+d)^4(x−1)^2+64d(1−d)^2x=0. Its function field has square-root parameter √(−d), since the discriminant square class over Q(d) is −d. At each of the three nodes the roots of that quadratic give the two normalization points (one takes the limit in the normalized coordinate, not the zero discriminant at the node).

For an odd prime p, all three nodes are distinct over the algebraic closure. The two Pell reports are already defined over F_p iff 2 is a square; for either such report d=(1±√2)^2 is a nonzero square. For p>3 both normalized points are rational iff −1 is also a square. Equivalently p≡1 or 17 mod 24 if only these two splitting conditions are asked. The rational node (1,1) needs just −1 square: when this holds the original coordinate has the two points U=0 and U=∞, so this particular report has no further cube-root test.

When i is in the field the paper’s original coordinates are valid there: r=U³, d=((r−1)/(r+1))², x=((r−i)/(r+i))⁴. Write a=1+√2, with a^−1=√2−1. At d=a² the values of r are −a,−a^−1; at d=a^−2 they are a,a^−1. Therefore both reports admit a marked U over F_p iff a is a cube, and the number of U per report is twice the number of cube roots of a. Changing the sign of √2 gives 1−√2=−a^−1, so the test is independent of that choice. This also classifies Q_p-rational lifts for p>3 by Hensel because all radicals being tested are units with separable reductions.

- At p≡17 mod 24, cubing is a bijection and there are two U per report.
- At p≡1 mod 24, there are six U per report if a^((p−1)/3)=1 and zero otherwise.
- At other p>3 there is no F_p-rational original lift of either Pell report: at least the report or its normalization is unavailable.

The hostile good prime is **73**: √2=32, hence a=33 and 33^24=8 mod 73. The two reports have both branches over F_73; neither has any original U. At 17 there are two U per report. At 241, √2=22 and 23^80=1, so there are six.

## Exact density

Take K=Q(ζ_24)=Q(i,√2,ζ_3) and L=K(a^(1/3)). The unit a is not a cube in K: the prime 73 splits completely in K, and at a prime with √2 reducing to 32 the cube test above fails. A putative cube root would be integral there, so it would reduce to a cube root. Thus [L:K]=3. The field L is Galois over Q: every rational automorphism conjugates a to a or −a^−1, and cube roots of both units and all their ζ_3 multiples lie in L. The identity of its order-24 Galois group is exactly complete splitting, hence primes p≡1 mod 24 passing the cube test have density 1/24. The p≡17 mod 24 primes contribute 1/8. Thus the Pell reports are defined over a density 1/2 of primes, split on the normalization over density 1/4, and lift to the original mark over density 1/6. In particular a third of the primes giving *both* normalized branches still lose the entire original fiber (relative density (1/4−1/6)/(1/4)).

## Finite replay

Among the 548 primes 5≤p<4000 there are 268 with √2, of which 129 also have i. Among the 129, the two Pell reports have 0, 2, 6 original lifts each at 42, 68, 19 primes respectively. For each of the 129 primes, scanning u∈F_p and testing (u³−1)²=d(u³+1)² agrees with the cube test for both d=3±2√2. The equation cannot introduce u³=−1 at odd p, and the explicit r root calculation ensures x=−1 for every accepted u.

**Loss ledger:** a joint output point need not name a branch; a branch need not name a point of the cubic source. Restore the branch by a square root of −d, then restore the source by a cube root of the selected r. Prime 73 separates the stages even when all the quadratic data are available. It also appears in §7.6 of the [Beal preprint](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf) as a pinned valuation of the family with 919³−271³=9·438³; this is an independent use, not a source of the cube obstruction.
