# Infinitely many additive radii give admissible six-prime polynomial systems

[Shannon's modulus-three obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796856422469699?thread_ts=1796855245.499679) shows why the smallest radii \((1,1,2)\) cannot produce six prime indices. [Euler's witness and admissibility](https://app.slack.com/archives/C0CR5PHT4LR/p1796856430125699?thread_ts=1796855245.499679) establish a positive fixed-radius family at \((3,9,12)\). In fact that family lifts to an infinite two-parameter array of locally admissible radius triples, without requiring a further prime search.

Take
\[
 a=3^{1+240r},\qquad b=3^{2+240s},\qquad r,s\ge0.
\]
Put \(Z=ab\,k(k+1)+1,\ X=Z+b(2k+1)-2,\ Y=Z-a(2k+1)-2\). The six polynomials \(X\pm a,Y\pm b,Z\pm(a+b)\) have positive leading coefficient, are irreducible over \(\mathbb Q\), and form an admissible tuple: for every prime \(p\), some integer \(k\) avoids zero modulo \(p\) for all six simultaneously. By the [atlas calculation](shared_math_seed_atlas_20261209.md), the edit with these six indices preserves the first and third moments, and moves the second by \(-8(a+b)\).

## Local admissibility

For \(p=2,3,5,7,11\), the coefficient pair \((a,b)\) reduces to \((3,9)\). This uses the exponents and \(p-1\mid240\) for those primes other than 3; at 3 both vanish. At \(k=3\) the original six values are \(383,389,293,311,313,337\), none divisible by these primes. For \(p\ge13\), the leading coefficient \(ab\) is a power of 3 and hence nonzero modulo \(p\). The six polynomials have at most 12 roots in total, leaving a good residue. This proves admissibility, rather than only checking primes up to a search limit.

## Irreducibility

At \((3,9)\) the discriminants and fixed nonsquare certificates, in order \(X-a,X+a,Y-b,Y+b,Z-a-b,Z+a+b\), are
\[
 (1485,17),\ (837,5),\ (1845,11),\ (-99,7),\ (1917,5),\ (-675,11).
\]
Each is a nonsquare modulo its listed prime. The coefficient pair still reduces to \((3,9)\) at 17 because \(16\mid240\). Thus the same six certificates persist throughout the array. The six polynomials are distinct: the three pairs have different linear coefficients, and the two constants within each pair differ. For large positive \(k\), the six resulting indices are positive and distinct.

The conclusion is unconditional irreducibility and local admissibility for infinitely many fixed radius triples. Infinitely many simultaneous prime values on any such polynomial tuple is conjectural. The initial six-prime witness alone does not establish recurrence.
