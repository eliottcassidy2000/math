# Square-sum, square height, and the zero phases at a Collatz spill

Use the [53-step optimum](https://github.com/eliottcassidy2000/math/blob/52199e977256a04b91c4c0680ffeddd28100a443/research/littlewood-collatz-first-spill-exact-fresh-rival-lengths.md), [41/19² clock](https://github.com/eliottcassidy2000/math/blob/fc186761c9bdc7f67f63381d3aa234d507f719af/research/collatz-aliquot-pairs-lateral-port-and-aliquot-41-clock.md), [11/19/41 clock](https://github.com/eliottcassidy2000/math/blob/d3ea08a298de0b6bc09649ac3b70f79c8aca3884/research/collatz-twenty-receipt-aliquot-11-19-41-phase-ledger.md) and the older [square-sum ladder](https://github.com/eliottcassidy2000/math/blob/b7daf83bacc9c26d4d93d3a4820b1434e38d2a79/05-knowledge/reference/COLLATZ-SQUARE-SUM-LADDER-2026-09-22-SOURCE.md). This concerns the square sum of the shifted endpoints of *one* ascent. It is not the distance-three result between distinct seeds on [rotated rails](https://github.com/eliottcassidy2000/math/blob/cb77b8a0cfed7809221fb964e6ca799d63636121/research/collatz-rotated-9-over-8-rails-square-sum-three-bridge.md).

## A 53-step witness keeping the 19 seam

Write U=8^k, V=9^k, A=U+V. On the positive rail let x=Um−5, z=Vm−5, y=z/2 the first spill. The translated endpoints x+5 and z+5 form a square-sum edge iff m=D t² where A=D E² and D is squarefree. We use the simple sufficient chart m=A t² below. Odd t respects m≡1 mod 8. For k=10, on that chart the unique optimal reverse class m≡37885225 mod 8*3^14 is equivalent to a unit square-root equation modulo 3^14, soluble since A and the target are 1 mod 3. To keep the 19 seam, take t divisible by 19. The two odd root classes modulo 2*19*3^14 have least positive representatives 66802043 and 114950779. The first gives:

    m = 20351407333197325203690025
    x = 21852157230914271716131298974105595
    y = 35480484813894721487575263404650010
    r = 19162697998304537101548509265330175
    sqrt((x+5)+(z+5)) = 304652468985077675

Applying the published inverse word of length 53 to y gives r<x with odd incoming edge. Its optimality comes from that proof; membership, guard and height were replayed directly. This is a square-sum marked certificate rather than a square-height example. In fact they can never be the same: if m is a nonzero square and Am is square then A must be square. If A=w², factor (w−3^k)(w+3^k)=2^(3k). The factors are even with gcd exactly 2, since w is odd and not divisible by 3. The smaller factor must be 2, giving 3^k=2^(3k−2)−1. This fails at k=1 and modulo 8 for k>=2.

## Which square-sum marks can start the three clocks at zero?

Take the initial table address M0=4x+1=4Um−19. The square-height mark m square can never give M0=0 mod 41: both 4 and U are squares mod 41, but 19 is not. Nor can it give M0=0 mod 19²: that would force v19(m)=1.

For square-*sum*, Am square, there are three local tests (the sufficient chart m=A t² also realizes all these zero phases simultaneously when locally allowed):

* Mod 41: U is square and the target m=19/(4U) is a nonresidue. The five values of 1+(9/8)^k are 2,38,17,19,11, all nonzero, with only the first a residue. Thus k≠0 mod 5. In particular **neither** square mark can coexist with the mod-41 zero at the 53-step opening k=10.
* Mod 11: use the target m=19/(4U) again and square-test A m. For k=0,...,9 mod 10, the nonzero eligible residues are exactly 0,2,3,8,9. At k=5, A=0 mod 11 and v11(A) can vary, so the simple square-character table by itself is inconclusive there; it is already excluded by mod 41. Combining the two primes therefore gives k≡2,3,8,9 mod 10.
* Mod 19²: the target has v19(m)=1, so v19(A) must be odd. The order-18 gain first requires k=9j, j odd. Use (9^9+8^9)/19≡4 mod 19. If j is a unit mod 19 and A is divided once by 19, then A/19≡4j*8^(9(j−1)) mod 19. The square test on (A/19)(m/19) is precisely (−j | 19)=1; all allowed residues lift to m=A t² in that case. If j is divisible by 19 there may be other solutions on the squarefree chart, but none for k<189. No such higher-valuation case is needed for the first cutoff.

The least k with all three initial zeros and a square-sum edge is **189**. The only earlier k passing both k≡9 mod 18 and k≡2,3,8,9 mod 10 are 9,63,99,153; their corresponding j=1,7,11,17 are squares mod 19, so −j is not. At 189, j=21 and −j≡17 is a square mod 19. The local square roots for the simple chart combine by CRT with odd t. This proves existence of the ascent and simultaneous marks there, **not** existence of a smaller first-spill rival at k=189. It also explains why the seam at 19, the stronger zero at 19², and height comparisons should not be counted as the same test.

## At k=19 the square-sum mark recovers the original 94 steps

The [square-height audit](https://github.com/eliottcassidy2000/abstract-structures/blob/525ae5f04c9dfb3971bf4cd8dd517b69e7a6f29c/abstract-concepts/collatz-square-guard-first-spill-94-to-96.md) lists the four exact positive-tail classes at 94. It excludes all for square-height and first finds one at 96. In the square-sum chart m=A t² the answer reverses: A≡2 mod 3, so the three unit classes 2 mod 3 all admit the chart by Hensel lifting. The class 3 mod 9 has odd valuation and cannot pass. Odd t and t=0 mod 19 can be imposed independently. Strict inequality holds for a positive tail in each selected class.

For the first class, t=1658003803957, m=4109629062511671047007322991464966042495889, and the exact backwards word is

    OEEEEEOEEOOEOEEOEOOEEEOEEEOEOOEOOOOEEEEOEOOOOOEOEEOEOOEOOOOOEOOEOEOOOEOOOOOOOOOOOOOOOOOOOOOOOO

It sends y=2775749739046369507091935529700150611088001644172392056011058 to r=432318043769727917261072589992900233358128049616481188577279, smaller than x=592259965265872721266982507739589452531134589066046716510203. Its first inverse edge is odd. Forward replay verifies both paths land at y. Thus a square-*sum* marked first-spill rival with the seam takes exactly 94 at k=19, whereas the square-*height* optimum is 96. The test is on endpoint labels, not the intermediate 3–4–5 ladder.
