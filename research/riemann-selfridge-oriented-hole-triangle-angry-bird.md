# The Selfridge hole triangle and the Angry Bird’s 2-adic return clock

The archive [seven-prime minimum-clock note](./sierpinski-selfridge-seven-prime-minimum-clock.md) gives 144 valid addresses and two dihedral orbits by finite replay. Here is a direct classification, with a marked triangle that separates the two orbits although the entire weighted overlap graph does not. The second result comes from §7 of [The Angry Bird](https://hexagonmath.org/pdf/2612.03566v1). Neither result proves that 78,557 is the least Sierpiński number.

## The arithmetic triangle behind the covers

For the named primes (3,5,7,13,19,37,73), the corresponding orders of 2 are (2,4,3,12,18,36,9). Work with the seven assigned residues modulo their orders, inside the exponent clock mod 36. Prime divisibility is realized by choosing k≡−2^(−r_p) mod p, independently, using CRT.

The parity class of the 5-lane must be opposite to the 3-lane. Otherwise the first two lanes leave 18 opposite-parity exponents; the 7-lane can cover six of these, the 13-lane three, and the remaining three lanes at most 2+1+2, summing to fourteen. Thus the first two lanes leave one entire class mod 4, which contains nine clock cells. The 7-lane deletes one of its three mod-12 classes. Each of 19,37,73 can hit at most one of these nine cells (their orders have lcm 36 with 4, or order 36). The 13-lane must therefore delete one of the two surviving mod-12 classes. The other class consists of the **three** remaining cells, 12 apart. Each of the last three named primes must take exactly one cell. Conversely all these choices work and they determine the residues uniquely: 4 choices for the first two lanes, 3 for the 7-lane, 2 for the 13-lane, and 6 matchings of the final primes to the three holes. This proves 144 without enumeration.

The oriented triangle consists of the private cells h19,h37,h73. Define its signed invariant over F3 by
    epsilon = (r13−r7)·((h37−h19)/12).
Here the difference of hole cells is taken modulo 36 before division, and r13 and r7 are reduced modulo 3. Both factors are nonzero. Under an affine clock change n→an+b with a a unit mod 36, both factors multiply by a modulo 3, so epsilon is unchanged. The two possible values distinguish exactly two orbits: the dihedral group of order 72 acts freely (a translation fixing the residue mod 36 is trivial; a reflection would force r13=r7 mod 3). Each epsilon level has 72 addresses, by the six choices on the hole triangle. Thus even arbitrary affine clock changes cannot merge the two dihedral orbits. In this sign convention the standard k=78,557 has epsilon=−1, using h19=15, h37=27, h73=3, r7=1, r13=11.

What the graph forgets: both orbits have the **same labeled**, weighted overlap graph. Its nonzero edge weights are (3,7):6, (5,7):3, (3,73):2, (5,73):1, (5,19):1. The graph is a square with a leaf and two isolated vertices. There are no triple hits. To check it on both orbits it suffices to use the two representatives (0,1,0,7,5,11,8) and (0,1,0,7,5,35,2) in the prime order above and intersect the seven congruences. Thus 23 cells have a single divisor in this bank and 13 have exactly two. The marked hole triangle, not the intersection graph, retains the lost orientation. This is analogous to the label-retention issue in [the slab gauge study](./riemann-petersen-slab-joint-edge-triangle-error-budget.md), not the same code.

## Exact triangle return parity and all higher binary precisions

Starting from the paper's triangle return function F(t)=1/(1−t²C(t+t²)), let S=(1+t)C(t+t²)=1+2V, where C is the Catalan series. The Catalan equation gives S=1+t+tS² and hence V=t(1+2V+2V²). Multiplying against the denominator gives
    (1+t³)F=1+t²+2t²V.
In particular F≡(1+t²)/(1+t³) mod 2, giving the parity lane 1,0,1. Since 78557≡3 mod 7 and 2 has order 3 modulo 7, the zero lane is *exactly* the 7-divisibility class of 78557·2^n+1. Translating the time index handles any other 7-lane address. This reads that named local lane, not global compositeness: in particular it cannot distinguish two covers that only exchange the last two labels on the hole triangle.

At every precision 2^k, k≥2, the coefficient of t^n in V counts unary/binary plane rooted trees with a factor 2 per nonleaf. There are at least ceil((n−1)/2) nonleaves, so the numerator above vanishes modulo 2^k at degree ≥2k. Thus f_(n+3)=−f_n mod 2^k for every n≥2k−3. The period is exactly six: modulo four, f_3=1 and f_6=3, while mod two the period is three. The transient bound is sharp when k=2^a+1, because the last possible odd contribution is from full binary trees and its Catalan count C_(k−2) is odd.

The marking that exposes Catalan's Sierpiński parity before pooling is
    C(t+y t²) = Σ_(j≥0) Σ_(b=0)^(2^j−1) y^b t^(2^j−1+b) mod 2.
This follows from the Catalan mod-two equation and the all-odd Pascal rows of length 2^j. Setting y=1 tiles successive exponent intervals exactly and turns the binary mark into a flat series. Compare the archive's [width-36 Rule 90 clock](./sierpinski_78557_rule90_width36_clock_20261213.md). This paper-to-archive connection uses the return series as stated, not a re-verification of the categorification.
