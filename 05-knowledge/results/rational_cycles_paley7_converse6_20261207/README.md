# A rational quadratic orbit generates the arcs of a seven-vertex tournament

## The mod-29 Paley dictionary

The [prior quadratic chart](https://github.com/eliottcassidy2000/math/commit/917c974679e21269b8fc6bb6332e7ba527955584) warned that matching class sizes does not identify fibres. Here there is an actual multiplicative dictionary. Let f(x)=x²−29/16. Direct substitution gives the rational cycle
    −7/4 → 5/4 → −1/4 → −7/4.
For arithmetic context see [Eliahou and Fares](https://arxiv.org/abs/1903.08865) and [Arithmetic properties of 3-cycles](https://scholarworks.indianapolis.iu.edu/bitstreams/8596b2fe-c223-40a4-96ba-a430fd10e44a/download). Reduction modulo 29 eliminates the constant. The cycle becomes
    20 → 23 → 7 → 20.
Here 7²=20, 7⁴=23 and 7⁷=1 in F29, and 7≠1. Thus g=7 has order seven. In the subgroup μ7 of F29*, put an arc u→v iff v/u is one of the three reduced cycle values {7,20,23}. The map r↦7^r from F7 onto μ7 is a bijection; the arc condition is exactly s−r∈{1,2,4}. Inverses give the complementary offsets {3,5,6}, so every pair gets precisely one direction. This is Paley7. The rational orbit supplies the out-neighbor set at 1, whose multiplicative translates supply all 21 arcs. Squaring corresponds to r↦2r, is an automorphism of this tournament, and cycles each of the two three-element offset sets. Conversely, on this marked cyclic chart the three selected offsets reconstruct the orbit mod 29, and the given reduction bijection lifts it back to the rational orbit. This does not recover f from an arbitrary unmarked tournament.

Modulo 7, the same rational orbit instead becomes 0→3→5→0 under x²+3. That reduction is a phase correspondence but is not the multiplicative construction: its orbit contains zero. This distinguishes how 7 appears as a graph order from how it appears as a reduction prime.

## A six-step rational lift and a 63-step modulus distinction

On P¹(Q) the order-six Möbius map G(z)=−3/(z+3) gives the exact orbit
    ∞ → 0 → −1 → −3/2 → −2 → −3 → ∞.
Its half-turn is G³(z)=(-3z−6)/(2z+3), and h(z)=z+G³(z)=(2z²−6)/(2z+3) is invariant under the half-turn. The h-values round the orbit are ∞,−2,−4,∞,−2,−4. The map L(y)=−7/4−6/y takes these three values to −7/4,5/4,−1/4, respectively. Hence L∘h is an explicit two-to-one semiconjugacy **on these finite orbits** from the Möbius six-cycle to the quadratic three-cycle. The equality f∘L∘h=L∘h∘G does not hold as a rational-function identity: the degrees would be 4 and 2.

Map the j-th phase of G to 2^j modulo 63. The orbit (1,2,4,8,16,32) has length six. Reducing modulo 7 gives the three-cycle (1,2,4) twice with exactly the same phase quotient j↦j mod 3 as L∘h. Doubling modulo 9, by contrast, retains all six phases (1,2,4,8,7,5). Thus 63=7·9 splits the quotient clock and the full clock. It is a modulus here, not a tournament path count. The arithmetic cover generalizes via (2^{2m}−1)→(2^m−1) for every m≥2, because the powers of two before the respective returns are distinct. This only preserves a clock, not a uniform Hamiltonian-count formula.

## Exact classification of a cyclic clock acting on arrows

Let a permutation τ be a single n-cycle on n≥2 tournament vertices.

* A tournament invariant under τ exists iff n is odd. When n is even, τ^(n/2) swaps an antipodal pair, impossible for an automorphism. When n is odd, choose either sign from each pair of opposite differences modulo n and translate it everywhere.
* A tournament with τ an anti-automorphism (one time step reverses every arrow) exists iff n≡2 mod 4. Odd n is impossible because an odd full return would reverse every arrow. For even n the half-turn swaps the antipodal pair, so n/2 must be odd. For sufficiency index positions modulo n and set A(i,i+d)=(-1)^i c_d, with signs c_{n−d}=−(-1)^d c_d. This guarantees skew symmetry; the only self-opposite d=n/2 is consistent exactly when n/2 is odd.

Consequently 6 admits the reversing lift, whereas 4 and 16 admit neither a preserving nor a reversing full cycle on the bare vertex set. A Möbius parameter or a cover with separate sheets is additional data. For n=6, choose c1,c2,c3 independently and put c4=−c2,c5=c1. On the Möbius orbit or the mod-63 orbit these are bijectively the eight labelled readings compatible with one-step reversal. The half-turn is converse, and the restriction to even time slots is the directed triangle. In contrast to the Paley case the quotient records time phase, not an orientation obtained by merging opposite vertices.

Translation by one negates the triple of signs and index reflection negates c2 only. Up to these time-coordinate relabelings the possibilities reduce to two, determined by c1c3. For the all-plus representative H=9: its even time slots dominate its odd ones, with a triangle on each side. For c1=−1,c2=c3=1 the row masks (12,37,48,22,3,25) give H=45. These are the only two underlying tournament isomorphism classes that admit a cyclic reversing step of order six, since H distinguishes the two and every sign triple has been covered. If the direction of the clock is marked, reflection is no longer allowed: only translations commute with the fixed shift, giving four marked classes rather than two. For a direct replay use:

~~~python
from itertools import permutations
for rows, target in [([46,32,58,2,43,8],9), ([12,37,48,22,3,25],45)]:
    assert sum(all(rows[u] >> v & 1 for u,v in zip(p,p[1:]))
               for p in permutations(range(6))) == target
~~~

The same rational cycle can therefore carry different Hamiltonian readings even when its clock and sheet reversal are fixed. Neither this restricted spectrum nor the occurrence of 21 arcs in Paley7 is an explanation of the Chan–Pak holes. To use the lift for that problem one must add control over the readings, not simply an exact correspondence of time labels.
