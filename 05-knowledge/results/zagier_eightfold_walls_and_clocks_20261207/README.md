# Zagier's eight: quotient, wall, phase, and period

Sources: [Zagier's original proof](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.2307/2323918/fulltext.pdf), the [prior tournament odd-turn model](../zagier_odd_turn_tournament_and_cork_boundary_20261206/README.md), [the one-eighth multiplication wedge](../eighth_wedge_xor_octonion_schoenfeld_20261206/README.md), and [the eight/15–16–17 archive](../eight_fifteen_sixteen_seventeen_historical_atlas_20261204/README.md). Below D4 means the eight-element symmetry group of a square.

## 1. Where eight enters the one-sentence proof

For a positive N≡1 mod 4 consider S_N={(x,y,z)>0:x²+4yz=N}; x is odd. In [Zagier's proof](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.2307/2323918/fulltext.pdf), the three-branch windmill reassembly f and the arm swap g(x,y,z)=(x,z,y) are involutions on the nonsquare fibre. The parity equality is a C2 mechanism, **not** an order-eight action on the triples. For prime N there is one f-fixed point, which forces a g-fixed point.

The eight is one layer downstream. A g-fixed point specifies (x,2y), with the positive odd and even legs distinguished. Every nonaxial integer point of u²+v²=N has exactly one representative of that kind, and its orbit under signs and coordinate exchange has size eight. Axes, present only when N is a square, have four points in one orbit. That is literally the Gaussian wedge, not just a numerical echo of the square board. In complex coordinates the group is unit multiplication together with conjugation; conjugating a quarter-turn inverts it, so the group is C4⋊C2, not C2³.

### Exact square-wall correction

At a square N=s² the sole extra branch boundary is x=y−z; x=2y cannot hold for odd x. Declare the boundary fixed by f. The three open branch formulas still form an involution away from it, as can be checked by substitution: lower and upper exchange, and the open middle maps to itself. On the ordinary fixed set x=y, the identity N=x(x+4z) gives exactly floor(τ(N)/2) fixed points: each strict factor pair a<b of N has a≡b mod4, and sets x=y=a,z=(b−a)/4. For N=s², the extra wall x=y−z has y+z=s and contributes (s−1)/2 fixed triples. It is disjoint from x=y (which would require z=0).

Let r₂(N) count all signed ordered representations. The two involutions now give

    r₂(N) ≡ 4 τ(N)+4 [N=s²](s−1) (mod 16),     N≡1 (mod 4),

with the second term omitted for nonsquares. Indeed g-fixed points count the free eight-point orbits, and r₂(N)=8·#Fix(g)+4[N is a square]. At N=9 the branch-wall contribution is essential: the raw divisor term would give 12 rather than 4 mod 16. This is a refinement to a congruence on **all** positive N≡1 mod 4, not a full formula for r₂. For nonsquares the normalized orbit count is odd exactly when τ(N)≡2 mod4, i.e. one prime exponent is 1 mod4 and all others are even. In the archive's p / p³ / p²qr language, an isolated eligible prime factor contributes odd parity; p³ and p²qr are different parity sectors even when representable. An even N can first be stripped of 2's without changing r₂ by the Gaussian multiply-by-(1+i) map; odd N≡3 mod4 has r₂=0.

### The Berggren side: the norm square turns the mod-8 bit into a leg

Square x+2iy. The norm point of an odd prime p becomes the primitive right triangle (|x²−4y²|,4xy,p); the two coprime original coordinates have opposite parity. If p≡1 mod8 then y is even and 8 divides the even leg of the triangle. If p≡5 mod8 then y is odd and that leg has exactly two factors of 2. This relates (3,4,5), (5,12,13), and (8,15,17) by an actual map, which also connects the archive's [power-of-two legs and square-sum birth edges](../eight_fifteen_sixteen_seventeen_historical_atlas_20261204/README.md). The numerator 8 here means a valuation threshold after squaring, not the size of any Zagier product orbit.

## 2. Finite-field and two-adic wedges: count the walls before dividing

For an odd prime q and t≠0 in F_q, put R(t)=#{u:u²=t} and ε=χ_q(−1). The number of D4-orbits on u²+v²=t is

    (q−ε+2R(t)+2R(t/2))/8.

Indeed the norm fibre has q−ε points. To see it, write #=q+Σ_u χ(t−u²); after extracting χ(−1), the sum Σχ(u²−t)=−1 follows from the q−1 factorizations (u−w)(u+w)=t. Axis and diagonal walls are disjoint since t≠0, and contribute 2R(t) and 2R(t/2) points. Those have orbit size 4; all others have size 8. Thus the same weight method used in the archived [odd modular multiplication table](../eighth_wedge_xor_octonion_schoenfeld_20261206/README.md) works for norms, but the wall equations change. By the supplementary law for 2, if q≡±1 mod8 the two wall types are simultaneously present or absent; if q≡±3 mod8 exactly one wall type is present. For q=3 the two norm fibres are precisely the four axis points and the four diagonals.

Over Z/(2^k), k≥3, let N be odd. There are no norm solutions unless N≡1 mod4. If N≡1 mod4, there are exactly 2^(k+1) labelled solutions, but the quotient distinguishes the two cases:

    #D4-orbits = 2^(k−2)+2 if N≡1 mod8;
                 2^(k−2)   if N≡5 mod8.

Take the even coordinate b. It must be b≡0 mod4 in the first case or b≡2 mod4 in the second, leaving 2^(k−2) choices. For each, N−b²≡1 mod8 has four odd roots modulo 2^k. The standard four-root fact follows at k=3 and inductively: adding 2^(k−1) to an odd root toggles the next output bit, while adding 2^k does not, so half the roots survive and each surviving root has two lifts. Count both orders of the coordinate parities. No coordinate interchange fixes a point of opposite parities. A sign flip fixes only the even values 0 and 2^(k−1), both valid when N≡1 mod8; this gives 16 wall points (four orbits of size four). The rest have size eight.

There are two distinct kinds of boundary lift. In precision k→k+1, the odd coordinate shift by 2^(k−1) pairs the points within each fibre with opposite next output bits. Each surviving point has four lifts as a pair of coordinates. The wall b=0 downstairs produces two possible even coordinates upstairs, both fixed by sign. The wall b=2^(k−1) instead produces two lifts exchanged by sign, and neither remains on the new wall. This is a concrete instance of the [projective odometer warning](../twin_sandwich_27_projective_odometer_20261206/README.md): cardinalities of fibres do not say what a return does to their children.

## 3. One eight-state set, three genuinely different experiments

On F₃²−{0} keep the marked vectors. The Fibonacci step Q=[[1,1],[1,0]] has Q⁴=−I and a single eight-cycle (iterate on (1,0), or use the resulting primitive eigenvalue). This is [the period-8 Pisano clock](../pisano_all_bases_least_return_20261207/README.md), a regular C8 action. Its steps need not preserve u²+v².

The matrices I₀=[[0,1],[−1,0]] and J₀=[[1,1],[1,−1]] over F₃ satisfy I₀²=J₀²=−I and I₀J₀=−J₀I₀. They generate Q8 and act regularly on those same eight marked vectors: the involution −I fixes no nonzero vector, and an element of order four cannot fix a vector because its square is −I. This time the eight comes from quaternionic composition, not a cyclic return.

By contrast **no** D4 or C2³ action by linear maps on this vector space can be regular: a nonidentity involution has a nonzero fixed vector unless it is −I, whereas both groups have several involutions. The literal signed-permutation D4 has the two norm orbits 4+4 from Section 2. Thus the same eight vectors support a regular cyclic clock and a regular quaternion clock, but not a regular linear square-symmetry clock. This is an explicit obstruction to treating all eightfold symmetries alike.

## 4. Eight addresses, an octad, and Bott: where it does and doesn't transport

There *is* a different eight-set where D4 acts regularly: its own sector addresses r^i s^e (quarter turn r, reflection s, i mod4,e mod2). Encode i by bits (u,v) with i=u+2v. On the F₂³ addresses (u,v,e), left multiplication acts as

    r: (u,v,e) → (u+1,v+u,e)
    s: (u,v,e) → (u,v+u,e+1).

These are affine binary maps; the second coordinate records the carry. Both have the same nontrivial linear part, so replacing the action by bare XOR translations would erase order four. This links the eight Gaussian sector labels to the [8×8 XOR board and octonion support masks](../eighth_wedge_xor_octonion_schoenfeld_20261206/README.md) at the level of addresses, not signed multiplication. A nonidentity left translation moves the identity address and hence cannot be an octonion-algebra automorphism. The octonion signs are precisely what one must add to get the anticommuting multiplication operators.

The regular permutations above are all even: an element of order 2 swaps four pairs, while order 4 gives two four-cycles. They supply a concrete subgroup of A8 on the address set, hence a sector permutation action on a marked octad in the [archive's A8 octad quotient and its E8 section](../golay_quintic_octad_moore_leakage_20261201/README.md). Coordinate permutations preserve the two root types there (112 two-coordinate roots and 128 half-coordinate roots); this does not identify roots with windmills or choose lifts of octad permutations in M24. The [eight-dimensional binary/PPVW counterexample](../binary_39_alternating_63_golden_triples_20261206/README.md) is an adjacent warning: a support count does not determine a bilinear pairing. Nor is this [Bott's period eight](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/abs.pdf), which is a real Clifford stabilization with a matrix-algebra factor, not a cycle of eight sites. Compare also [Baez on octonionic signs and triality](https://arxiv.org/abs/math/0105155).

**Unifying principle with a checkable limit:** separate the parity mechanism, the symmetry group, the fixed walls, and the return transport. Zagier transfers parity between two marked involutions; the Gaussian wedge restores eight signs/orders away from stabilizers; modular lifting reveals which walls persist; the eight-state clocks distinguish group laws on an identical support. The same discipline explains why the archived metagraph has separate flip and mirror operations, and why determinant counts or quotient sizes are insufficient for exact tournament-height selection. None of these maps carries Bott classes, prime distribution, or an absolute Chan–Pak selector across by itself.

## Replay

Run node check.js. It checks the extended Zagier involution and congruence on 7,500 values of N, the odd-prime and dyadic norm quotient formulae, and the two regular actions on F₃²−{0}. The proofs above are not extrapolations from the checks.
