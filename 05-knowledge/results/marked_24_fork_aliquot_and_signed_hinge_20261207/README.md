# The signed square hinge and the two marked forks

## 1. The signs are forced by a particular return law

The [24 atlas square hinge](../twenty_four_breadth_first_atlas_20261207/SQUARE-HINGE.md) projects the signed addresses (−1,5,−7) to the squares (1,25,49). The first signed move is +6, the second −12, although both changes of squares are +24:
    
    (5−(−1))(5+(−1)) = 6·4,
    ((−7)−5)((−7)+5) = (−12)(−2).

This is unique up to scaling if the second displacement is minus twice the first. Indeed, write the three states as x,x+d,x−d. The condition that their squares, in that order, form an arithmetic progression is
    2(x+d)²=x²+(x−d)²,
or d(6x+d)=0. Thus the nonconstant signed triple is (x,−5x,7x), with primitive integer representative (−1,5,−7) up to overall sign. In Euclid's parameters t=m+n and δ=m−n, the arithmetic hypotenuse reading (t²+δ²)/2 divides these increments by two. Squaring also conceals which Euclid parameter is which when the sign of δ is reversed.

The [−1 repair algebra and Wilson dictionary](../repair_algebra_minus_one_and_wilson_dictionary_20261014.md) gives a meaningful control: in the odd-only signed 3x+1 map, −1 is fixed, 5 goes to +1, and −7 and −5 are paired in a 2-cycle. In particular 5 and −5 have the same square and different dynamics. The itinerary of (−1,5,−7) above is **not** a Collatz orbit; its exact rule is d ↦ −2d for this two-step return, and the doubled lengths 6,12 are not a proof about Collatz.

## 2. Two different aliquot diagrams, both near 21

The [marked inverse chart](../aliquot20_degree_definability_20261207/README.md) has arrows 20→22←38 and inverse fibre sizes 2 and 1 at 20 and 38. Marking 22 and looking back twice names 20 without using its integer label. The previously studied [arithmetic reflection chart](../aliquot_reflection_six_golden_rails_20261206/README.md) instead puts the center at 20, with reflected values 18 and 22. The destinations now disagree: 18→21 while 22→14. Also 21=σ(20)/2 and 21=2+4+5+10, the sum of the four interior divisors of 20. Hence 21 is a genuine arithmetic output and half the full divisor total, not a forbidden aliquot label. The pairing is numerical and marked; unmarked aliquot arrows alone do not give the reflection about 20.

A commuting square directly comparable to the tournament square lives in the **divisor graph**, not in the graph of s arrows. Put n=2^a p with a≥1 and p an odd prime. Multiply the base 2^(a−1) by 2 and by p in either order. For any reading f let Δf=f(top)−f(left)−f(right)+f(base). Multiplicativity of σ on coprime arguments gives
    Δσ=2^a p=n,
    Δid=2^(a−1)(p−1),
    Δs=2^(a−1)(p+1).
For n=20 the square is (2,4,10,20) with aliquot readings (1,3,8,22). Its mixed difference is +12. The decomposition n=8+12 splits the mixed σ reading between size and aliquot sum. This positive mixed difference contrasts with the negative one on the 421 tournament square. No affine order-preserving identification of those readings at all four corresponding corners can preserve both.

## 3. An actual neutral tournament square

A fixed 8-vertex board with row masks (230,248,114,21,65,88,136,60) and disjoint flips a={0,7}, b={2,5} gives the four H readings (421,433,449,445), listed as base, a, b, ab. Its mixed difference is −16.

Here is a new, neutral comparison two edge reversals from that base. Reverse {0,2} and {4,5}; the new row masks are (226,248,115,21,97,72,136,60). Now use a={1,7}, b={4,5}. The four readings are
    (389,401,401,413).
Both orders make +12 twice. This is not because no paths use both edges. To see precisely what cancels, temporarily allow either direction at the two marked pairs. Let N_ab count Hamiltonian orders using both marked pairs, where each subscript is + for the base orientation and − for the reverse. Paths using at most one pair cancel in the mixed reading, since they are insensitive to at least one of the flips. What remains is
    ΔH=N_++ − N_−+ − N_+− + N_−−.
The four both-use counts, in ++,−+,+−,−− order, are (8,18,22,16) on the original square and (24,27,31,34) on the new one. The new square has more both-use paths (116 versus 64), yet no mixed difference. The right invariant for a repeatable repair is signed balance, not disjoint path traffic. Conversely no finite square here puts its base at an arbitrary requested height. In particular the balanced square is not the Pythagorean hypotenuse progression at t=29.

### Direct replay

For each board enumerate the permutations of 0 through 7. Reject a permutation if any consecutive pair other than the two marked pairs disagrees with the board. On each marked pair record 0 if absent, 1 if used in the base orientation, 2 for reverse. The resulting nine counts, indexed by a+3b for statuses a,b, are respectively:
    (281,50,52,82,8,18,96,22,16)
    (227,57,66,81,24,27,86,31,34)
To read a corner, sum the four entries for which each status is either 0 or matches that corner's orientation. This gives the four counts and computes the mixed term independently of an assumed floor or modular formula.

## What tournaments encode

Precisely: any finite binary relation can be encoded in a two-block marked tournament of size twice the underlying set. Put one copy of the set on each side; orient the cross-pair from row i to column j exactly when the relation holds. Fill the two sides in any fixed transitive order. With the row/column address match retained, the relation is decoded from one arc; without the match, it is only decoded up to independent row and column permutations. The class of all tournaments is therefore a host for relational data, not a claim that a bare Hamiltonian count knows every operation of every field. The shared phenomenon here is the loss of information under a reading: squaring loses signs, a first-level aliquot chart loses incoming distinctions, and the sum of tournament moves loses interaction. For Chan–Pak the literal air gap remains: select a physical base at the prescribed height, with the balance surviving the next edit. Neither the divisor identity nor the signed addresses prove anything new about the nonattainment of 21.
