# Beal’s four octal counts are a two-bit signed Collatz depth read

Let p be an odd prime and let C be the [joint two-cover report curve](https://github.com/eliottcassidy2000/math/blob/24362bdf8dc5bafd61294cb1943236de2b76e0a5/research/beal-joint-cover-node-frobenius-and-octal-point-count.md). Its excess over p+1 equals −χ_p(−1)(2+χ_p(2)). There is an exact reading by the [signed multiplication-table rails](https://github.com/eliottcassidy2000/math/blob/2c3e5c37b5812adf18001bb3223dc24ccd6940a6/research/heraclitus_fermat_offset_bott_wedge_two_sided_collatz_rail_20261215.md), without identifying either dynamical system with the curve.

For an odd integer Q, select the unique sign ε∈{+1,−1} for which 4 divides 3Q+ε, and set e=v₂(3Q+ε). The sign is the first bit, and distinguishing e=2 from e≥3 is the second bit. At Q=p,
`χ_p(−1)=ε,qquad χ_p(2)=2·1[e=2]−1`
by the elementary mod-4 and mod-8 symbol formulas. So
`#C(F_p) − (p+1)=−ε(1+2·1[e=2]).`
The explicit dictionary is:

| p mod 8 | selected rail | depth | geometry | count |
|---|---|---|---|---|
| 1 | plus | exactly 2 | three split nodes | p−2 |
| 3 | minus | at least 3 | one nonsplit node | p+2 |
| 5 | plus | at least 3 | one split node | p |
| 7 | minus | exactly 2 | three nonsplit nodes | p+4 |

Thus the selected sign decides whether gluing adds or removes reports; the single extra halving decides how many nodes are rational. This is equally true over F_(p^f) by replacing Q by p^f: both quadratic signs are raised to f and determined by Q mod 8. It must not be confused with counting over Z/p^k, where [zero divisors create new false reports](https://github.com/eliottcassidy2000/math/blob/0b327824758ca3e8d58df6ef46a45b891a9ff901/research/beal-node-prime-power-undefined-join-and-lift-count.md).

**The named table port.** Exactly at depth two, write Q=8h+ε. Then the signed two-halving entry is (3Q+ε)/4=6h+ε. This is the existing 1/8-wedge chart, and those are exactly the two extrema of the nodal correction, −3 and +3. The two remaining residue bands are the marked failed depth-two tests: the same selected two-halving step ends in an even integer and a third halving is available.

**Minimality and separation.** The four different scalar outputs require at least four states from any exact observer, so both bits are necessary and together suffice. A fixed finite bank of odd moduli alone cannot recover them. Indeed CRT fills each of the four mod-8 classes inside any fixed unit class of the combined odd modulus; if one insists that Q be prime, Dirichlet's theorem gives infinitely many primes in each of the four combined reduced classes. This is an arithmetic separation of observers, not a limit on what a multiplication table can encode if its full integer modulus is supplied. Nor does it certify descent: it reads only the initial signed port and the presence of one additional halving.
