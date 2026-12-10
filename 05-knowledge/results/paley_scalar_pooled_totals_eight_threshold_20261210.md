# Eight weights are necessary to hide an antipodal total

**PROVED.** For every Q=2^J with J>=2, the full coupled law of
(W,U) modulo Q determines the pooled weight multiset modulo Q/2
whenever there are at most seven weights. The statement is sharp
for every such Q: the [saturated-coset collision](paley_scalar_saturated_coset_decoder_20261210.md)
has eight weights and different pooled totals. This is different
from recovering individual multiplicities, which can already fail
with six weights (or five at Q=4).

As usual W=sum w_i S_i, U=sum S_i, with independent S_i=X²+YZ
using independent Haar inputs. All counts refer to residues.
Equality of laws forces equal total count (use a primitive
conductor-four coefficient of U) and equal supports (use zeros
of the primitive coupled row). These and the local transfer rules
are in the [fixed-total transfer test](paley_scalar_coupled_row_antipodal_boundary_20261210.md).

## A lift needs both slots at every changed lower residue

Inductively assume pooled totals are determined at modulus Q/2.
For two equal laws at modulus Q, let m,m' be their counts, and let
d(v) denote the difference in their projected counts at each residue
v mod Q/2. Reduction of the laws gives equal laws at Q/2, so
```text
d(v+Q/4) = -d(v).
```
Suppose d(v) is nonzero, but only one lift x of v is occupied at Q.
The primitive row centered at x, namely a=1,b=-x, is nonzero:
its unique blocking residue would be x+Q/2. Inspect the difference
of the base-two logarithms of squared magnitudes. The contribution
at x is zero, and both lifts of v+Q/4 have effective conductor four,
contributing -5 d(v+Q/4). Every other lower antipodal pair cancels:
its two members, and all their lifts, are at the same valuation
distance from x, since neither is congruent to x modulo Q/4.
The resulting difference is 5 d(v), a contradiction. Thus every
changed lower residue has **both** lifts occupied.

With at most seven weights there cannot be two changed antipodal pairs
of lower residues, since they would need eight occupied lifts. If
one pair changes by D>0 copies, there are at least D extra copies
beyond common occupancy: after subtracting one copy per occupied
residue in both profiles, their projected counts still differ by D.
In particular we may charge occupancy and transferred copies separately.

## Base case and induction

At Q=4, a common support with no antipodal pair has full recovery by
the dyadic distance matrix. If the support is one antipodal pair,
its total is already fixed. With three occupied residues, center
the primitive row at the singleton of its parity; both factors from
the other parity then have conductor four, giving the total there.
For all four occupied residues, the [saturated law](paley_scalar_saturated_coset_decoder_20261210.md)
determines the even count mod four. At most three copies are extra
beyond occupancy, so equality modulo four is equality of counts.

For Q>=16 the lower modulus Q/2 is at least eight. If the one changed
lower pair can move D copies while preserving the lower joint law,
then the exact single-pair transfer rule leaves these cases:
- Missing a lower quarter-slot forces D divisible by four. Four
  occupied lifts plus four extra copies exceed the budget.
- If both lower quarter neighbors are occupied but not the full
  lower octet, D must be even. Four occupied lifts of changed
  residues plus at least one lift each of the two other quarter
  residues plus two extra copies also exceed the budget.
- If the full lower octet is occupied, upper support already
  has at least eight residues.

For Q=8 the same first case works. In the remaining case the whole
lower quartet is occupied, and the changed pair needs four lifts.
There must therefore be at least six occupied upper residues.
Under the seven-copy bound a nontrivial change has exactly six
occupied residues and one extra copy in each list. The extra copy
moves between two upper weights x,y that differ by 2 or 6 mod 8.
The other parity has two lower residues with one upper lift each.
Center the primitive row at either of these singleton lifts.
All six common factors are nonzero. The two competing extra factors
have conductor eight (their arguments are odd), and their phases
differ by ζ_8^(y-x), which is not 1. Equality is impossible.

This proves the induction. Sharpness uses the four-slot coset with
counts (5,1,1,1) and (1,5,1,1), whose upper laws agree but whose
pooled totals are (6,2) and (2,6). Exact Fourier-exponent enumeration
at Q=4 and Q=8, over every sorted weight list of lengths 1 through 8,
found no counterexample below eight at either modulus. In the
enumeration it is enough to use a=0 and a=2^j for j=0,...,J-1
with all b, since multiplication of both frequencies by an odd unit
applies a cyclotomic conjugation. The proof does not use the finite
enumeration.

The lifting lemma identifies where the obstruction must live: projected
changes cannot pass through an occupied parent with a missing child.
It does not count all collisions at eight weights, nor guarantee
pooled recovery for every larger nonsaturated support.
