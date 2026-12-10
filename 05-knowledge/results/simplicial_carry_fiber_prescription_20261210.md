# Prescribing several carry fibers in a torsion-free simplicial chart

**PROVED.** The [carry-antichain construction](fermat_f1_simplicial_carry_antichains_conductor_20261210.md)
realizes any single upward ideal in index two. Several congruence
classes interact by addition. Here is a necessary and sufficient
condition for prescribing them all in a product-index chart, with an
unrestricted choice on the independent generators of the quotient.

Fix positive integers r,s and m_1,...,m_s>=2. In the ordinary
lattice N^(r+s) write (x,y) for the first r and last s coordinates.
Use named ray steps (e_i,0) and (0,m_j e_j). Their lattice quotient
is A=product_j Z/m_j. Write α for the representative of a class
with 0<=α_j<m_j. Prescribe nonempty upward ideals I_α in N^r,
seeking an affine monoid S with membership
```text
(x, α + (m_j n_j)_j) is in S iff x is in I_α,  for all n_j>=0.
```
The family is realizable if and only if
```text
I_0 = N^r,            I_α + I_β ⊆ I_(α+β)   for all α,β in A.
```
Here + on the left is Minkowski sum and on the right is group
addition. If this holds, the conductor has the **same** upward ideal
in every residue class, namely the intersection of all I_α.

Indeed addition of representatives affects only last-coordinate ray
shifts, so closure forces the stated inclusions. Conversely generate
S by the named rays and (b,α) for every minimal exponent b of I_α.
Those finite antichains generate exactly the displayed fibers:
each target vector follows by ray shifts, and the inclusion prevents
any sum from adding unwanted base exponents. Nonemptiness at
each e_j class guarantees that the generated group is the entire
ambient lattice: subtract the first-coordinate part of a lift in
that class to obtain (0,e_j). The cone is the orthant, so this
monoid's saturation is the ordinary lattice orthant. For the
conductor, x must satisfy x+z in every I_β for all z>=0; by
upward closure it is enough to set z=0. This proves the formula.

## Independent prescriptions and exact forced carries

Arbitrarily prescribe a nonempty monomial ideal J_j of base
exponents for each quotient generator e_j. The smallest compatible
family has
```text
I_α = α_1 J_1 + ... + α_s J_s,
```
where n J means the n-fold Minkowski sum and the term 0 J is
N^r, the identity for sums of upward ideals. To see minimality,
take α_j elements of each input ideal and add their lifts.
For compatibility, (m_j+α_j)J_j is contained in α_j J_j, because
all coordinates are nonnegative; removing a complete residue cycle
does not raise the required base exponents. Thus these ideals
satisfy the full criterion, and I_(e_j)=J_j independently.

This family can be generated using only the input antichains
at e_j, in addition to the rays. Any expression in residue α
contains α_j+m_j q_j terms of type j, with q_j>=0; retain α_j
and discard the others to obtain the same base-exponent lower
bound. The conductor simplifies to
`(m_1−1)J_1 + ... + (m_s−1)J_s`, since that ideal is contained
in all others. Neither the conductor nor the residue-fiber
description requires torsion in the ambient lattice.

After inverting some first-coordinate rays, replace each J_j by
its projected upward ideal on the surviving coordinates. The
fiber formula is unchanged with these projections. A particular
residue α is then hole-free exactly when every input ideal with
α_j>0 projects to the unit ideal: a sum of nonnegative vectors
is zero only if all its terms are zero. Inverting the named
last-coordinate steps merely drops their nonnegativity requirement;
it cannot change the independent base ideals.

## Example and an obstruction to arbitrary simultaneous prescriptions

For A=Z/2 × Z/3, take J_1=(x²,y³), J_2=(xy), in standard
monomial notation for first-coordinate exponent ideals. The
(1,2)-fiber and every conductor fiber have minimal base exponents
(4,2),(2,5); the (0,2)-fiber has the single minimal exponent (2,2).
With named final steps of lengths 2 and 3, direct monoid enumeration
on the box bounded by (6,7,5,7) agrees at all 2,688 lattice points
(1,980 attained).

In contrast, with a cyclic quotient of size three and one base
coordinate, prescribing (x) at class 1 and (x³) at class 2 is
impossible in this ungated model: two class-1 lifts at exponent one
force exponent two in class 2. The lost information in separate
fiber prescriptions is exactly the additive compatibility across
residues. These are affine monoid charts, not a construction of
a Habiro pullback.
