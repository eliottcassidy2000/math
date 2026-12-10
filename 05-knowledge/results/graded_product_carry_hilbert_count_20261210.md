# Degree-one product carries and an exact Hilbert count

**PROVED.** This puts the
[product carry prescription](simplicial_carry_fiber_prescription_20261210.md)
inside a standard-graded simplex. The
[index-two graded chart](https://github.com/eliottcassidy2000/math/commit/742928da78afebe70769ac713b10e85bae549092)
is the one-coordinate version of the construction. Here there is an
additional exact capacity cost: every nonzero basis-residue digit uses
its own degree box.

Let A=product_j Z/m_j with m_j>=2, write its representatives as
0<=α_j<m_j, and let J_j⊂N^r be nonempty upward exponent ideals.
Choose M>=1 at least the total degree of every minimal generator
of every J_j. In Z^(r+1)⊕A write a label as (x,e,α), where e is
degree. Use these degree-one generators:

- all (x,1,0) with x nonnegative and |x|<=M;
- for each j, all (x,1,e_j) with x in J_j and |x|<=M.

Let S be their monoid, and let K=|α|=sum α_j,
I_α=sum_j α_j J_j (Minkowski sum; the zero sum is N^r).
The exact occurrence test is
```text
(x,e,α) in S  iff  x≥0, |x|≤Me, e≥K, and x in I_α.
```
The generated group is the full ambient group: the neutral labels
give the degree and base directions, and subtracting them from each
minimal marked generator gives the torsion basis directions. The
saturation is the whole nonnegative degree simplex at each residue
(the same inequalities on x,e but no K or I_α condition).
Indeed an integer multiple killing α gives a neutral label, and
any admissible neutral point splits into e boxes of capacity M.

## The capacity proof

In any expression of degree e, the count of marked generators of
type j is α_j+m_j q_j with q_j>=0. This forces e>=K. Keep just
α_j marks of each type: their sum is in I_α, and the discarded
coordinates were nonnegative. Thus x is also in I_α.

Conversely, x in I_α gives K minimal marked exponent witnesses
whose sum y is coordinatewise at most x. Each has size at most M.
Place those witnesses in K boxes and leave e−K neutral boxes.
Their total remaining capacity is Me−|y|, at least |x−y|.
Distribute the individual coordinate tokens of x−y into boxes
until all are placed; each token can go to any box with remaining
capacity. The marked ideals are upward, so filled boxes still give
allowed labels. No extra condition on which coordinate uses a given
box is hidden in the argument.

## Exact degree count and a delayed-onset family

For a finite antichain B of minimal elements of I_α (use B={0}
for the zero class) let b_F be the coordinatewise maximum of a
nonempty subfamily F. The attained count in degree e at residue α is
zero for e<K; otherwise it is
```text
sum_(nonempty F subset B) (-1)^(|F|+1) C(Me−|b_F|+r,r)_+ .
```
The notation is zero when Me−|b_F|<0; otherwise it is the usual
binomial. This is inclusion–exclusion on the translated orthants
inside the simplex. The hole count subtracts this from C(Me+r,r).
Every minimal b is a sum of K minimal marks of sizes <=M
(otherwise it would dominate a smaller such sum). Thus each
coordinate of b_F is at most MK, and for e>=rK all terms have
entered their polynomial range, with no need to enumerate later
degrees. This is a sufficient onset, not claimed sharp in general.

For a sharp delay in a clean family, take one cyclic quotient,
residue k>=1 and J=(x_1^M,...,x_r^M) in exponent notation, with M>r.
Then x is a monomial hole at residue k precisely when
sum_i floor(x_i/M)<=k−1. The maximal total degree of such a hole is
M(k+r−1)−r: sum of quotients can be k−1, and each remainder can
be M−1. It follows that the **first** degree at which the hole
count equals its eventual constant is k+r−1. At the preceding
degree the largest hole lies outside the simplex. The constant
is M^r C(k+r−1,r), obtained by choosing all remainder vectors
and all quotient vectors of sum at most k−1.
This reads the delay from the product ideal, not simply the
residue cost k.

The construction preserves the entire marked residue-and-degree
census, while forgetting any realization as a Habiro pullback or
an absolute shtuka. Torus action and Čech gluing are not asserted here.
