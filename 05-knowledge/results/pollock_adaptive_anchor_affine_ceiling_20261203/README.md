# Pollock: adaptive two-anchor seams and the five-slot cancellation ceiling

## Five tetrahedral summands: what an affine move cannot do

Write Theta(x)=(x^3-x)/6. A proposed affine chart has offsets
u in C^r, indices l_j(u)+b_j, and r independent image
directions. If the total is quadratic in u, its homogeneous
cubic must vanish identically on the r-dimensional linear image.
For s slots this image projectivizes to a P^(r-1) in the smooth
Fermat cubic sum X_j^3=0 in P^(s-1). Along the linear space the
tangential derivatives vanish. The s-r normal derivatives
restrict to homogeneous quadrics on P^(r-1); if s-r<=r-1 they
have a common point over C (projective dimension theorem).
This would be singular on the Fermat cubic, impossible.
Thus r<=floor(s/2). The bound is attained by opposite pairs,
so it holds irrespective of how asymmetric the affine chart is
or what linear terms occur in the figurate polynomial.

Three slots have at most one independent cancellation direction,
five at most two, and seven at most three. The established
[seven-octahedron proof](https://arxiv.org/abs/1509.04316)
gets three quadratic controls; a five-tetrahedron proof cannot
keep all three using affine offsets in one chart. It can vary
the chart with N, use nonlinear offsets, or prove a hitting result
for the varying binary residual. This does not exclude any
five-term representation outside the chart, and is not a lower
bound for the conjecture.

The 3–4–5 rotation is a literal five-slot move, but conserves
the binary norm. Two equal-center reflected pairs and a
singleton give

    Theta(c+u)+Theta(c-u)+Theta(c+v)+Theta(c-v)+Theta(w)
    =4 Theta(c)+c(u^2+v^2)+Theta(w).

A primitive right triangle (a,b,h) yields an integral rotation
(u,v) -> ((au-bv)/h,(bu+av)/h) on an index-h sublattice, given
by v = (a/b)u modulo h. Take c large enough to keep both
layouts positive. The triple (3,4,5) sends (1,7) to (-5,5),
a nontrivial multiset rewrite at any c>=9, with a spare
singleton available within the five-slot budget. It cannot
supply the missing third direction or change the absolute target.

There is no fixed congruence obstruction even to TWO tetrahedral
terms. At 2 restrict x=2y, so Theta(x)=(4y^3-y)/3; at 3 use
x=3y, so Theta(x)=(9y^3-y)/2. Both polynomials are bijective
on the indicated prime-power towers by the simple-root lifting
induction. For p>=5 let n_i count fibers of size i of x^3-x
on F_p. Distinct ordered colliding pairs lie on
x^2+xy+y^2=1, a nonsingular conic with at most p+1 points,
so 2n_2+6n_3<=p+1. There are at most two fibers with two
roots, because each contains a critical point. Thus the
image has size p-n_2-2n_3 >=(2p-3)/3, greater than p/2
for p>=7. At p=5 the image has three values directly.
Every attained value has a simple root: a repeated root
would leave a simple third root unless it were a triple root,
impossible for x^3-x in these characteristics. The image
therefore sums with itself to all residues, and this lifts at
each prime power. Combine the prescribed arguments by CRT,
including the extra prime factor from the denominator at 2
or 3. Positive representatives of the arguments can be chosen.
A single value fails already modulo 5, so the uniform local budget is exactly two. This is local, not a five-term theorem at any large height.

## Seven octahedral terms: cover seams with two adjustable anchors

Write O(a)=(2a^3+a)/3. Use the certified five-sum interval
[11580,235680479880128444] and six-sum interval
[310,26968026561990563371501905] from
[the trillion seed](../pollock_trillion_seed_small_form_20261203/README.md).
Call the upper endpoints U and V. One anchor O(a) plus
the six-sum interval runs up through O(a)+V. Instead of
stopping when the next one-anchor window becomes disjoint,
cover the intervening integers with two anchors O(a-d)+O(b)
plus the five-sum interval. At the first still uncovered x,
try 0<=d<=255 and take the largest b with
O(a-d)+O(b)+11580<=x for each d. This is monotone in b;
smaller b cannot extend farther at x. Use any strip that
finishes the seam, or otherwise the strip that extends
farthest. Every accepted strip is checked by exact integer arithmetic.
Floating-point screening orders candidates only; the exact
search is available as a fallback.

The starting anchor is a=3672058452829, supplied by
[the single-anchor Ferrers path](../pollock_ferrers_local_moves_20261203/OGLUE.md).
The run covers 200,000 further anchor seams, using 1,431,945 checked strips (maximum fifteen in one seam). The inclusive endpoint is 33,009,395,357,984,914,359,305,798,191,654,465,374. The extra interval has exactly 5,393,605,606,161,845,246,894,629,800,000 integers.

This certifies existence only, not a path keeping a row
at each transition. It gives no asymptotic seven-term result
on its own.

## Seven-term analytic fast branch: expand the prime bank

Use the already proved (19,23,27) small-form argument
in the trillion-seed note. For any prime p>=7 with N in the
regular image of O modulo p, it suffices to verify a ratio
p^x/2^y strictly between 1 and (79047/73519)^(1/3), equal
to 1 modulo 5. Its K-th power must exceed 16, and the
starting power of 2 must survive K steps. The new checker
verifies these requirements for 61 distinct primes up to 563
at the inherited threshold exp(562520) (it uses log 2<7/10
and log 73519<12 to certify the last requirement). Hensel
and CRT then give the same singleton and positivity
bounds as the previous fast branch, with no new analytical
estimate assumed. By CRT the proportion of residues missed
by all 61 tests is the product of the individual missing
proportions. The checker bounds it by 10^-29. This
improves the previous 12-prime mask from 0.000001671,
not the universal threshold. A finite bank still leaves
some residue classes, and the gap between the finite
prefix and the all-residue tail remains open.

## Axes and dual solids

The polygonal side varies the number of sides without changing
dimension, just as degree-2 Moore graphs vary odd cycle length
with the diameter. At fixed diameter two only C5 is the
degree-2 Moore graph. The branch direction d=3,7,57 is a
different operation, keeping the diameter and adding matching
ports. There is an exact right-triangle dictionary on that
branch: t^2=4d-3 gives (t,2d-2,2d-1), hence the triples
(3,4,5),(5,12,13),(15,112,113) for the three nontrivial
spectral candidates. It is a necessary arithmetic condition;
it neither forces the 57 graph nor proves a Pollock budget.

Cube and octahedron exchange faces and vertices, as do
icosahedron and dodecahedron. The tetrahedron is self-dual.
In the [prior solid bridge](../pollock_dual_solids_eight_bridge_20261203/README.md),
O(x)=4Theta(x)+x and x^3=6Theta(x)+x preserve a diagonal
seam of x cells and use different numbers of tetrahedral
pieces off the seam. This is a genuine decomposition, but
duality need not preserve additive budgets. The rank obstruction
above is the exact place where the proposed 3->5 geometric
analogy stops behaving like the 7-slot octahedral proof.

Replay with node check.js (optional argument: number of
successive octahedral seams to verify).
