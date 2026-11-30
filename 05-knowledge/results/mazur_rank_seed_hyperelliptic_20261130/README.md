# Fifteen torsion strata reduce to two rank-preserving seeds

**Proved here:** reduction of the rational-rank question to two exact
torsion families via the published isogeny-torsion classification;
a worked genus-three twist construction with exact rank two over Q(t).
**Open:** unbounded rank over Q, either in a seed family or overall.

## 1. A rank-preserving reduction, not just pigeonhole

Write C_m for the cyclic group of order m. By Mazur, the fifteen
possibilities are C_1 through C_10, C_12, and C_2×C_(2m) for 1≤m≤4.
It is formally true that one family must have unbounded rank if the
union does. A stronger statement comes from actual transport of points:

> Every elliptic curve over Q is Q-isogenous to a curve whose exact
> rational torsion is C_1 or C_2. The choice is C_1 if the curve has no
> rational point of order two, and C_2 if it has one.

Proof. In [Chiloyan–Lozano-Robledo, Tables 1–4](https://doi.org/10.1112/tlm3.12024),
the only graph rows with no even torsion are the odd-prime paths,
the singleton and the odd rectangles, and each contains a trivial
vertex. Every remaining row contains a C_2 vertex. The claim uses
the complete graph classification, not existence of individual
examples. The presence of rational 2-torsion is constant in an
isogeny class. One proof from the graph is that odd prime edges
identify the 2-torsion modules, while a rational degree-two edge
has a rational kernel of order two on both ends (by duality).
Every isogeny can be traversed by rational prime-degree edges
after discarding multiplication maps, or just use the connected
graphs of the classification.

An isogeny preserves Mordell–Weil rank, with the dual composition
multiplication by its degree; in particular it sends any
independence certificate to one of the same size. If B(T) is the
supremum for exact torsion T, then
~~~
B(all) = max(B(C_1), B(C_2)),
B(odd torsion sector) = B(C_1),
B(even torsion sector) = B(C_2).
~~~
Also for each rank threshold R, there are infinitely many curves
above R iff there are infinitely many above R among the two seeds.
Kenku's bound of eight Q-isomorphism classes per isogeny class
(given as Theorem 4.3 in the same source) proves the latter:
choosing a seed representative from each isogeny class is
finite-to-one with fibers of size ≤8. Neither seed family can
be discarded by such an isogeny argument: the rational-2-point
invariant prevents crossing between them, and both sectors exist.

This provides a rank-preserving **quotient**, not a way to go from
one input curve to another of larger rank. It is different from
the older [2+3+10 PPVW partition](../torsion_thresholds_square_sum_20261129/README.md).
The [PPVW model](https://math.mit.edu/~poonen/papers/bounded-ranks.pdf)
concerns predicted rank distributions and finiteness thresholds,
not proved caps. The 15 torsion labels are also not the fifteen
characters in the [previous twist tower](../fano_multiquadratic_twist_tomography_20261130/README.md).
That tower added rank in different Galois eigenspaces by enlarging
the base field; a Q-isogeny commutes with the Galois action, and
cannot combine those eigenspaces into Q-rational points.

## 2. The Leech analogy points to an extra operation

In the accurate version of the analogy, the Leech lattice supplies
the Conway groups and an essential input to the Monster construction,
not every simple group. The construction adds structure beyond the
finite automorphism group of the lattice; see [Wilson's construction](https://doi.org/10.1016/j.jaca.2024.100012)
and [Duncan–Mack-Crane's Leech-based module](https://doi.org/10.1017/fms.2015.7).
Bolting another isogeny onto an elliptic curve cannot play that
rank-generating role. A useful arithmetic candidate is to take a
single elliptic curve E and build many independent maps *into it*
from one hyperelliptic double cover.

Let C be the smooth projective curve w²=D(t), with D nonconstant
squarefree and a rational point on C. Then
~~~
rank E^(D)(Q(t)) = rank_Z Hom_Q(Jac(C), E).
~~~
Indeed points on the twist are anti-invariant maps C→E under the
cover involution. Removing a constant and applying the Jacobian
universal property identifies maps up to translation with Hom.
The hyperelliptic involution acts by −1 on Jac(C), as follows
also from the fact that all pairs P+ιP are fibers of the map to
P¹. For any map f the difference f−f∘ι is anti-invariant and has
homomorphism twice that of f. Thus the anti-invariant points map
onto a subgroup containing twice Hom, with only constant
2-torsion in the kernel. The generic torsion is exactly E(Q)[2]:
a torsion map to an elliptic curve is constant, and the twist
forces its constant value to equal its negative. For the rank
formula and specialization in this setting, see [Petersen, §3](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.564.pdf).

Consequently a **fixed** seed E and hyperelliptic Jacobians with
arbitrarily many Q-isogenous copies of E would give unbounded rank
over Q by specialization. This is a sufficient mechanism, not an
equivalence for arbitrary high-rank rational curves. A particular
curve C only gives bounded multiplicity, at most its genus (times
rank_Z End_Q(E), which is one over Q). There is no arbitrary-rank
gain from reusing a single bounded-size cover. The needed operation
is a way to grow the number of independent elliptic quotients
while remaining hyperelliptic over Q, not merely a way to count
torsion labels.

## 3. A worked cover with two copies, and an obstruction to a third

Take C: w²=t^8−(14/9)t⁴+1, smooth of genus three and with the
rational point (0,1). It maps onto the following quartics:
  
| map to (u,v) | equation |
|---|---|
| (t+1/t, w/t²) | v²=u⁴−4u²+4/9 |
| (t−1/t, w/t²) | v²=u⁴+4u²+4/9 |
| (t²,w) | v²=u⁴−(14/9)u²+1 |

For v²=u⁴+b u²+a² use X=(v+a)/u², Y=u(X²−1),
then (x,y)=(2aX,2aY) is on y²=(x+b)(x²−4a²).
Thus the first two quartics both give
E: y²=x³−(64/9)x after translating x; E is Q-isomorphic to
the congruent-number curve E_6 by square scaling. The third gives
E_0: y²=(x−14/9)(x²−4). At the good prime 11, exact traces
are 0 for E and −4 for E_0, so the third quotient is not
Q-isogenous to E.

The three pulled-back invariant differentials are proportional to
(t²−1)dt/w, (t²+1)dt/w, and 2t dt/w.
They are independent, so the map from Jac(C) to E×E×E_0 has full
rank differential, and is an isogeny. Since End_Q(E) has rank
one, the twisted curve over Q(t) has **exactly rank two** and
generic torsion C_2×C_2. In particular the genus-three construction
offers three quotient directions, yet only two can be used for
this fixed elliptic target. This is the arithmetic analogue of
the need for compatible contacts in a tiling construction: more
quotients or symmetry does not suffice if the targets are not
isogenous. This example constructs actual independent directions
before specialization; it does not improve a rational rank record.

Replay: [check.py](check.py) verifies the three quotient
identities and good-prime traces, with [receipt](receipt.txt).
