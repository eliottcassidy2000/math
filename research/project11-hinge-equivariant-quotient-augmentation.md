# Symmetry-preserving selections on the five-line hinge

Use the [unnamed C₄ normal form](https://github.com/eliottcassidy2000/math/blob/0588c55a6f05d6d678fc72bdea750d18a5d5e0e0/research/project11_frobenius_hinge_nonsplit_affine_symmetry.md), with generator (x,y)→(1−x,2y) on F₅². This calculation is on the quotient plane. A selected point costs 5−m missing phases when it currently lies on m of the five phase lines, as in the [unrestricted augmentation curve](https://github.com/eliottcassidy2000/math/blob/8ab5ecf82ec2b0a15c8b9987b3be55427c8e8c5e/research/project11-five-line-hinge-orbit-augmentation-all-targets.md). Require the set of selected points to be invariant under the whole unnamed affine comparison group.

The full choice generating polynomial is
```
(1+z w⁴)(1+z² w⁴)(1+z² w⁸)(1+z⁴ w¹²)
       (1+z⁴ w¹⁶)²(1+z⁴ w²⁰)² .
```
The coefficient of z^t w^b counts invariant selections of t quotient points costing b added phase incidences.

Proof: on the hinge y=0 the midpoint x=1/2 is fixed, the two junctions form one two-cycle, and the remaining two points form another. Their membership counts are 1,3,1 respectively. Off the hinge every orbit has size four since 2 has order four in F₅×. The four double points form one orbit. Of the eleven singles, three are on the hinge, leaving eight, hence two size-four orbits. The eight empty in-plane points form the remaining two. Each orbit must be kept whole or omitted whole; multiplying its two-choice factor gives the polynomial.

In particular, one symmetry-invariant selected point costs four, not two: it must be the midpoint rather than one of the two triple junctions. Two selected points cost exactly four, using the pair of junctions. Three cost exactly eight: the fixed midpoint plus both junctions. Thus the cheap two-phase repair is not lost, but making it symmetric spends it in a pair. This is intrinsic to the unnamed reduced arrangement. No action on the original Witt lifts or on the order-five named Frobenius orbit is implied. In a model that adds each missing phase on all 25 digits above a quotient point, the costs multiply by 25, but an arbitrary lift-wise equivariance problem would need its own action on those digits.
