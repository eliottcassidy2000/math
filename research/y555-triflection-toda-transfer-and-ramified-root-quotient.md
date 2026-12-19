# A Toda clock transfer for the Y555 triflection product

This is an exact matrix bridge from the [star Jordan theorem](https://github.com/eliottcassidy2000/math/blob/b12a84fc2d29d06a776cfda8f922e79f9e2f1f64/research/toda-multiarm-coxeter-jordan-profile-at-every-eigenvalue.md) to the sixteen-node Y555 tree used in [Allcock's complex reflection construction](https://web.ma.utexas.edu/users/allcock/research/y555.pdf), in the setting of [the linked Bimonster manuscript](https://hexagonmath.org/2612.02866v1). It does not prove the ball covering or identify its orbifold group. The other two linked sources suggest useful but distinct tests: [the Ising arithmetic manuscript](https://github.com/DavetheSlayer/3d-ising-formalization-evidence/blob/main/Ising-Galois.pdf) uses field norms and traces for its coefficient formulas (Sections 3–4); [the I8 project](https://ncatlab.org/schreiber/show/The+I8+Project#TwistedSuGraThirdOrder) reports an order-three extension obstruction in a field theory. The finite calculation here asks instead which local nilpotent data a trace or a separate edge check would fail to record.

## Exact operator transfer through the marked tree

Work in R=Z[omega], omega a primitive cube root. On the free root coordinate module take the standard norm-three triflections with adjacent Gram pairing of norm 3 and zero for nonadjacent roots. In an update at vertex i the self coefficient is omega and its cross coefficient a_ij is (omega-1) times the appropriate Gram entry divided by 3. It is an Eisenstein unit on each edge, and a_ij a_ji=(omega-1)^2/3=-omega. This is the standard triflection convention of Allcock, Section 1.

Write A,B for the two rectangular cross blocks. Same-shore updates commute and the black-after-white product is
```
C_omega = [[omega I+AB, omega A],[B, omega I]].
```
Divide the product by -omega. It is now the usual bipartite real-reflection formula, with cross coefficients A and -B/omega in the roles of the two adjacency blocks. Across each edge their product is 1. Along a tree one diagonal unit change, determined recursively from a fixed center, makes every normalized cross coefficient 1. Thus on the free marked coordinate module
```
C_omega ~ (-omega) C_real
```
by an actual diagonal integral conjugacy. No eigenline splitting is required. On a graph with cycles the same diagonal gauge exists iff the product of the normalized directed coefficients is 1 around every cycle (a rooted spanning tree sets the gauge; the unused edges test holonomy). In particular verifying all edge products does not suffice for transport across a chord. This is a finite additional test, distinct from [the cubic three-port commutator](https://github.com/eliottcassidy2000/abstract-structures/blob/f208365cd9b63e53ca40da1c16f1b603ee4e27e9/research/euler-third-order-three-port-registered-obstruction.md).

## The radical and the bad prime must use the same lattice

Y555 means five vertices on each arm, hence the real arm parameters are (6,6,6), not (5,5,5). In the variable w for C_real put a=[6]_w. The characteristic polynomial on the free sixteen-coordinate module is a^2((w-2)a+3). Thus at w=-omega^(-1), a primitive sixth root, the 1-eigenspace of C_omega has algebraic and geometric dimension two in characteristic zero. It is exactly the Gram radical: directly
```
C_omega-I =
 [[I,A],[0,I]] [[(omega-1)I,A],[B,(omega-1)I]],
```
and the right matrix reads a nonzero scalar multiple of the Gram equations. Take the quotient by this integral radical. The radical is a direct summand over R, because its quotient embeds in a free R-module and R is a PID. The quotient has rank fourteen; in characteristic zero its product has no eigenvalue 1. This is the natural root-span quotient; there is no claim here that a group or a covering has been recovered from its spectrum.

Reduce at pi=1-omega. Now omega=1 in F_3, the physical product scales the real one by -1, and
```
a=[6]_w=(w-1)^2(w+1)^3,     D(w)=(w+1)a^3.
```
The marked Smith formula gives real blocks (2,4) at w=1 and (3,7) at w=-1, re-labelled physically as (2,4) at -1 and (3,7) at 1. The reduced two-dimensional radical embeds and is the *entire* physical 1-eigenspace (both primary blocks contribute one kernel line). Quotienting by it shortens each 1-block by one, not one block by two. The rank-fourteen quotient therefore has
```
physical eigenvalue +1: blocks 2 and 6;
physical eigenvalue -1: blocks 2 and 4.
```
Its order over the residue field is exactly 18. The fivefold return, the Bimonster braid quotient, and the Ising pressure are not deduced by this calculation.

## What the reads can and cannot distinguish

In any characteristic the power traces of an operator depend only on the eigenvalues with algebraic multiplicity. Even *every* power trace of the fourteen-dimensional reduction agrees with those of a diagonal matrix with multiplicities 8 and 6 at +1 and -1. That diagonal comparison would have order 2 instead of 18. This is not an objection to the Ising paper's trace identities for scalar coefficients. It isolates an extra item an integral comparison has to carry before using such a scalar read to claim equivalence of operators. The live quantity here is the successive kernel filtration on the already-marked root quotient, not merely trace or characteristic polynomial.

The older [marked phase-cut gluing](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923), [Fibonacci clock transfer](https://github.com/eliottcassidy2000/math/commit/020dcabbc1ec278a8722ebf1c97ee6c49008bfe0), and [dyadic clock/Smith distinction](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) are realized by different steps of this calculation: one shared gauge, conjugacy before splitting, and a local order not visible in the scalar trace.
