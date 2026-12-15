# Joint binary tournament symmetry is exactly a stabilizer-phase test

**FINITE-EXACT.** For the marked edge-change model, let H be an elementary abelian 2-group acting on a finite address set X. On the full unordered edge set, a switch adds δf(x,y)=f(x)+f(y). This is not the affine action on unmarked orientations. Extend the [cyclic versus Klein-four threshold](https://github.com/eliottcassidy2000/math/blob/7a16990ed89504882a9e699d4c75ff54d0cd47b8/research/tournament_switching_equivariant_section_cyclic_vs_klein_20261215.md) to every specified elementary abelian action.

Let H_i be the point stabilizer on orbit i. Put
```
L = (⊕ H_i) / span {i(t)+j(t): t∈H_i∩H_j},
p : L → H,                i(t) ↦ t.
```
Each invariant switching class has a canonical obstruction in (ker p)*. Every obstruction occurs. An H-fixed representative exists iff the obstruction is zero. In particular one or two vertex orbits always suffice for simultaneous lifting, regardless of the rank of H. At three or more orbits, pairwise agreement of phases can fail to imply global agreement.

## Extracting the mark

Given an invariant class represented by an edge function a, write a(hx,hy)+a(x,y)=δf_h(x,y). The two choices of f_h differ by one constant because the graph is complete and connected (families with at most one vertex are trivial). The maps (x,b)↦(hx,b+f_h(x)) and their constant translates form a central extension of H by a global sign.

Every lift of every h squares to the identity: f_h(x)+f_h(hx) is constant in x, and is zero at a fixed vertex or, if none exists, by testing the retained edge {x,hx}. Therefore the extension is itself elementary abelian (the product of any two lifts also squares to the identity), so a group section exists. Fix one section, making the f_h a genuine cocycle. On orbit i define χ_i(t)=f_t(x_i) for t∈H_i. This is a character and is independent of the choice of x_i in its orbit because H is abelian and the lifts commute. If t fixes x_i and x_j it fixes their edge, so χ_i(t)=χ_j(t). Thus the χ_i form one functional on L. Changing the section adds one character of H across all orbits, so its restriction to ker p is canonical. Changing a by a vertex switch adds a coboundary to each f_h and changes none of the stabilizer phases.

An invariant representative gives the zero cocycle and zero obstruction. Conversely, if the functional vanishes on ker p, extend it from the image of p to H, and subtract that character from the chosen section. The resulting stabilizer phases are all zero. Define g(hx_i)=f_h(x_i); this is well defined because all stabilizer phases vanish and satisfies f_h(x)=g(x)+g(hx). Then a+δg is globally invariant.

## Every obstruction occurs

Extend any functional on ker p to L and obtain χ_i. Write points in orbit i as x∈H/H_i, and choose one section s_i(x)∈H of the coset projection. Define
```
f_h(x)=χ_i(h+s_i(x)+s_i(h+x)).
```
This satisfies the cocycle identity, and recovers χ_i on H_i. On each orbit of unordered edges choose an arbitrary initial a, then propagate using a(hx,hy)=a(x,y)+f_h(x)+f_h(y). An element stabilizing the unordered edge either fixes both ends (then the phases agree by definition of L) or exchanges them (then the two phases sum to zero by the cocycle). Hence propagation is well-defined and realizes the prescribed obstruction.

For two orbits the kernel of H_1⊕H_2→H is exactly their diagonal intersection, so there is no obstruction left. More generally a minimal inconsistent family of phase readings is supported on a binary linear circuit in H: remove zero-sum subfamilies of even phase, or take an odd-phase subcircuit. It takes at most rank(H)+1 marked stabilizer elements to witness any failure.

## Sharp family

For H=F2^r, r≥2, put one vertex orbit on each H/<v>, with v running over the r basis vectors and their sum. These r+1 distinct lines have pairwise zero intersection. Choose phase zero on the basis lines and phase one on the sum line and construct the edge board as above. Its vertex count is (r+1)·2^(r−1). Every proper subset of these r+1 orbits has a simultaneous lift, but the whole set does not. The full configuration has exactly one obstruction bit, and any witness needs all r+1 orbit phases. At r=2 this realizes the six-vertex boundary by a different construction, not by reenacting the existing witness.

## Scope of the analogy

The earlier [square descent test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c8dbdd07c405298fb9cd541bf751f77618376f9b/notes/heraclitus-cube-square-comparison-descent-relation-code-20261215.md) has free vertex action and can fail at the signed extension itself. Here the complete edge carrier forces the extension to split, and the obstruction moves to the point stabilizers. This gives a two-stage test for a candidate arithmetic return action: check the sign extension first, then check whether all stabilizer phases are restrictions of the *same* character. The [Chowla shared-input projection](https://github.com/Vlado-V/ordinary-chowla/blob/eb022d3b81880c295389e55757edebb56e03eb8d/Chowla/Direct/Fiber.lean) does not by itself identify either object or supply an arithmetic lift. Neither result is a construction of the absolute shtuka.
