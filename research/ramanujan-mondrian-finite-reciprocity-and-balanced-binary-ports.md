# Finite seam reciprocity and an exact load-balanced binary port

The [passive-wire obstruction](https://github.com/eliottcassidy2000/math/blob/363ff3877ffbe5bbd8fced3575965be0d8f77ec4/research/mondrian-multiterminal-reciprocity-and-passive-wire-obstruction.md) is infinitesimal. The reciprocal seam law makes a stronger *two-setting* identity possible. It both rules out unbalanced discrete fanout on fixed seams and supplies a small equal-area compensated port register.

## A single exact Laplacian for two solutions

Fix directed incidences and positive areas A_e. Take any two admissible equilibria h^0,h^1 on that graph, with positive drops d_e^0,d_e^1. For h use signed boundary loads J in the gradient convention of −sum A_e log(d_e). Subtract the two equilibrium equations. The edge secant is exact:
```
  -A_e/d_e^1 + A_e/d_e^0
       = (A_e/(d_e^0 d_e^1)) (d_e^1-d_e^0).
```
Consequently the displacement Δh is harmonic at all hidden sites for the conductances c_e=A_e/(d_e^0 d_e^1). Eliminating hidden sites gives ΔJ=K_c Δh_B, where K_c is the symmetric boundary Schur complement for this one positive network. No integration along a path of intermediate equilibria is needed. The signs and exact support of K_c follow either by a killed random walk or the [Dörfler–Bullo Kron reduction path criterion](https://arxiv.org/abs/1102.2950): −(K_c)_ab>0 exactly for a direct edge or a path from a to b whose interior avoids all boundary vertices. The walk proof is to prescribe 1 at b and 0 at the other ports; the harmonic solution is positive precisely on hidden components connected to b without a different boundary port.

Fix the displacement at a to zero by subtracting a common translation. If every boundary port coupled to a moves nonnegatively and some moves strictly up, J_a must strictly decrease. The reverse holds if all move nonpositively. Thus to keep the driver load exactly fixed at two distinct discrete settings, the nontrivial coupled changes must include **both signs**. Passively allowing only upward copies of a bit cannot be compensated by adding more such copies, even just at two accepted integer settings. This is a statement about one graph with unchanged weights, not about switching between different layouts.

## A two-state arithmetic register with equal areas

The condition really can be met with two opposite-changing ports. Take an equal-area star with a driver at height 0, an internal seam at h, and two named output ports at h+a and h+b, with 0<a<b. The driver edge is below the internal seam and the two outgoing edges are above it. Fix all three tile areas to A. Conservation means
```
     A/h = A/a + A/b   iff   (a-h)(b-h)=h² .
```
As a,b>h, the positive integer solutions with a<b are exactly the ordered factor pairs u<v of h², with a=h+u and b=h+v. For integer widths we keep just those with h,a,b dividing A. Thus fixed driver width A/h does *not* force a unique output pair, even when all three tile areas agree.

Set h=6 and A=126, so the driver always has width 21. The ordered factor pairs of 36 with u<v are (1,36),(2,18),(3,12),(4,9). Width integrality retains only (1,36) and (3,12). Their output heights, in the same order, are (13,48) and (15,24). The three (height,width) dimensions in the first setting are (6,21),(7,18),(42,3), and in the second (6,21),(9,14),(18,7). In each setting these are pairwise noncongruent and have area 126. The left output increases by 2 while the right decreases by 24. This is an exact compensated **port register** with two allowed integer settings at fixed driver load and fixed order of the output heights.

This does not supply a one-way wire: attaching another network may alter the loads, and the two heights must be realized and transmitted by a legal tiled scaffold. It supplies two explicit states to test under load, rather than assuming passive monotone fanout. The [closed exact-one star](https://github.com/eliottcassidy2000/each-problem/blob/d4a61fc777fd64384fc1f37f60971eb557461bee/mondrian/exact-one-star-closed-45-tile-square.md) solves a different geometric closure problem and does not already enforce this input/output register. The secant also differs from the [seam spanning-tree sensitivity](https://github.com/eliottcassidy2000/math/blob/c6267194db41c706ec04cd440f95155a32a0f9e9/research/littlewood-mondrian-seam-projectors-and-tree-response.md): it is a finite two-setting identity, not a derivative at one layout.
