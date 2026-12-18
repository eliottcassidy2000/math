# A single length-three nilpotent direction detects the 13-vertex seam

**PROVED.** The marked 13-vertex example has the [all-field and dual-number section](https://github.com/eliottcassidy2000/math/blob/1ad6a11394717aefa8c66279cbfe19e951c3bfdd/research/riemann-seam-one-nilpotent-direction-still-invisible.md) for one direction, but this cannot extend to A=F₃[ε]/(ε³). In fact, besides passage to the dual numbers, just one endomorphism of A is needed: ε↦ε+ε². No second independent nilpotent parameter is required. This is a higher-order obstruction in the comparison model, not arithmetic descent.

## The shear imposes a common first-order lift

Let π:V→Q=V/F₃J be the quotient by a pointwise fixed line. Suppose a natural equivariant section exists on the base field, the dual numbers, and A, for reduction and the indicated shear. The ε coefficient of the lift of εq is a well-defined lift D(q) of q on dual numbers. Reducing the A-lift of εq+ε²r to dual numbers shows that it has the form v₀+εD(q)+ε²B, with πB=r and v₀ fixed by G.

Now take a group element g with gq=q and gr=r+q. Acting by g on εq+ε²r gives exactly the result of the shear ε↦ε+ε². Applying naturality and equivariance to its lift and comparing the ε² coefficients forces
```
D(q) = (g−1)B.
```
The right side is independent of the choice of lift of r since J is pointwise fixed. Consequently two such shears of q, coming from different g and r, must force the same lift.

## Two generators force lifts differing by the seam

In the [13-vertex marked example](https://github.com/eliottcassidy2000/math/blob/1303b1d26a3c48ed7a07b50cdb96b90db5c8af9c/research/riemann-odd-prime-seam-sylow-fixed-edge.md) take V to be the zero-total space on the 66 edges of the twelve unmarked vertices, split into the four named three-point orbits. The group is F₃², acting on the orbit named by a line through the corresponding quotient. For independent g,h, each has exactly one fixed three-point block and acts by 3-cycles on the other blocks. Its fixed edges are exactly the three internal edges of its fixed block: an odd-order permutation fixing an unordered edge must fix both vertices.

Let U be the indicator of the internal edges of the h-fixed block, and W=J−U. Both vectors have total zero mod 3, are invariant under the whole group, and U vanishes on g-fixed edges while W vanishes on h-fixed edges. For any order-three edge permutation k, a vector constant on its three-cycles and zero on its fixed edges has a preimage under k−1 of total zero: on a cyclically ordered triple where the desired value is a, put (0,−a,a). Off the cycles put zero. Hence there exist R_g,R_h∈V with
```
(g−1)R_g = U,
(h−1)R_h = −W = U−J.
```
Put q=πU, r_g=πR_g, r_h=πR_h. Both generators fix q, and g r_g=r_g+q and h r_h=r_h+q. The shear forces both D(q)=U and D(q)=U−J, impossible. Only the fixed readout and the seam have been used; the same argument rules out any natural family including these three truncated rings and maps. Together with the one-direction dual-number construction this makes the single-parameter threshold sharp.
