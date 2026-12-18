# Polarized budget reads recover pinned bridges without a free endpoint

The [single endpoint probe](https://github.com/eliottcassidy2000/math/blob/8bfa3b84ef980c1be5a29568d309da6142e1bc30/research/tournament-clock-endpoint-cost-probe-recovers-pins.md) recovers every pin if a named outside bond is free. With at least two named free sites, one can also recover **interior and exterior pinned blocks** from positive cost probes, even when neither endpoint is free. A sufficient condition is that at each observed pole at least one internal bridge has no pole there. This holds generically, and always if two free sites are adjacent. Poles may coincide in arbitrarily many other blocks.

## From positive cost perturbations to a boundary matrix

Write F for the ordered free sites and P for the pinned sites, and use a strictly marked linear-cost phase. Allow small changes of the source b_j=√c_j on F; they keep the phase fixed on a short common gap interval. Since
```
 B_b(λ)=B_sat+λ bᵀG(λ)b,
 G(λ)=[(A−λR)^(-1)]_(FF),
```
second differences along one or two free coordinates recover each G_ij without knowing the offset. Along e_i the centered second difference is 2λε²G_ii. With two positive increments the four-point mixed difference is 2λε²G_ij. The [finite-jet pole reconstruction](./tournament-clock-budget-poles-recovery-from-finite-jet.md) makes each scalar probe a finite observation. Thus G is a known rational matrix. Form
```
 T(λ)=A_FF−G(λ)^(-1)=A_FP (A_PP−λR_PP)^(-1) A_PF.
```
This is the marked boundary correction, not the raw matrix of inverse diagonal responses.

## Separate the overlapping poles by their incidence

Pinned components are contiguous intervals. An interior component touches precisely two consecutive free sites, while an exterior component touches just one end free site. Each pole of a component contributes a rank-one positive semidefinite coefficient to T in the convention 1/(t−λ). The component is a Jacobi path with positive mass R, so its poles are simple, and its eigenvector at each pole is nonzero at both ends by the tridiagonal recurrence. Thus an interior bridge has a nonzero off-diagonal coefficient at each of its poles; each such off-diagonal belongs to exactly one bridge.

At a given pole make a graph on the free sites, joining consecutive sites when that off-diagonal coefficient is nonzero. By hypothesis no connected part touches **both** outer free endpoints; the same conclusion for peeling holds if an outside pinned block is absent, because then that end cannot carry a leftover diagonal. This is a disjoint union of chains with at least one safe endpoint in each component: a site where no exterior block can contribute.

Starting at a safe endpoint, its diagonal residue is the whole diagonal of its one incident bridge. If that vertex's coefficient is a>0 and the observed off-diagonal is c, rank one forces the bridge's other diagonal to be c²/a. Subtract it at the next vertex and repeat. The last residual at an outer site is precisely the exterior component's diagonal residue. Isolated free vertices just retain any exterior residue they have. This separates the residues without demanding globally distinct poles. Since every pinned block has strictly positive R on it, its resolvent tends to zero as λ→−∞, so no unmeasured constant term remains.

For each block divide one reconstructed diagonal boundary contribution by the squared bond coupling. This gives its endpoint Weyl function. The [continued-fraction peel](https://github.com/eliottcassidy2000/math/blob/8bfa3b84ef980c1be5a29568d309da6142e1bc30/research/tournament-clock-endpoint-cost-probe-recovers-pins.md) recovers every reciprocal speed in order within that block. The known marked free sites and fixed path A then give the physical labels.

## Scope of the condition

Whenever there is an adjacent pair of free sites, its direct coupling is already in A_FF, not a pole in T. That edge is missing at every pole, so the condition holds. More generally an accidental pole coincidence between independent pinned blocks is nongeneric: multiplying every mass in just one block by a scalar scales all of its generalized poles reciprocally. The reconstruction particularly handles coincidences that run across several bridges but never create an entire end-to-end residue chain. If an entire chain does occur and both exterior components are possible, the local residue peel has no safe end; this proof gives no uniqueness claim in that case. Nor is an interior-only single free port claimed to distinguish a reflected pair of pin blocks.
