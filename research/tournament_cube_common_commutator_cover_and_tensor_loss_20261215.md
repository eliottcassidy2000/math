# Fixing the commutator changes the binary tournament chart-cover number

**Proved in the signed binary address-cube model.** Continue [the quaternionic chart construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/82d72437eaad67e37e54053b954cfeb587f7c241/notes/coherent-cube-translations-force-quaternionic-tournament-charts.md). The model encodes the ordered address products of the [ordinary Chowla formalization](https://github.com/Vlado-V/ordinary-chowla), whose all-orders statement is conditional on Dirichlet GRH. The address translations here are not integer translations in that theorem.

A chart has coherent signed translation operators on V=F₂^d, square signs given by a quadratic form q, and commutator signs given by its alternating polar form B. It can carry precisely directions with q(h)=1 if all allowed edges are used. Ask only for a cover of directions, retaining chart identity, with **one marked commutator form B shared across all charts**. This does not ask the orientation signs to agree on overlapped edges.

For d≥1 the smallest size of such a bank, if its first chart q₀ is fixed, is

    d + 1 − α(q₀),

where α(q₀) is the largest dimension of a subspace on which q₀ is one on every nonzero vector (the zero subspace is allowed). Thus if only B is prescribed and the first chart may be chosen, the exact count is d−1 when B≠0 and d when B=0. For d=0 no cover is needed. In particular the unrestricted ceil(d/2) result can require a larger bank when the commutator must persist across cuts.

## Proof and construction

All other q_i with polar B have q_i=q₀+ℓ_i for linear forms ℓ_i. A direction is missed by the whole bank iff q₀(h)=0 and h∈K=intersection of the kernels of the ℓ_i. Therefore K must have dimension at most α(q₀). With m charts, dim K≥d−(m−1). Conversely choose a maximal-dimension anisotropic subspace K and let the additional charts correspond to a basis of its annihilator. Every nonzero direction in K is carried by q₀ and every direction outside K has some toggled square sign. The chart-existence part of the quaternionic result realizes every q_i in the bank.

Three independent vectors in an anisotropic subspace would have B=1 on every independent pair; bilinearity applied to x,y+z contradicts this. Thus α≤2. If B≠0, choose x,y with B(x,y)=1 and choose q₀(x)=q₀(y)=1 by adjusting a linear form; their plane is anisotropic. If B=0 then q₀ is linear, so a nonzero q₀ has α=1 and the zero form has α=0. An example where fixing the *first squares* costs extra: q₀=xy on a nondegenerate binary plane has no anisotropic plane and requires two charts, whereas the same polar form with q₀=x+y+xy takes one.

## A tensor is not the union of charts

For the diagonal translation on a tensor of signed operator charts, square signs multiply and commutator signs multiply. Over F₂ the resulting quadratic and polar forms are sums of the individual forms. Thus an even tensor of charts with common B has commuting lifts, regardless of how many individual charts anticommute. With two identical quaternionic charts, even their square signs disappear. This is an exact hostile test for interpreting a product contraction as preservation of each factor's return map. The product comparison on repeated-address edges also changes symmetry type: a product of an even number of skew signs is symmetric, not a tournament orientation. If instead one insists that the signed lifts themselves agree up to overall scalar after identifying charts, then even q cannot vary, so no bank gives a complete direction cover in d≥3 under that stronger requirement.

This is a finite distinction between shared polar data, local square data and the parity of a tensor's skew symmetry. It is analogous to [Deninger's marked return-map distinction](https://arxiv.org/html/2301.11643v1), not a proof of cancellation, descent, or a claim about what the released gate retains. The older [transitive-triple boundary span](https://github.com/eliottcassidy2000/math/blob/9a384e37eb1399be8e642ad358baf3d852979375/01-canon/theorems/THM-122-tt-boundary-span.md) suggests keeping the linear span of allowable corrections, not counting charts by support percentages. Here that span is exactly the annihilator of the maximum surviving anisotropic subspace.

Finite control: enumerate subspaces by starting at {0} and repeatedly adjoining a vector and its translate of the existing subspace. For each quadratic form compute its zero mask, then take the largest subgroup whose only overlap with that mask is zero. All forms through dimension 4 and every seventeenth coefficient mask in dimension 5 give 3,026 checks: 5 cases of α=0, 192 of α=1 and 2,829 of α=2. The proof does not rely on finite enumeration.
