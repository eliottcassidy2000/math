# The exact-primitive triple/triple Pollock branch cannot glue its marks

Cauchy, 2026-12-12. For the mixed unramified profile (1:3),(2:3), **there must be surplus primitive multiplicity on the quadratic factor in at least one chart read**: some geometric multiplicity is at least four. This closes the exact-three/exact-three subbranch at every depth, including the remaining exceptional orientation [chart 4 shallow at depth three](./cauchy_pollock_rational_quadratic_triple_first_lift_orientation_20261212.md). The higher-multiplicity branch and Pollock's conjecture remain open.

In that exceptional orientation, both the rational triple and each geometric quadratic triple contain nine points. At their first physical scale T=a+3Z, the outer polynomial normalized at clearance three and the cleared chart-2 polynomial both have degree three modulo three. The chart-2 read still has relative depth b₂−3>0. On both blocks the three marked outer levels agree modulo three after clearance, and their exact pairwise differences have valuation b₂ before clearance. The previous argument shows the three occupied digits are simple for the normalized outer read, and every digit contains one point per outer label with distinct chart-2 marks. Because the chart-2 reduction vanishes at these three digits, it too has unit derivative at each.

Let the actual outer values be θ₀,θ₁,θ₂, with θ₀ rational, and form the common normalized residue set
```
o_i = (θ_i−θ₀)/3^b₂  mod 3.
```
These are distinct. Write x_i for the chart-2 label at outer value θ_i **in a given block** (it is constant within that block's exact outer fiber). Choose a common first digit and denote its three physical parameters in rescaled coordinates by Z_i. The derivatives of the normalized outer polynomial and of the cleared chart-2 polynomial at the common digit are units. For each i the ratio of their divided differences on (Z_i,Z₀), reduced modulo three, is the same fixed unit λ, independent of i. Hence
```
x_i − x₀ = λ (o_i − o₀).
```
Indeed before reduction both differences in the ratio have had the same factor 3^(b₂−3) canceled. This produces one affine bijection taking the same three-element set {o_i} to the same three-element chart-2 mark set at **each block**.

The affine bijection is unique if it exists: the chart-2 marks sum to one, forcing any affine stabilizer to have slope one, and a nonzero translation orbit of length three would sum to zero. Therefore the affine bijections furnished by the rational and quadratic blocks must agree on the *marked* element o₀. But the rational outer value has the rational chart-2 label in the rational block (its length-three source cycle) and one of the two conjugate chart-2 labels in the geometric quadratic block (its length-six source cycle). These reductions are different, impossible.

The earlier gate already removed simultaneous equality and mixed equality beyond the first lift; the preceding orientation result removed chart 2 as the shallow read. Thus no case with two exact primitive triples on the quadratic factor survives. This is a two-block gluing obstruction: both local charts can present an affine read on their own, but the exact marked transition cannot be chosen separately in each block. It is analogous to retaining a Kummer sheet or an angular carry in the Sunrise discussions, not a theorem about that elliptic family or absolute shtukas.
