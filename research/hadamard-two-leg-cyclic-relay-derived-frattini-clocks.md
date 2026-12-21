# Derived and Frattini clocks for a positive two-leg relay cycle

Retain the [two-leg notation](https://github.com/eliottcassidy2000/math/blob/ce72daaab5b1cfa4598df5809d28fa2fc876ddd0/research/hadamard-two-leg-cyclic-relay-lower-central-series.md): odd p, long height a>b, d=a−b, and U_x,L_y,D_z the upper, lower and reciprocal diagonal ideals at the indicated p-adic depths. Both directions of shear generate G=L₀D_dU_d. An exponent at least the relevant modulus means the group is trivial. Put G^(0)=G and Φ^0(G)=G.

## Derived series

Define B_n=(2^(n+2)−(−1)^n−3)/6 and C_n=(2^(n+1)+(−1)^n)/3. Then
    G^(n) = L_(d B_n) D_(d C_n) U_(d(B_n+1)).
The derived length is the first n such that d C_n≥a. It grows logarithmically with b/d, unlike the linear lower-central class.

Here is the general recurrence before truncation. For an LDU subgroup with depths (upper α, lower β, diagonal δ) as in this series, δ≤α+β. In its derived group the upper and lower depths become α+δ and β+δ, and the diagonal depth becomes α+β. The upper bound follows by reducing the three generator-generator commutators modulo these slot ideals. Specifically diagonal conjugation multiplies a shear parameter by v² or v⁻²; opposite shears have diagonal change at α+β, upper change at 2α+β and lower change at α+2β. These depths also ensure the proposed recipient LDU subgroup is normal in the old one: commuting its diagonal generators with either old shear gives an off-diagonal depth at least α+δ or β+δ, commuting its shears with old opposite shears gives diagonal depth at least α+β, and same directions commute. For equality, an exact-depth old diagonal yields both new full off-diagonal ideals (2 is a unit). A pair of opposite shears of exact depths α,β has a pivot unit of exact depth α+β when that survives, and its deeper triangular factors can be stripped. This realizes the whole principal diagonal ideal by cyclicity of principal units.

Thus in units of d, β becomes B_n+C_n, and δ becomes 1+2B_n, with initial B₀=0,C₀=1. The formulas solve these recurrences. Since C_n equals B_n+1 for even n and B_n for odd n, if the triangular slots are still present the diagonal used above also survives. Once β reaches b the triangular slots both vanish; a remaining diagonal is abelian and the next step is trivial, consistent with the same formulas. This verifies truncation and the stopping test.

## Iterated Frattini subgroups

For n≥1,
    Φ^n(G) = L_n D_(d+n−1) U_(d+n).
Thus the Frattini length is exactly b+1. For LDU depths α,β,δ in this recurrence, the derived calculation just used (or its commutator proof directly) puts the new diagonal at α+β while the triangular depths cost at least one digit. Taking p-th powers supplies depths α+1,β+1,δ+1 on the pure generators. For the upper bound on every p-th power, write it as (1+X)^p. Intermediate binomial coefficients are divisible by p. The final term X^p has off-diagonal valuation at least α+1 or β+1: a path of odd length p≥3 includes a positive-cost self-step or a pair of opposite arcs, besides the required off-diagonal step. A diagonal path of odd length includes a self-step; it either stays at that vertex or includes a positive-cost opposite pair, giving at least δ+1. Thus a p-th power lies in the same deeper slot ideals after pivoting; the pivot correction from opposing off-diagonal entries cannot decrease these bounds. The Frattini step has new diagonal depth min(δ+1,α+β), and triangular depths α+1,β+1, with cyclicity giving equality. Starting at (d,0,d) gives the displayed law. After the triangular slots vanish it is just the power filtration of the remaining cyclic diagonal.

For example (a,b)=(5,4) has lower-central class eight, derived length three, and Frattini length five. These are distinct clocks in the same finite relay group, not statements about when its ordinary automorphism tower becomes complete.
