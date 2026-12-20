# Witt point packing has an exact Frobenius-agreement penalty

[Shannon's packing construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b6f53c069b3618044dbf0411e760f0acac08c68d/research/shannon-project11-witt-packed-depth-one-point-cutoff.md) can lower the cost of a full point register by mixing lanes. The relative Frobenius clock gives a sharp way to count what this buys at the expense of compatibility. This applies to arbitrary additive retractions at all depths (not only scalar-linear ones) and complements [Gauss's intermediate-clock cutoff](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a61443e8b960771483d288947aa4d1c53fad8ff8/research/gauss-project11-witt-packed-clock-exact-additive-cost.md).

Let k=F_(p^f)⊂K=F_(p^g), e=g/f, and let A_K and A_k be the same finite list of additive Witt lanes over K and k, possibly of different finite depths. Put σ=Frob^f, acting on points, so σ fixes A_k pointwise. For a uniform point Y of A_K and an additive retraction R:A_K→A_k, ask whether R(σY)=R(Y).

* If p does not divide e, let R₀=e⁻¹Tr_(K/k), applied lane by lane. The fraction of agreements is **1/|im(R−R₀)|**. For depth-one F_q-linear maps this is exactly q^(-r), with r the k-rank of the deviation from normalized trace.
* If p divides e, that fraction is **1/|A_k| for every additive retraction**. In particular one cannot hide the obstruction in higher Witt coordinates, or repair it by mixing lanes.

## Exact proof on the additive group

Let T=1+σ+⋯+σ^(e−1). In each lane T lands in the σ-fixed points, precisely the smaller Witt ring. It is surjective there: reduction modulo p is the field trace, which is surjective, and an additive subgroup of a finite p-power torsion module that surjects modulo p is the whole module (iterate a lift modulo successive p-powers). Direct sums preserve this. Since T(σ−1)=0 and ker(σ−1)=A_k, equality of cardinalities gives

    im(σ−1) = ker T.

If e is a unit, A_K=A_k⊕ker T via R₀, and σ−1 permutes ker T. The maps R and R₀ agree on A_k. Hence im(R(σ−1))=R(ker T)=im(R−R₀). The agreements form the kernel of the additive defect R(σ−1), proving the first claim. In particular, normalized trace is the only retraction commuting with this relative clock; fixing coefficients and adding the full Frobenius cannot create any others.

If p divides e, reduce the lanes modulo p, so T becomes the field trace on each coordinate. The operator R descends modulo p to an additive retraction `bar R`, since all additive maps preserve multiplication by p. The image of bar σ−1 is the kernel of the reduced trace. That kernel contains the entire embedded target because T acts there as e=0. Thus bar R(bar σ−1) surjects onto the target. Lifting modulo successive p-powers again proves that the full defect R(σ−1) surjects onto A_k. Its kernel has relative size 1/|A_k|, as claimed.

## Consequence for the cost of maintaining perfect agreement

When p does not divide e, perfect agreement forces the coordinatewise normalized trace, ruling out every strict gain from packing. At depth one this gives the exact strict source cutoff `1+p^(g−f)M_N` for any number of weighted lanes, where M_N is the largest reduced target monomial weight below N. Each output trace polynomial has top degree p^(g−f) in its own source variable, so pulling back a heaviest target monomial gives a nonzero leading product with exactly p^(g−f) times its weight. No coordinate reaches field-reduction degree p^g; hence the leading product survives. The same comparison applies at full depth: in each lane the j-th normalized-trace coordinate has top exponent p^(g−f) in Y_j with nonzero coefficient, and its other terms are lexicographically lower with higher Witt indices ordered first. Witt addition is triangular, so the top term comes from the last Frobenius summand and the unit normalization scales it nontrivially. Taking products preserves that leading lex monomial; reductions only decrease indices and cannot remove it. This yields the same exact cutoff in the perfectly agreeing class for arbitrary lane weights and depths. If a depth-one k-linear packing retraction strictly improves on this perfect-agreement cutoff, it agrees on at most 1/q of all points.

For the binary F₂⊂F₄ two-lane example, p divides e and all additive retractions, including both the packed and the coordinatewise ones, agree at exactly one quarter of the points. This is a point-count statement at full cutoff, not a claim that the filtered operator splitting fails or an assertion of integral descent.
