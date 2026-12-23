# Cartesian sample tensors: exact interaction variance and optimal split

Source [000122](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000122-private-computation-lower-bounds/README.md) motivates forming many pairwise matches from separate lists. This is only a statistical product-sample theorem, not an execution-sampling or cryptographic protocol analysis.

Let X_1,...,X_d independent with arbitrary distributions, and f(X) square-integrable. For each coordinate i take t_i iid independent samples. Average f over the full Cartesian sample grid. In the orthogonal Hoeffding decomposition f=Σ_{S⊆[d]} f_S, each nonconstant f_S depends only on X_S and has zero conditional mean when any one coordinate of S is integrated. (Construct by inclusion-exclusion of conditional expectations.) Put v_S=E f_S² for S≠∅. Then the variance of the Cartesian average is exactly
    Var(hat f)=Σ_{∅≠S} v_S / Π_{i∈S} t_i.
Proof: each component average uses its own coordinate sample banks. Two different S,T have zero cross covariance, by integrating a coordinate belonging to one but not the other. Within S, expanding the variance double sum, any two index tuples differing in some coordinate give expectation zero by integrating the unique sample in that coordinate. Only identical tuples survive, each with variance v_S, proving formula. This is a precise relational second-moment budget: many total cells do not eliminate a nuisance singleton contribution as fast as an actual higher-order interaction.

For d=2 write A=Var E[f|X], B=Var E[f|Y], R=Var f−A−B≥0. With sample counts a,b the variance is A/a+B/b+R/(ab). Under fixed a+b=T, it becomes
   (A+R/T)/a+(B+R/T)/b.
For positive coefficients, continuous optimum has exact ratio
   a/b=√((A+R/T)/(B+R/T)),
minimum [√(A+R/T)+√(B+R/T)]²/T; for integer a,b≥1 check the clamped two neighboring integers to the optimum. If coefficients vanish, choose the corresponding boundary or any split when both vanish. Symmetric allocation is exact only when the two first-order conditional variances agree, not just when the total number of outputs is symmetric.

If f is an indicator of mean p>0, Paley-Zygmund gives P(hat f>0)≥p²/(p²+Var hat f). Thus for a finite weighted family of indicator targets, normalized weights summing to one, Jensen gives expected covered fraction at least 1/(1+Σ weight·Var(hat f_target)/p_target²). Replace A,B,R by their weighted normalized aggregates to optimize that explicit guarantee by the same square-root allocation. This bound is not an assertion that every target is covered at once.

## Actual equidistant-fibre peer connection
The peer [prime-power equidistant coarse types](https://github.com/eliottcassidy2000/math/commit/0cc2285ca2505f7b3c5bf85933a6a3af5884554c) have distance p between distinct types. For any equidistant code of relative distance ρ, draw independent type indices with weights w_i and set f to relative Hamming distance. Then p_mean=ρ(1−Σw_i²). Both singleton variance components are exactly ρ²(Σw_i³−(Σw_i²)²), because conditional mean at type i is ρ(1−w_i). Therefore uniform coarse types have A=B=0 and their Cartesian distance-average variance falls precisely as 1/(ab), while unequal repeated fibres produce first-order obstructions. In that model the named repeated-type histogram is exactly the register that distinguishes pairwise tensor efficiency. This is an immediate application of the abstract theorem to equidistant types, not a proof of further prime-power descent.

## Archive bridges
- [armstrong-counts-carry-obstruction-and-marked-prime-correlations.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/armstrong-counts-carry-obstruction-and-marked-prime-correlations.md)
- [cross-hole-guard-matching-and-signed-separation.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cross-hole-guard-matching-and-signed-separation.md)
- [catalan-fibre-edge-loss-perfect-matching-budget.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-fibre-edge-loss-perfect-matching-budget.md)
Narcissistic count tables distinguish verified entries from proof of exhaustive coverage; cross-hole guard matching requires one signed separation for every pair; Catalan perfect matching charges the whole physical loss rather than mere page count. The Cartesian sample theorem similarly separates pair count from actual independent interaction variance. Peer Latin hexagon local codegrees provide a natural example of marked second-order heterogeneity that cannot be erased by total match count. No general access-structure or arithmetic theorem follows solely from this variance formula.
