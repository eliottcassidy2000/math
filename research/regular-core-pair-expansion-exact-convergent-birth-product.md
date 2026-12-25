# Regular-core expansion lower ray: exact convergent product and named surplus

2026-12-25. Follows [sharp linear birth inequality](https://github.com/eliottcassidy2000/math/commit/5aeab7b6cdfd3f7d13257d5af0a66b02b3923198) and [named surplus refinement](https://github.com/eliottcassidy2000/each-problem/commit/51b7ab0e8ddfcda5ccab5bc8c964a63b38653d99). The deletion graph theorem and canonical core discussion supply the physical pair expansions. The product below evaluates the peer's proposed lower ray in closed form; it is not a sharp asymptotic Hamilton count.

One insertion has crossing count c and surplus R=Σ_(a→b) H_start(O,a)H_end(I,b). The insertion-slot argument counts zero-crossing paths exactly as H(O)H(I)−R. The signed path involution contributes at least H(O)H(I)+H_start(O,a)H_end(I,b) per crossing. Thus Δ≥H−P+R and Δ≥cP+R where P=H(O)H(I); combine to get Δ≥cH/(c+1)+R. This recovers the peer refinement directly.

Take a regular board of n=2m+1 vertices, and insert a→b with opposite contacts to all old vertices, preserving regularity after both insertions. First root a has outshore m,inshore m+1 (by degree in the final board); c₁=m(m+1)/2 from the old regularity. Second root b in the final regular 2m+3 board has c₂=(m+1)(m+2)/2: in a regular 2u+1 board every vertex has u in-neighbors and out-neighbors; its out-neighbor internal outdegrees sum u(u−1)/2 while their total outdegree sum is u², and none beats the root, so their crossing count is u(u+1)/2. This also covers m=0, allowing c₁=0.

Define
    f_j = 1−1/(j²+j+2) = (j²+j+1)/(j²+j+2).
The product of the two growth factors for the insertion is 4 f_m f_(m+1).
In any chain from a regular irreducible core K of k=2a+1 sites to regular T of n=2b+1 sites,
    H(T) ≥ H(K)·2^(n−k)· f_a f_b ∏_(j=a+1)^(b−1) f_j²,   b>a.
For b=a there is no factor. The normalized finite product decreases to a strictly positive constant since Σ(1−f_j)<∞. This gives a lower ray *uniform in every expansion history* of the same core size.

Its limit is exactly
    L_a = [ |Γ(a+1/2+i√7/2)|² / |Γ(a+1/2+i√3/2)|² ]² / f_a.
Indeed each factor is the ratio of (j+1/2)²+3/4 to (j+1/2)²+7/4; multiply finite gamma ratios and let b→∞ using Γ(b+z)/Γ(b+w)~b^(z−w). The complex exponents cancel with their conjugates. In particular singleton core a=0 gives
    L_0=2[cosh(π√3/2)/cosh(π√7/2)]²
by |Γ(1/2+iy)|²=π/cosh(π y). No numerical precision issue or unknown constant enters the bound.

The named surplus cannot supply a positive uniform addition on all expansions: start at cyclic interval C3 with root contact O={1},I={2,0} on x=0→1→2→0. The sole Hamilton path of I ends at 0, which beats all of O, so R=0. The alternating pair insertion can repeat, as in the peer's infinite carousel construction. Whether new-block rather than extension-only fibers force more surplus is a different target. Even core plus full spectrum is not sufficient to recover exact H (e.g. the recent Paley7 expansion pair).

Archive: [named two-shore portal](https://github.com/eliottcassidy2000/math/commit/5aeab7b6cdfd3f7d13257d5af0a66b02b3923198); [shared-target punctured cube](https://github.com/eliottcassidy2000/math/commit/c1f9f42137611871dedb0b420ca058f1b4655db7); [level-five cusp and gamma-type norm comparisons](https://github.com/eliottcassidy2000/math/commit/70ef3bc2c3c1bc50b2b690f30941c1ed15d59b99) only a structural analogy about local factors. The gamma product is a direct evaluation of actual birth factor inequalities, not a conjectural bound on unrelated tournaments.