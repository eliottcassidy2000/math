# The released Roth head recursion cannot always supply the witness

The newly identified [common integral head matrix](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2ed17308aafbdc23fd2ce9b1b6adc87eb7772efd/research/roth-terminal-head-sector-integral-admissibility-matrix.md) has a structural zero-evaluation region, over Q and over every prime where F(1,0) is a unit. This is not a rank defect caused by bad reduction.

**In the original inputs** use the allowed endpoint s=0 and positive λ, with (τ_X,τ_Y,τ_Z)=(λ, λ,(d−κ)λ), where 0≤κ<2d/3. The head-only *recursion* has identically zero evaluation at (x,y,F(x,y)). This assertion does not identify the intersection of the full Witt recursion with the head polynomial subring.

Sources: [M10391, factor stages and actual parameters](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10391.lean#L35-L68); [M56484, recursive intersection](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L78-L101); [M75506, graph specialization](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L99-L116).

## Proof

Normalize weights by λ. Set z=d−κ, g=3h. Work over any field with leading coefficient c=F(1,0)≠0, with homogeneous F of degree d. Let R=k[X,Y,Z]/(Z−F(X,Y)), which is k[X,Y] after substituting Z=F. Use the c-monic division in X over k[Y,Z]: the remainder has X exponent below d, and division does not increase weighted degree for (1,1,z). Indeed, the replacement for Xᵈ uses terms XⁱY^{d−i} of weight d and the term Z of weight z≤d. In the remainder basis Yᵐ-multiplication simply shifts Y exponents, and removing it subtracts exactly m from weight. Ordinary degree cutoffs and the bounded multiplier spaces can be dropped in proving this vanishing.

The first-stage image in R is in (Yᴷ), since the graph relations vanish and the other branch is the factor 1. The first cutoff is K+e−κ(t₀−1) < K by the explicit premise e+1+4(d+2)/k ≤ κ(t₀−1). Every nonzero element in (Yᴷ) has remainder weight ≥K. Consequently the old null space maps to zero. This also covers K=0, when the first window has negative weight.

At stage two the branches force membership in (Xᵍ)∩(Yᵍ)=(XᵍYᵍ) in R=k[X,Y]. Its allowed remainder weight is at most 4h. If nonzero, divide out Yᵍ in the remainder basis to obtain a nonzero H∈(Xᵍ) of weight at most h. Substitution of Z=F gives degree at most (d/z)h: a monomial of weight i+j+zℓ has substituted degree at most i+j+dℓ≤(d/z)(i+j+zℓ). But d h/z<3h=g, impossible for a nonzero multiple of Xᵍ. Thus both stages vanish on the entire graph, not merely at the integer evaluation.

## A discrete strengthening and endpoint

Every nonzero second-stage remainder must contain, *after removing the named Yᵍ*, some monomial XⁱYʲZ^ℓ with i+dℓ≥g: otherwise after substitution the degree in X is below g. In the remainder basis 0≤i<d. Writing g=qd+r with 0≤r<d, the least cost of such a monomial gives the necessary second cutoff

  γ₁/λ ≥ g + min(q z+r, (q+1)z)  (if r=0 use qz).

This is a support lower bound, not sufficiency: other coefficients can cancel or enforce extra expense. At κ=2d/3, the argument still excludes a head witness when F(0,1)≠0. Equality in the substituted degree bound forces the divided remainder to consist only of Z^{g/d} (and this is impossible unless d|g); its substitution is not divisible by X when F(0,1)≠0. Thus the field-descent result and the fixed-matrix construction must be combined with higher-slot operations or with a different integral chart; CRT cannot repair this zero row.

## Archive routes

[Marked exponent staircase](https://github.com/eliottcassidy2000/translations/commit/c88b31a98d24f18a5fdb5234680259f8a0c1acf6) suggests weighted division, [monomial dual certificates](https://github.com/eliottcassidy2000/abstract-structures/commit/5908a735cfcf80366c1e83eeb370fe9b9fcf20d9) suggest keeping the forced monomial exponent, and [Hofstadter two-sided first-return gates](https://github.com/eliottcassidy2000/each-problem/commit/f95c2b973c311d6ebda18c1847e9925f4215d043) suggest separating the early cutoff from the second return. [Signed matching first return](https://github.com/eliottcassidy2000/absolute-shtuka/blob/63c1438ffed6321043c722941ee4dc3032d86239/notes/project11-first-return-box-mixed-characteristic-matching-cost.md) is complementary: when the support condition passes, the marked coefficient can still cancel. The [cubic-surface marking index at 27](https://github.com/eliottcassidy2000/numerology/commit/c80590a00082225158f377be9e97ce57cd39a698) is an independent echo, not an implication.
