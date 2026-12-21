# Explicit cutoff for the triangular finite-model parity law

The [eventual parity law](https://github.com/eliottcassidy2000/math/blob/000e8bb2433d2967783c72d94ce4a408ac067ae4/research/weil-triangular-local-model-exact-mixed-seam-and-order.md) holds at **every relation depth L≥24**. This is a certified cutoff, not necessarily the first such depth. It combines a short presentation on the actual named generators with the [exact mixed-walk replay](https://github.com/eliottcassidy2000/math/blob/805bb0ad17aeb7ca1c9ab23d7132d123061b1dbf/research/littlewood-triangular-local-model-exact-mixed-seam.md).

## The quotient threshold is at most 24

In the marked product H with names a=(t,τ₁), b=(r,ζ), use the following words as names for the factors:
```
T = a b a b a b^(-2)     // (t,1)
R = b^3                 // (r,1)
U = a b a b^(-1)        // (1,τ_(1+ζ))
V = b^(-2)              // (1,ζ)
```
The basis U,VUV⁻¹ spans the Eisenstein lattice because 1+ζ is a unit. Present the dihedral factor by R² and RTR⁻¹T; present the triangle by V³, UVUVUV⁻², and [U,VUV⁻¹]. The triangle relators put the three rotations of U into the abelian lattice with product one, and V cyclically permutes them. Impose the four cross commutators between {T,R} and {U,V}. These substitutions have length at most 24 on a,b (longest is [U,VUV⁻¹]). Finally impose b=RV and a=TVU⁻¹V⁻¹. These identities, of length at most 16, recover the named generators. Hence any marked model agreeing through 24 is a quotient of H: map the factor presentation onto it by the displayed words. By the center arguments in the linked local-model work, the quotient splits. At L≥24 the dihedral rotation still has order ≥L−5, and the triangular phase survives since [U,V] is a nonidentity word of length 12.

## Bound the eventual calculation at L=256

As in the exact replay, a minimizer has a=m−L in [−5,1] and b=h−L in [−6,1]. Use δ=h−2y≥0 after reflection. At L≥256 the proposed choices from the eventual proof pass the five tests there by direct substitution; the estimates below also verify that those tests apply to those choices. The odd candidate is smaller than the even benchmark expression (3/2)(L−5)[3(L−4)²+4] for L≥256, as seen by expansion. Therefore for either parity the benchmark upper bound and m≥L−5,h≥L−6 give δ²≤12L−56. For L≥256 this implies δ≤h/4, since (L−6)²≥16(12L−56).

In this region 3h/8≤y≤h/2 and |m−h|≤7. Start at the normalized comparison point d=h, y=h/2 for the mixed four-step formula. Each of the four nonminimal associates has cost, before the four b letters, at least 3h at that point. Moving d to m and y to the actual digit changes this by at most 3·7+6·(δ/2)≤21+3h/4, by the three absolute-value forms. Hence these four cannot enter the budget L. For the other two associates, direct signs (y>7 and h−y>7) give h+|m−h| exactly before the four b letters. The same estimate at d=0 leaves the central pure pair with h+δ and excludes the other four. The two-letter and zero-letter tests are as in the eventual proof: for two b letters the mixed candidate has |A−B| in {h,y,h−y}, of which only h can equal m; neither zero nor two b letters give further pure relations in this region. This establishes the five tests quantitatively, with no unspecified error term.

The smallest admissible δ in every winning comparison satisfies δ≤3: at fixed h use the least nonnegative δ of parity h with h+δ+4>L, and the five tests show that decreasing to it preserves admissibility. The polynomial without the factor 3/2 has coefficients
```
(L+a)(3(L+b)^2+δ^2)
= 3L^3 + 3(a+2b)L^2 + (3b^2+6ab+δ^2)L + a(3b^2+δ^2).
```
The differences in linear and constant coefficients are at most 594 and 1170 in absolute value respectively. Thus a one-unit difference in a+2b dominates for L≥256 since 3L²>594L+1170. The even score tie has exact order gap 3L+12 and the odd score has a unique minimum, as in the eventual proof.

## Remaining finite bridge

Run the linked exact quotient test for **L=24 through 255**, with the same parity assertions. The longest defining relator has length at most 24 and 3(L−6)/2>L throughout this bridge, so its assumptions hold at every tested depth. The formulas are therefore unconditional in the marked model for L≥24, with no appeal to a growing empirical range. This does not encode halting for ordinary finite-table automorphism towers.
