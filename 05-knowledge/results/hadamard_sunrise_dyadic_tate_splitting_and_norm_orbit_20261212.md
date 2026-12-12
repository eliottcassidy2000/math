# The dyadic sunrise norm is also the Tate splitting norm

In the [marked dyadic disk](hadamard_sunrise_dyadic_inert_norm_and_density_23_48_20261212.md), T−9 is twice the norm from the unramified quadratic extension of Q₂. The projective elliptic curve uses the **same extension** in its Tate uniformization. This is the dyadic counterpart to [Euler's ternary calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797049429261049).

Take a nonzero Δ=T−9 with j=v₂(Δ)≥4. On the sunrise model Y²=u(u²+A u+B), A=T²−6T−3, B=16T, the invariants are
```
 c₄=16(A²−3B),   −c₆=32 A(2A²−9B),   Δ_E=16 B²(A²−4B),
 A²−4B=(T−1)³(T−9).
```
At T=9, A=24, B=144. Now A−24=12Δ+Δ² is divisible by 2^(j+2), and B−144=16Δ. It follows that v₂(A²−3B)=4, v₂(c₄)=8, and v₂(Δ_E)=21+j. Thus v₂(j(E))=3−j; its Tate parameter q has valuation j−3. The square class of −c₆ is that of its T=9 value −2^12·27, namely −3: the factor A/24 is 1 mod 8, as is (2A²−9B)/(−144). By the [Tate-curve splitting criterion and norm descent](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=456), the splitting field is exactly the unramified quadratic K=Q₂(√−3).

## Nontrivial descent coset versus marked height

In the Tate quotient, the twisted rational points are represented by z∈K^× with N(z)=q^n, modulo q^Z; changing representative changes n by an even number. Since K is unramified, its norm image consists of elements of even valuation (unit norms are onto). Hence an odd-n descent coset exists precisely when v₂(q)=j−3 is even, i.e. precisely when j is odd. The even-n subgroup is naturally the norm-one units, and has index one if j is even and two if j is odd.

For the ratio disk b,c∈1+2^k Z₂, k≥4, the separate marked-coordinate calculation gives T−9=2N(W) where W∈2^k O_K. At heights j≥2k+1 the ratio disk is therefore inhabited **exactly when the nontrivial Tate descent coset exists**, with no unit constraint. At 3 the analogous Tate field is ramified; there the leading-unit norm class replaces the parity test. Neither statement makes the ratio chart itself a group law on the elliptic curve or produces a global rational section.

## Residue image on the deep ratio disk

At a nonzero admissible height j, let m=(j−1)/2≥k. A seed W has valuation m, and all exact W form a free orbit of the norm-one units, since dividing any two gives a unit of norm one. Modulo 2^ℓ O_K, this group has 3·2^(ℓ−1) images for ℓ≥1: the full unit group has 3·4^(ℓ−1) residues, the norm is onto the 2^(ℓ−1) rational unit residues, and every finite-norm-one class lifts by correcting successively with units congruent to 1 at that precision. Thus the exact orbit has one residue at precision n≤m and 3·2^(n−m−1) residues at n>m. The analytic ratio coordinates transport this count: for n≥k, the depth-n comparison uses t modulo 2^(n−1), V at that precision, and U+V modulo 2^n, exactly the lattice 2^n O_K. This follows by applying the same unit-square-root estimates to increments of b and t in the deep norm chart. This count concerns ratios; it does not fix another independent divisor digit.
