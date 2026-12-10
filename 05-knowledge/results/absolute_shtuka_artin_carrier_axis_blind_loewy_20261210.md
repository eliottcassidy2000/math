# Every single linear axis can miss the joint Loewy depth of an Artin carrier

December 10, 2026. Extends the [all-depth carrier ranks](absolute_shtuka_artin_minimal_carrier_every_depth_20261210.md) and [subgroup/composition comparisons](https://github.com/eliottcassidy2000/math/commit/3dc401fb513100afec4447d75abae6e70ace47b6). The exact Jordan profile is independent of the chosen linear direction, even for directions that do not come from a cyclic subgroup. Nevertheless the joint radical filtration sees strictly more. At depth two for \(C_3^2\), the rank-ten carrier and \(k\oplus k[C_3^2]\) have identical Jordan forms for **every** nonzero linear combination of the generator differences, but joint Loewy lengths four and five.

Let \(G=(C_p)^r\), \(k=\mathbf F_p\), \(R=kG=k[X_1,\dots,X_r]/(X_1^p,\dots,X_r^p)\), and \(\mathfrak m=(X_1,\dots,X_r)\). Let \(C_n=\Omega^{-n}k\) be the minimal degree-\(n\) carrier and \(c_n=\dim_k C_n\). By Loewy length of a nonzero module \(V\) mean the least \(b\) with \(\mathfrak m^b V=0\). The assertions below concern the finite coefficient modules, not their images in the Habiro category.

## All linear subspaces, not only subgroup restrictions

Extend scalars to any field \(k'\supset k\). For \(s\) independent linear forms \(L_1,\dots,L_s\) in the \(X_i\), set \(R_s=k'[L_1,\dots,L_s]\) inside \(R_{k'}\). It is a truncated polynomial algebra on \(s\) variables, and \(R_{k'}\) is free of rank \(p^{r-s}\) over it: complete the forms to a linear basis, which preserves the truncated relations in characteristic \(p\).

Restrict the finite injective coresolution of \(k'\) from \(R_{k'}\) to \(R_s\). Its free terms stay free, so the restricted \(C_n\) is stably the \(n\)-th \(R_s\)-cosyzygy of \(k'\). By finite module cancellation the actual restriction is
\[
 C_n^{(s)}\oplus R_s^{\oplus(c_n^{(r)}-c_n^{(s)})/p^s},
\]
where superscripts indicate the rank of the truncated ring. This uses no claim that the subalgebra inclusion is a Hopf map, hence is genuinely more than subgroup restriction. In particular for each nonzero linear form \(L\), multiplication by \(L\) on \(C_n\) has one Jordan block of length 1 for even \(n\) or \(p-1\) for odd \(n\), and all remaining blocks have length \(p\). This is just the cyclic two-periodic resolution after dropping free blocks.

## Exact joint depth, and the invisible extra layer

For \(r\ge2,\ n\ge1\), the Loewy length of \(C_n\) is exactly \(r(p-1)\), independent of \(n\). Set \(S=r(p-1)\). By duality it suffices to work with \(\Omega^n k\), the image of \(d_n:P_n\to P_{n-1}\) in the minimal tensor product of cyclic resolutions (the inversion giving the dual action preserves every \(\mathfrak m\)-power). The image lies in \(\mathfrak m P_{n-1}\), so \(\mathfrak m^S\Omega^n k=0\) because \(\mathfrak m^{S+1}=0\).

For the opposite inequality choose a basis tuple \(\alpha\) of degree \(n\) having an odd coordinate \(\alpha_i\); with \(r\ge2\) one can always take \((1,n-1,0,\ldots)\). The entry of \(d_n e_\alpha\) in the row \(\alpha-e_i\) is exactly \(\pm X_i\). Multiply by \(X_i^{p-2}\prod_{j\ne i}X_j^{p-1}\in\mathfrak m^{S-1}\). In that coordinate the result is, up to sign, the nonzero socle monomial \(\prod_j X_j^{p-1}\). No other summand in that column lands in the same row. Thus \(\mathfrak m^{S-1}\Omega^n k\ne0\), proving the exact length. For \(r=1\) the lengths are instead the two alternating cyclic block lengths above.

In every even degree \(n\ge2\) one has \(c_n\equiv1\bmod q\), \(q=p^r\), from the dimension recurrence. If \(c_n>1\), compare with \(V=k\oplus R^{(c_n-1)/q}\) of the same dimension. The two have identical single-linear-axis Jordan forms over every extension of \(k\), by the preceding calculation and linear-coordinate freeness of \(R\). But \(V\) has Loewy length \(S+1\), because it contains a full regular factor. For example \(r=2,p=3,n=2\) gives \(c_n=10\); on every axis the common partition is \((3,3,3,1)\), while \(C_2\) cannot see the degree-four socle monomial that a regular factor retains. Thus a complete scan of the individual linear axes is strictly weaker than a joint radical test even before analytic pullback.
