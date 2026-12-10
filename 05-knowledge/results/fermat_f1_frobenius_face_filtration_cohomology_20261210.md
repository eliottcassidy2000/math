# Arbitrary face-filtration restriction maps as Frobenius on an F₁ chart

December 10, 2026. The [prime-by-face hole counts](fermat_f1_prime_face_frobenius_lifetimes_20261210.md) track basis elements. [Gauss's marked gluing construction](https://github.com/eliottcassidy2000/math/commit/742928da78afebe70769ac713b10e85bae549092) identifies a degree-zero Čech complex of missing labels with a simplicial cochain complex. Combining these observations does more than identify the groups: a single torsion-free affine monoid realizes the restriction maps of any finite decreasing simplicial filtration as successive Frobenius maps on the normalization quotient's local cohomology.

This was developed concurrently with [Gauss's phase-marked lifetime model](https://github.com/eliottcassidy2000/math/commit/19128c816355ef2589364ba64ae0cb574a61ba2b). The additional points here are a torsion-free lattice realization, the maps in all transverse multidegrees, and two filtrations with identical scalar survival counts but different Frobenius ranks.

## The affine chart

Fix a prime $p$ and a finite filtration $\Delta_0\supseteq\cdots\supseteq\Delta_{a-1}$ of proper simplicial complexes on $r$ named vertices. Append the void complex $\Delta_a$ (having no faces, not even the empty face). Let $I_v\subseteq\mathbb N^r$ be the upward set of exponents whose supports are not in $\Delta_v$. Then $I_0\subseteq\cdots\subseteq I_a=\mathbb N^r$. Put $m=p^a$ and let $\nu(j)=\min(v_p(j),a)$ on $\mathbb Z/m$, with $\nu(0)=a$. Define
$$
 S=\{(b,n)\in\mathbb N^{r+1}: b\in I_{\nu(n\bmod m)}\}.
$$
If two labels are added, the valuation of their sum is no smaller than the lesser starting valuation. The upward condition lets the sum of transverse exponents pass the test at that lesser valuation, hence at the new valuation as well. The coordinate steps $(e_i,0)$ and $(0,m)$ lie in $S$. For each nonzero residue $j$ adjoin the pairs $(b,j)$ with $b$ minimal in its nonempty upward set. These finitely many elements and the steps generate $S$. Subtracting the transverse coordinates of a generator in residue 1 shows that the generated lattice is $\mathbb Z^{r+1}$; the cone is the orthant. Thus $\bar S=\mathbb N^{r+1}$ and the chart is torsion-free despite its finite carry labels.

Work over $k=\mathbb F_p$. Put $R=k[x_1,\ldots,x_r]$ for the transverse steps and $D=k[\bar S]/k[S]$ for the additive Frobenius-stable quotient. In each nonnegative last-coordinate degree $n$, the $R$-module $D_n$ is exactly the Stanley–Reisner ring of $\Delta_{\nu(n\bmod m)}$ as an $R$-module. Frobenius sends last degree $n$ to $pn$ and its valuation label $v<a$ to $v+1$. On this module it sends transverse monomials to their $p$th powers followed by the quotient for the smaller complex.

## The maps, not just the dimensions

Use the augmented Čech complex for the transverse ideal $\mathfrak m=(x_1,\ldots,x_r)$, with its term for a set $J$ of inverted variables in cohomological degree $|J|$. In transverse degree zero and last degree $n$ its $J$-summand is $k$ exactly when $J$ is a face of $\Delta_v$. All surviving face maps act as identity before the usual incidence signs. This is the degree-zero case of the [Hochster formula](https://sites.math.duke.edu/~ezra/CMmonomialIdeals/cmMonomialIdeals.pdf). On these terms Frobenius fixes the indicated scalar and sends the term to zero if that face has disappeared in $\Delta_{v+1}$. Thus the cochain map is literally restriction from the larger complex to the smaller. In particular, starting at last degree 1, the maps
$$
 \bigl(H^i_{\mathfrak m}(D)_{(0,p^v)}\bigr)_{v=0}^{a}
 \quad\text{are}\quad
 \widetilde H^{\,i-1}(\Delta_0;k)\longrightarrow
 \widetilde H^{\,i-1}(\Delta_1;k)\longrightarrow\cdots\longrightarrow 0,
$$
with every arrow induced by the displayed inclusion in the opposite direction. Over a larger field of characteristic $p$, apply the field's Frobenius to coefficients as well.

In fact the same termwise description gives the map in every transverse multidegree. If $\alpha$ has negative support $N$ and positive support $P$, its summand at $J$ is nonzero exactly when $N\subseteq J$ and $J\cup P\in\Delta_v$. Exponents outside $J$ must be nonnegative, and a sufficiently large denominator-clearing shift inside $J$ tests exactly $J\cup P$. Under Frobenius the signs and supports of $\alpha$ do not change, so the map is again restriction on these terms. In particular, for $P=\varnothing$ it is the restriction on reduced cohomology of $\operatorname{link}_{\Delta_v} N$, with the corresponding shift by $|N|+1$. An absent $N$ gives the zero complex. For nonempty $P$ the resulting simplicial complex on the remaining vertices is either void or a cone with any vertex of $P$ as apex, so contributes no cohomology.

## Identical counts, different Frobenius ranks

Use $a=2$. On six vertices let $X$ be the disjoint union of a filled triangle on vertices 1,2,3 and the boundary of a different triangle on 4,5,6. Compare the filtrations
$$
 X\supseteq Y_{\mathrm{filled}}\supseteq\varnothing,\qquad
 X\supseteq Y_{\mathrm{open}}\supseteq\varnothing,
$$
where each $Y$ is the boundary of the corresponding triangle. The two $Y$ are abstractly isomorphic circles. Consequently both monoids have identical hole Hilbert series in total transverse degree and in last degree separately, and the numbers of monomial holes surviving any number of Frobenius steps also agree at each pair of degrees. Indeed a monomial survives exactly when its unchanged transverse support remains a face of the target complex, which is a subcomplex of the source; the count by total degree depends only on the target face numbers.

Yet on $H^2_{\mathfrak m}(D)$ in transverse degree zero and starting at last degree 1, the first Frobenius has rank zero for $Y_{\mathrm{filled}}$ and rank one for $Y_{\mathrm{open}}$. In the former, restriction factors through the filled triangle, whose first cohomology vanishes. In the latter it is the projection onto the only nonzero first cohomology summand, an isomorphism. The second Frobenius kills both. Thus fixing every scalar count of hole lifetimes and every individual degree-zero Betti number does not determine the gluing map. This is a monoid test chart; it neither identifies the local cohomology with an Artin carrier nor asserts survival on Habiro.
