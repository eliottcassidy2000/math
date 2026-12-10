# A moving glue module beats the half-dimensional invariant ceiling

December 10, 2026. The [multi-depth parity detector](absolute_artin_extraspecial_binomial_central_displacement_20261210.md) has at most half its dimension in common fixed residues, and reaches that exact maximum. Nevertheless that ceiling is **not** an upper bound for central displacement at sharp total rank. A single non-invariant glue direction already crosses it.

For plus-type extraspecial \(G\) with \(2n\) elementary generator axes, \(n\ge1\), there is an integral extension \(E\twoheadrightarrow\mathbb Z_2\) of sharp total rank \(2^{2n}+2n-1+2^n\), split on every proper subgroup and nonsplit modulo 2, in which the center has mod-2 displacement rank
\[
                          \boxed{2^{n-1}+1}.
\]
In particular the rank-seven \(D_8\) extension can have two independent central displacement directions, although a standalone detector at the rational minimum only has one common fixed residue. This is a construction, not a maximality assertion for non-invariant glues.

## Pick a source and route its neighbors into safe rows

Use the parity lattice \(L\) from the multi-depth construction. In its binary basis every live translation or sign arrow goes from the nonfixed parity class to the fixed parity class. Pick a single source basis residue \(u=e_S\) in the nonfixed parity class. For each coordinate \(i\) let \(A_i\) be the generator whose difference sends \(u\) to \(v_i=e_{S\triangle\{i\}}\), and let \(B_i\) be the opposite generator (translation instead of sign or vice versa). The \(v_i\) are distinct fixed sink residues. Crucially, for **every** \(l\in L/2L\),
\[
            \text{the coefficient of }v_i
                    \text{ in }(B_i-1)l\text{ is zero}.
\]
Indeed the opposite generator can only land on the opposite membership status of coordinate \(i\): a translation arrow adds \(i\), a sign arrow drops it. The marked incoming arrow was of type \(A_i\).

Let \(U\) consist of the full \(2^{n-1}\)-dimensional fixed sink space plus \(u\). It is a residual \(G\)-submodule with just the marked source-to-neighbor arrows.

In the sharp rank-\((2^{2n}+2n-1)\) coarse extension \(E_0\), use the first-nonzero-character blocks in the axis order
\[
 B_1,\ldots,B_n,\ A_1,\ldots,A_n.
\]
Use its discrepancy subspace \(V=2B_{\rm ambient}/2E_0\), containing every coarse action difference. Map \(v_i\) to the invariant row-\(i\) unit \(w_i\in V\) with augmentation zero (take twice the sign coordinate for the character supported on \(B_i\)). Map all other sink basis vectors into the [protected invariant subspace](absolute_artin_three_generator_universal_first_dyadic_glue_20261210.md) projecting injectively modulo \(V\). It has enough dimensions \(K_{2n}\ge2^{n-1}-n\) even at \(n=1\).

Map the source \(u\) to an augmentation-zero vector \(w_{\rm src}\) with two selected sign coordinates in each block \(i\le n\): choose the characters \(B_i^*\) and \(B_i^*+A_i^*\), both with \(x=1\) and all invariant \(u\)-coordinates zero. Both characters are in block \(i\), so the lattice parity relations hold. The sum of their action differences is precisely the row-\(i\) functional \(A_i^*\). Thus \(D_{A_i}w_{\rm src}=w_i\) and \(D_{B_i}w_{\rm src}=0\) in the binary coarse space. This defines a \(G\)-equivariant map \(f:U\to E_0/2E_0\). It is injective: the source is non-invariant, the protected sinks are independent off \(V\), and the designated neighbor sinks are distinct rows in \(V\). Moreover \(f(U)\cap V\) is exactly the span of the \(w_i\)'s: any combination containing the source has a nonzero coboundary, whereas \(V\) is invariant.

## Glue all these directions, not just the fixed ones

In \(E_0\oplus L\) adjoin the half-vectors lifting the graph of \(f\), with augmentation zero on the added vectors. Stability is exactly the equivariance just proved. All proper subgroup frames survive from \(E_0\). The center acts by \(+1\) on \(E_0\) and \(-1\) on \(L\), hence each half-vector gives a detector-only central difference, independent for a basis of \(U\), because the graph of the injective \(f\) has no nonzero detector-only vector. The center is trivial mod 2 on all unglued representatives. Thus its displacement rank is exactly \(\dim U=2^{n-1}+1\), and any residual fixed frame must first belong to the unglued coset.

For its representative \((e,l)\), the residual difference at each generator must be a graph relation. The coarse difference is in \(V\), so only the \(n\) neighbor relations can be spent. At generator \(B_i\), the detector coefficient of \(v_i\) is zero by the opposite-arrow property; consequently the coarse row \(i\) of its difference is zero. At \(A_i\), any allowed relation is in the first \(n\) rows, so the coarse diagonal row \(n+i\) is zero. In the first-nonzero block extension, the sum of exactly these diagonal entries is the augmentation modulo 2: at generator index \(j\), row \(j\) is the sum of its block's sign coordinates, equal to \(u_j\). Hence \(e\) cannot have augmentation one.

The added source can move under the residue action, but its arrows land in rows that the opposite generators cannot use. This replaces the common-fixed upper bound by a genuinely mixed comparison and explains why that bound is not an intrinsic rank obstruction.

## Two moving sources: two diagonal changes cancel

For every \(n\ge2\) the result can be strengthened to \(2^{n-1}+2\) displacement directions. At \(n=2\) this is the entire four-dimensional detector, hence absolute optimality at sharp rank (the image of \(z-1\) lies in the rational negative sector). At \(n=1\) the previous two-dimensional construction already attains the whole detector.

Use relative cube labels based at the first source \(S=\varnothing\), and take the second source \(T=\{1,2\}\). Denote the generators whose arrows add or remove a relative bit by \(a_i,b_i\) respectively; for each coordinate this just chooses between its translation and sign generators. In the parity lattice the sinks adjacent to these sources are the shared \(\{1\},\{2\}\), and the two separate sets
\[
 S_i=\{i\},\qquad T_i=\{1,2,i\},\qquad 3\le i\le n .
\]
As before keep the entire fixed sink space in the glue, with protected slots for any sink not among these marked neighbors. The moving glue module also contains the two chosen source residues.

Order the coarse axes as
\[
  a_1,a_2,\ b_1,b_2,\ b_3,\ldots,b_n,\ a_3,\ldots,a_n .
\]
Assign the two shared sinks to the discrepancy rows indexed by \(a_1,a_2\), respectively. Assign \(S_i\) to row \(b_i\), and assign \(T_3\) to row \(b_1\) if it is present, \(T_i\) to row \(a_{i-1}\) for \(i\ge4\). These are all distinct. Every marked arrow among our two sources lands in a row no later than the arrow's generator: the two arrows out of \(S\) toward the shared sinks are diagonal, and all other assignments are strictly earlier. Every strictly earlier assigned row is matched with a sink outside that row-generator's detector image, for the same add/remove membership rule.

To see that the coarse source lifts exist, recall that any upper-triangular binary matrix of differences \(D\) can be realized in \(E_0\): row \(j\) is the span of the block's characters, which span exactly the generator-coordinate subspace supported at \(j\) and later. The augmentation parity is \(\operatorname{tr}D\); if this is zero, change a trivial coordinate by an even integer to make the augmentation exactly zero. The required row matrices for \(S,T\) have traces \(1+1=0\) and \(0\), respectively. Choose these two lifts. Their combinations are independent modulo the coarse invariant subspace, since the two sources can be distinguished by the \(a_1\)- and \(b_1\)-arrows. The remaining invariant sink lifts are independent using protected directions off \(V\). Hence the map of the moving module into \(E_0/2E_0\) is injective and equivariant.

Adjoin halves along the graph as before. A fixed frame is unglued, and its coarse action differences may spend only marked sink relations in \(V\). The diagonals at all rows assigned to strictly earlier sinks vanish by the opposite-generator property; unassigned rows are zero. At the two special rows, the coefficient of \(\{1\}\) in the \(a_1\)-difference of *any* detector vector equals its coefficient of source \(S\), and so does the coefficient of \(\{2\}\) in its \(a_2\)-difference. The two diagonal contributions cancel, so augmentation is again zero for every residual fixed vector. The center sees each new relation independently, giving the claimed rank.

This is a genuinely different way to keep both comparisons: making every diagonal silent is unnecessary if two readings of the same source cancel in the augmentation.
