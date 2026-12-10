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
