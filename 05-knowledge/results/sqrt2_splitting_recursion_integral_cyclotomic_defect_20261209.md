# The √2 split across the archive: Pell, skew doubling, and the dyadic conductor

**PROVED:** the same marked two-port matrix produces the orthogonal split, the Pell half-step and the older skew-Sylvester response. On cyclic dyadic returns, the full recursive splitting defect has explicit Smith factors and is the conductor defect of a single cyclotomic order. The alternative two-sheet Walsh recursion has different integral invariants. This is a finite integral comparison and power-map model, not motivic Frobenius descent or an absolute shtuka.

## 1. What the old sessions saw, and what is shared

* **March:** the [pseudo-doubling study](../../04-computation/pseudo_doubling_s141.py) regarded \(\sqrt2\) as a half-step in multiplicative scale, not a scalar step on the integers. The [staircase study](../../04-computation/sqrt2_dimension_s306.py) saw the same factor in a square's diagonal and a two-coordinate projection. The literal metric identity transfers; the exploratory dimension fits are not a proof about tournament-space dimension.
* **September–October:** the [signed-energy blueprint](collatz_blueprint_20260921_energy.md), [Haar and parity breaks](collatz_dyadic_energy_breaks_20261013.md), and [golden/Pell nested recursions](golden_nested_trees_20261013c.md) keep source and phase separate from geometric scale. An orthogonal split preserves a sum of squares; it does not prove cancellation between children or transfer a growing-horizon estimate to integer Collatz. The Pell covariance example in the golden note has its own model hypotheses.
* **October:** the [marked Mode A/B resolvent](session35_dimensions_dualities_20261023/recursions/RESULT.md) proves a true \(\sqrt2\) frequency scaling for skew-Sylvester doubling, and already distinguishes it from the factor \(2\) for integer theta frequencies. The [Eisenstein conductor tower](dyadic_conductor_blue_fibres_20261021/CONDUCTOR_TOWER.md) sees a carry at 16 in a different, ideal-class group. The [tree Smith ladder, THM-2774](../../01-canon/theorems/THM-2774-tree-path-smith-index-ladder-and-binary-ternary-lattice-defects.md) retains saturation indices, not just edge lengths.
* **November–December:** [recursion-bridge](../../session211/recursion-bridge/PROOF.md) distinguishes actual apex/port maps from scalar numerical doubling; [the Pell trace](ramanujan_decimal_pell_trace_20261207/README.md) keeps conjugate embeddings; [the Kummer overlap](absolute_shtuka_kummer_torsor_overlap_20261209.md) needs a common origin, not one origin per place. The [18–42 dyadic comparison](twin_sandwich_18_dyadic_and_42_common_return_20261209.md) gives the genuine \(\sqrt2\) norm and the first integral obstruction on \(8\to4\to2\). The new question here is what **all scales together** forget.

## 2. One marked two-port matrix and three honest operations

Let \(H=\begin{pmatrix}1&1\\1&-1\end{pmatrix}\). The map \((x,y)\mapsto(x+y,x-y)\) has \(H^{\mathsf T}H=2I\), \(H^2=2I\) and image the pairs congruent modulo 2. Thus the normalized real split is orthogonal, but the raw integral split has cokernel \(\mathbb Z/2\).

In the unimodular ordered basis \((v,Hv)\), \(v=(1,0)\), the actual matrix \(H\) becomes \(\begin{pmatrix}0&2\\1&0\end{pmatrix}\). This is multiplication by \(\sqrt2\) in \(1,\sqrt2\) coordinates. Consequently \((I+H)^j=a_j I+b_jH\) reads \((1+\sqrt2)^j\) and \(a_j^2-2b_j^2=(-1)^j\). This is an integral conjugacy, not a match of real eigenvalues. It also separates operations: \(H/\sqrt2\) is an isometry; \(I+H\) is unimodular and has real expanding eigenvalue \(1+\sqrt2\). They cannot be used interchangeably in a norm estimate.

Over \(O=\mathbb Z[\alpha]\) with \(\alpha=\sqrt2\), the pure eigenlattices of this rank-two module have generators \((\alpha,1),(-\alpha,1)\) in the Pell basis. Their sum has quotient \(O/(2\alpha)\) in \(O^2\) (a unit minor and determinant \(2\alpha\)); at the ramified prime its length is 3 in the uniformizer \(\alpha\). Equivalently the image of \(O[u]/(u^2-2)\) via the two evaluations \(u=\pm\alpha\) consists of pairs with difference divisible by \(2\alpha\). The real quadratic eigenbasis thus carries a second, precisely measurable integral gluing condition. This is not the original index 2 of \(H:\mathbb Z^2\to\mathbb Z^2\); it is the cost of the **eigensplitting after base change**.

For the actual [skew-Sylvester doubling, THM-447](../../01-canon/theorems/THM-447-skew-sylvester-doubling.md), put \(J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}\). Then
\[
     D(M)=H\otimes M+J\otimes I,\qquad HJ=-JH,\qquad
     D(M)^2=I_2\otimes(2M^2-I).
\]
The same \(H\) therefore supplies the factor \(2\) in \(I-D(M)^2=2I_2\otimes(I-M^2)\), hence the old \(\sqrt2\) frequency scaling. But the gate \(J\) **exchanges** the \(+\alpha\) and \(-\alpha\) directions: in the eigenvectors above its two coefficients are \(-(\alpha+1)\) into the minus line and \(\alpha-1\) into the plus line. One can check this by conjugating \(J\) into the Pell basis \((v,Hv)\), where it is \(\begin{pmatrix}1&2\\-1&-1\end{pmatrix}\). Thus two independent spectral copies are a correct statement about the squared operator, not about the unsquared tournament or the integral port data. At rank \(n\) the pure \(H\)-eigenlattice gluing quotient is \((O/(2\alpha))^n\); the gate acts on a common integral module respecting the two pure halves as a pair. This agrees with the need to keep the boundary resolvent in the old +2 versus doubling comparison and with the [nontrivial Hadamard chirality, THM-451](../../01-canon/theorems/THM-451-skew-tower-hadamard-chirality.md).

## 3. A nested split of one cyclic clock: all Smith factors

Use \(V_k=L_{2^k}=\ker(\sum:\mathbb Z^{\mathbb Z/2^k}\to\mathbb Z)\) with the site basis metric and \(V_0=0\). Let \(\Pi_k:V_k\to V_{k-1}\) sum actual reduction fibers, \(R_k=\Pi_k^*\) repeat coordinates, and \(K_k=\ker\Pi_k\). Both maps commute with the shifts, have norm \(\sqrt2\) when the target is nonzero, and \(\Pi_kR_k=2I\). Over the reals \(R_kV_{k-1}\) and \(K_k\) are orthogonal. Use **only actual integral repetitions** in forming the split lattice
\[
                     B_1=V_1,\qquad B_k=K_k\oplus R_k B_{k-1}\subset V_k.
\]
Then for \(k\ge1\),
\[
        V_k/B_k \simeq
          \bigoplus_{a=1}^{k-1}(\mathbb Z/2^a)^{\,2^{k-1-a}},
       \qquad [V_k:B_k]=2^{\,2^k-k-1}.
\]
The calculation is exact and shift-equivariant before taking Smith factors: \(V_k/B_k\simeq V_{k-1}/(2B_{k-1})\) by the onto map \(\Pi_k\). Thus every preceding Smith exponent, **including zeros on the preceding ambient rank**, is advanced by 1. This yields the factors by induction; equivalently at the kth split the index is multiplied by \(2^{\operatorname{rank}V_{k-1}}=2^{2^{k-1}-1}\). At \(4\) the defect is \(\mathbb Z/2\); at \(8\) it is \(\mathbb Z/4\oplus(\mathbb Z/2)^2\); at \(16\) it is \(\mathbb Z/8\oplus(\mathbb Z/4)^2\oplus(\mathbb Z/2)^4\). It is not one independent \(\mathbb Z/2\) for each level.

By contrast the unrestricted **Walsh tensor** \(H^{\otimes k}\) has Smith factors \(2^a\) with binomial multiplicities \(\binom ka\), on the full \(2^k\)-address module. This follows by tensoring unimodular left and right reductions of \(H\) to \(\operatorname{diag}(1,2)\). It is the simultaneous-bit split, not the nested cyclic split: \((\mathbb Z/2)^k\) and \(\mathbb Z/2^k\) have different return and carry laws. Both use \(\sqrt2\) in the real metric. Their lattices cannot be identified by deleting a normalization constant.

## 4. The same defect is the conductor and has a perfect dual

Write \(g_k(t)=1+t+\cdots+t^{2^k-1}\) and \(\Lambda_k=\mathbb Z[t]/(g_k)\). Sending \(f(t)\) to \((t-1)f(t)\) in \(\mathbb Z[t]/(t^{2^k}-1)\) identifies the underlying shift lattice with \(V_k\). The rational summands of the split are the \(\Phi_{2^j}\)-components: \(K_j\) is negated by \(T^{2^{j-1}}\) and has dimension \(2^{j-1}\), and its repeated image at higher levels has exactly that rational carrier. The intersection with the integral lattice is exactly the repeated integral \(K_j\), because the equal and opposite coordinate relations hold integrally with no divisors. Thus \(B_k\) is the sum of the intersections of the pure components with \(V_k\).

Write \(O_j=\mathbb Z[\zeta_{2^j}]\), \(O_{\rm cyc}=\prod_{j=1}^k O_j\); evaluate to embed \(\Lambda_k\) in \(O_{\rm cyc}\). The sum of those pure intersections is precisely the conductor \(B_k=\{b\in O_{\rm cyc}:b O_{\rm cyc}\subseteq\Lambda_k\}\). On the \(j\)th component the pure elements are the ideal
\[
 \left(\frac{g'_k(\zeta_{2^j})}{\Phi'_{2^j}(\zeta_{2^j})}\right)O_j
             =\frac{2^{k-j+1}}{1-\zeta_{2^j}}\,O_j.
\]
Indeed a polynomial with all other components zero is divisible by the product of their monic polynomials already over \(\mathbb Z\). Differentiate \(g_k(t)=(t^{2^k}-1)/(t-1)\) and \(\Phi_{2^j}(t)=t^{2^{j-1}}+1\) to get the quotient up to a unit. The sum of pure intersections is an ideal of \(O_{\rm cyc}\); conversely any conductor element splits into its pure components by multiplying with the coordinate idempotents. At 2 the exponent in the uniformizer \(1-\zeta_{2^j}\) is \((k-j+1)2^{j-1}-1\). This uses the Eisenstein polynomial \(\Phi_{2^j}(1+t)\); at odd primes there is no conductor defect in this tower.

There is a perfect pairing of the two finite lost-data groups:
\[
 (\Lambda_k/B_k)\times(O_{\rm cyc}/\Lambda_k)\longrightarrow\mathbb Q/\mathbb Z,\qquad
        (x,y)\longmapsto \sum_j
             \operatorname{Tr}_{\mathbb Q(\zeta_{2^j})/\mathbb Q}
              \left(\frac{x_jy_j}{g_k'(\zeta_{2^j})}\right)\bmod\mathbb Z .
\]
For a monic squarefree polynomial \(g\) of degree \(D\), that rational pairing on its root algebra is the coefficient of \(t^{D-1}\) in \(xy\bmod g\), by Lagrange interpolation. In the power basis the Gram has zeros before the anti-diagonal and ones on it, so the order is self-dual. On each \(O_j\), use the same calculation with \(\Phi_{2^j}\); switching the denominator to \(g_k'\) makes its dual exactly the above conductor ideal. Thus \(\Lambda_k^\#=\Lambda_k\), \(O_{\rm cyc}^\#=B_k\); dualizing the finite inclusion gives the asserted perfect pairing. This is an **integral trace pairing**, distinct from the Euclidean norm used for \(\Pi_k\). The computed Smith factors therefore also describe the failure of the integral cyclotomic CRT, now with a marked geometric derivation and a specified dual. Compare the general [cyclotomic CRT calculation](https://www.sciencedirect.com/science/article/pii/S0021869315001830).

A simple hostile: modulo 2 the original \(\Lambda_k\) is a single Jordan block for \(t-1\), of length \(2^k-1\), since \(g_k\equiv(t-1)^{2^k-1}\). The completely separated cyclotomic order reduces to blocks of lengths \(1,2,4,\ldots,2^{k-1}\). Thus identical rational components and traces do not determine the modular return.

## 5. Distinguish aggregation from the power arrow

The reduction arrow \(\Pi_k\) intertwines \(T_{2^k}\) with \(T_{2^{k-1}}\) and corresponds to polynomial reduction \(\Lambda_k\to\Lambda_{k-1}\). There is another **integral** arrow of norm 1: put each coarse site on the even sites of the finer cycle, \(e_j\mapsto e_{2j}\), restricted to augmentation. This intertwines \(T_{2^{k-1}}\) with \(T_{2^k}^2\), not \(T_{2^k}\) itself. In the same polynomial presentation it is
\[
                   f(t)\longmapsto (1+t)f(t^2).
\]
The factor cannot be dropped in bare substitution: \(g_{k-1}(t^2)=g_k(t)/(1+t)\), so substitution alone sends a zero representative to a nonzero class for \(k\ge2\). In site coordinates the factor comes from \((t^2-1)/(t-1)\). It kills the extra order-two branch which otherwise maps to the omitted constant coordinate under squaring. This is an explicit instance of a correction needed at a power-map comparison, not permission to identify the raw substitution with Frobenius on all charts.

The candidate-building takeaway is a concrete test: keep the common integral order, the branchwise returns, the conductor and its dual, and distinguish which arrow is an isometric power comparison and which has a \(\sqrt2\) aggregation cost. The [Habiro construction](https://arxiv.org/abs/2412.04241) and [q-Hodge comparison](https://arxiv.org/abs/2510.04782) concern genuine Frobenius-dependent gluing; no identification with this finite cyclotomic toy is asserted. A useful next step is to ask for the corresponding conductor-and-dual comparison in a positive-weight integral realization with nontrivial Tate modification, and prove it in one fixed frame rather than infer it from the rational spectrum.
