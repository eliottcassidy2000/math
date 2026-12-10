# Half-degree star: exact integer kernel and the one Smith slot it removes

On the tight \(2r\)-board, let all edges away from a distinguished vertex \(a\) be allowed, and let that vertex have exactly \(r\) allowed neighbors. The [half-degree determinant](tournament_swap_min_degree_hit_rational_obstruction_and_delay_20261210.md) gives a rational missing direction. The result is also completely sharp integrally:
\[
 D_r(G)=D_r\cap\ker F,\qquad D_r/D_r(G)\cong\mathbb Z,
\]
where \(F\) is the determinant sending the neighbors to independent basis vectors, the nonneighbors to zero, and the special vertex to their sum. In the quotient by the ambient root exterior space, this changes **exactly one order-two Smith slot into a free slot**; every higher binary factor is unchanged.

## Integral transport of the missing direction

Write \(A=N_G(a)\) with \(|A|=r\), and \(B=V\setminus(A\cup\{a\})\) with \(|B|=r-1\). In the relative quotient \(Q=D_r/D_r(G)\), unrestricted perfect matching wedges meeting \(a\) in \(A\) are already zero. Take a matching using \(a b\) with \(b\in B\). Its remaining matching has at least one internal \(A\)-pair, since \(r\) labels of \(A\) and only \(r-2\) labels of \(B\) remain.

If it has two internal \(A\)-pairs, apply the [six-label replacement identity](https://app.slack.com/archives/C0CR5PHT4LR/p1796875069034799) to them and \(ab\). Every replacement pairs \(a\) into \(A\), hence this generator is zero in \(Q\). Otherwise there is exactly one internal pair \(uv\subset A\), and all other residual pairs cross \(A\mid B\). With any such crossed pair \(wx\), \(w\in A,x\in B\), the same identity, ordered as \(a,b,u,v,w,x\), has only one term pairing \(a\) into \(B\):
\[
 [ab|uv|wx]\equiv -[ax|bv|uw]\pmod{D_r(G)}
\]
after wedging in all untouched edges. All signs here are signs of oriented wedges; reorienting or reordering the factors only changes the chosen representative by a unit.

The surviving configurations are connected under these signed transports. Regard the internal \(A\)-pair as two empty slots in \(A\). Each \(B\)-label occupies its partner slot, either the distinguished slot \(a\) or one of the occupied slots in \(A\). A move exchanges one empty slot with one occupied slot in \(A\): the token of that occupied slot is put at \(a\), and the former token of \(a\) is put into the freed slot. Any desired hole set is reachable. For a fixed hole set \(u,v\), the three moves exchanging \(u\) with an occupied \(w\), then \(v\) with \(u\), then \(w\) with \(v\), return the same holes and swap the tokens at \(a,w\). Such transpositions generate every assignment. If there are no occupied \(A\)-slots (the \(r=2\) case), there is just one surviving configuration.

Thus \(Q\) is cyclic. On each surviving generator, \(F=\pm2\): the two uncrossed columns are the all-ones vector and a difference \(u_i-u_j\), and the other columns name the other coordinates. On every discarded generator it vanishes, either by allowedness or by the integral trade above. So \(F/2\) is an integer homomorphism on \(D_r\), maps a generator of \(Q\) to a unit, and identifies \(Q\) with \(\mathbb Z\). In particular \(D_r(G)=D_r\cap\ker F\) integrally.

## Why exactly one order-two factor disappears

Write \(L=\Lambda^rK\). The determinant \(F\) is primitive on \(L\). More precisely there is a \(w\in L\) with \(F(w)=\pm1\) and \(2w\in D_r\). To construct it, match \(r-2\) distinct \(A\)-vertices with distinct \(B\)-vertices and take the wedge of their differences. On the surviving four labels \(a\), two \(A\)-vertices \(i,j\), and one \(B\)-vertex, wedge with \(f_i\wedge f_j\), anchored at \(a\). The degree-two disjoint-swap exponent is 2 on this four-label complement, so \(2w\in D_r\). The determinant left after the \(r-2\) cross-pair columns is the \(2\times2\) block
\[
 \begin{pmatrix}0&-1\\-1&0\end{pmatrix},
\]
giving a unit. This also covers \(r=2\) with no initial cross pairs.

Because \(F(D_r)=2\mathbb Z\), it induces \(\bar F:L/D_r\to\mathbb Z/2\). The class of \(w\) has order two and splits this surjection. Since \(F:L\to\mathbb Z\) is primitive and \(D_r(G)=D_r\cap\ker F\), the free summand of \(L/D_r(G)\) is \(\mathbb Z\), and its torsion subgroup is \(\ker\bar F\). The latter has exactly the [complete-board Smith factors](tournament_disjoint_swap_named_cube_smith_basis_all_arities_20261210.md) with one order-two factor removed. This pins down the last integral state of a one-star tight board before degree \(r+1\) restores the full lattice.
