# What five return arcs remember

**PROVED.** With five vertices on the narrow side and seven on the wide side, the leading six-visit coefficient is a sum of weighted permanents of order five. With six on each side, the two leading coefficients depend only on the return matrix and the two labelled internal score vectors. Each has a sharp universal ceiling.

Let the mark beat every vertex of \(L\) and lose to every vertex of \(U\). Let \(X_{xy}=[x\to y]\) for \(x\in L, y\in U\). Write \(B_k\) for the sum over unordered packs of \(k-1\) cycles through the mark of the residual Hamilton path count. A path through a block of width \(w\) has \(k\) visits with contribution \((k-1)!B_k k!{w\brace k}\). The distinction between the coefficient \(B_k\) and the count of ordered visits supplies the factorial in each bound. [Cycle-packing formula and matching criterion](../chanpak_square25_dilation_20261123/EXTENSIONS.md)

## Seven lower vertices and five upper vertices

Write \(d_x\) for the outdegree of \(x\) within \(L\), and \(c_{xy}\) for its number of common out-neighbors with \(y\) within \(L\). Let \(P_{xy}\) be the permanent after deleting lower rows \(x,y\). Then
\[
 B_6=\sum_{\{x,y\}\subset L}P_{xy}\bigl(d_x+d_y+d_xd_y-c_{xy}\bigr)
 \ \le\ 35{,}280.
\]
The converse orientation gives the other placement of the seven vertices. Every flip internal to the narrow side leaves \(B_6\) unchanged.

Indeed, each of five return paths uses exactly one upper vertex. Mark its incoming return edge. The five distinguished edges give a matching covering \(L\setminus\{x,y\}\) and \(U\). Suppose \(x\to y\), and let \(a=d_x-1\), \(b=d_y\) count edges into the five matched lower vertices. Leaving both extras unused contributes one residual path. Inserting just one extra as a prefix contributes \(a+b\). Inserting both into distinct paths contributes \(ab-c_{xy}\). Inserting them on the same path in order \(x,y\) contributes \(b\). Their sum gives the displayed symmetric weight.

Each cofactor is at most \(5!\), and every weight is positive. Since \(\sum_x d_x=21\) and \(\sum_{x<y}c_{xy}=\sum_z\binom{6-d_z}{2}\), the sum of all weights is \(357-\sum_x d_x^2\le294\). Equality holds for the complete return matrix with a regular wide side, for instance the cyclic tournament with forward steps 1, 2 and 3 modulo 7. In fact the complete return matrix gives \(5!(357-\sum_x d_x^2)\) at every wide-side orientation. The cofactor formula itself extends to an arbitrary \(m+2\) by \(m\) cut, with \(m\) matched return edges and the same weight.

## Six lower vertices and six upper vertices

For an \(n\) by \(n\) cut put \(P=\operatorname{per}X\), \(P_{xy}=\operatorname{per}X_{\widehat{x},\widehat{y}}\), and \(e=\sum X_{xy}\). Set \(a_x=d_L^+(x)\), \(b_y=d_U^-(y)\). Then
\[
 B_{n+1}=P,\qquad
 B_n=\sum_{x,y} P_{xy}(1+a_x)(1+b_y)
      +[n(n+2)-e]P.
\]
The first identity is the top-slot permanent. For the second, distinguish the **first** transition from lower to upper on each return path. These edges match all but \(x\in L\) and \(y\in U\). With both extras idle, the residual tournament has \(1+2X_{xy}\) paths. Either extra can independently extend this matching. The lower extra goes before a matched lower endpoint in \(a_x\) ways, and the upper extra goes after a matched upper endpoint in \(b_y\) ways. They may extend the same path. This contributes \((1+a_x)(1+b_y)\) including the transitive baseline for two idle extras. A final possibility appends a second lower-to-upper transition to a path, ending with \(u\to x\to y\) after its distinguished transition. If \(X_{xy}=1\), there are \(n-\sum_z X_{xz}\) choices of the matched upper vertex \(u\); otherwise there are none. Sum over all matchings and use \(\sum_y X_{xy}P_{xy}=P\) for every fixed row. This gives the second identity. [Top-slot permanent](../tournament_count_permanent_eth_20261130/README.md)

**Sharp ceiling.** For \(n\ge3\),
\[
 B_n\le(n-1)!\left[\frac{n(n+1)}2\right]^2+2n\,n!.
\]
Each cofactor is bounded by \((n-1)!\). For the last term write \(t=n^2-e\). From each valid perfect matching and each missing edge, swap the images of two rows to produce a permutation containing that edge. A permutation with exactly one missing edge has at most \(n-1\) inverse choices, and one with two has at most two. Hence \(tP\le(n-1)(n!-P)\), which yields \((2n+t)P\le 2n\,n!\). The complete return matrix attains both estimates for every orientation within the two sides. In particular \(B_6\le61{,}560\) and \(B_7\le720\) for six on each side.

An internal triangle reversal preserves both coefficients since all internal scores survive. Reversing an internal lower edge \(i\to j\) changes \(B_n\) by exactly \(\sum_y(P_{jy}-P_{iy})(1+b_y)\), while leaving \(B_{n+1}\) constant. Identical cofactor rows make the flip invisible to both leading terms for every upper tournament. Conversely, if that change vanishes for every upper tournament, then the two cofactor rows coincide. To see this, transpose adjacent positions in each transitive upper order. All coordinate differences of the row difference must vanish, and a constant row difference with zero weighted sum is zero. This characterizes which lower-edge flips can change the smaller visit layers without affecting either leading coefficient uniformly.

## Source and sink tests at small leading coefficients

**PROVED.** In the five–seven formula, \(B_6=1\) or \(2\) forces an exterior sink in the displayed orientation. Each saturated matching has a positive integer weight. If there is only one matching, both omitted rows have no return neighbors, since replacing the matched edge at any such neighbor gives another matching. Write \(x\to y\) for the two omitted vertices. Its weight \(1+a+2b+ab-c_{xy}\le2\) implies \(b=0\), since \(ab-c_{xy}\ge0\). Thus \(y\) loses to every other vertex. If there are two matchings, both have weight one. Their omitted pairs are each beaten by all other lower vertices. Such a pair is unique since two distinct pairs would force opposite directions between members of their respective set differences. The same edge replacement now shows that both omitted rows have no return neighbors. Again \(y\) is a global sink.

**PROVED.** On a balanced cut of matching number exactly \(n-1\), the cofactor matrix has a nonnegative integral rank-one factorization, and \(B_n\) factors into a lower-side and an upper-side integer. In detail, choose a Hall-deficient set \(K\) of lower rows. Every matching of size \(n-1\) leaves one row unmatched, so \(|N(K)|=|K|-1\). Every such matching leaves its unmatched row \(x\) in \(K\) and its unmatched column \(y\) outside \(N(K)\). All columns of \(N(K)\) are used inside \(K\). The choices of a matching of \(K\setminus\{x\}\) to \(N(K)\) and of the remaining lower rows to \(U\setminus(N(K)\cup\{y\})\) are independent. Writing their permanents as \(A_x,C_y\), set to zero off the appropriate row and column sets, gives
\[
 P_{xy}=A_x C_y,\qquad B_n=
 \left(\sum_x A_x(1+a_x)\right)
 \left(\sum_y C_y(1+b_y)\right).
\]
If the first factor is one, there is a unique row that can be omitted from a maximum matching and its internal outdegree is zero. Every return neighbor of that row would allow an edge swap giving a different omitted row. Thus this vertex is a global sink. The second factor being one similarly forces a global source. A balanced cut with matching defect one and no exterior source or sink therefore has **composite** \(B_n\). This applies in any width.

At \(B_n=4\) without a source or sink, both factors are two. A factor of two then has exactly one supported row or column, with matching coefficient one and score one. Two distinct score-zero vertices on a single side are impossible, and a unique supported vertex of score zero is a global sink or source. Thus there is a unique maximum matching, its omitted vertices both have zero return degree, and they have just one outgoing and one incoming internal arc respectively. At \(B_n=6\) one of the two sides must still have this unique unmatched vertex of score one.

An exterior source or sink can be removed without changing the Hamilton path count or the transitive block. At order twelve this rules out either perfect-number endpoint by the inherited eleven-vertex exclusion. In particular, on the balanced cut a zero \(B_7\) forces composite \(B_6\) for any such endpoint. [Eleven-boundary exclusion](../chanpak_ten_boundary_flip_20261130/BOX.md)

## Stirling bounds in the opposite direction

**PROVED.** Write \(m_j(X)\) for the number of \(j\)-matchings in a finite bipartite graph. For all \(0\le j\le k\le\nu(X)\),
\[
 m_j(X)\le {k+1\brace k-j+1}\,m_k(X).
\]
This bounds a smaller return layer from a larger one using the same Stirling numbers that count surjections onto marked visits. The two maps use different sets. Here the partition records a collection of shortest repairs to a matching.

Given a \(j\)-matching \(M\), choose a \(k\)-matching \(W\) minimizing the size of the symmetric difference and break ties in a fixed order. Alternating components with equal numbers of edges of each kind could be reverted to \(M\) to give a closer \(W\). A component with one extra \(M\)-edge could be reverted together with one with an extra \(W\)-edge. Thus the differing components are exactly \(k-j\) vertex-disjoint augmenting paths, each beginning and ending with a \(W\)-edge. On each such path label the \(W\)-edges \((x_i,y_i)\) in order starting at its row endpoint. The \(M\)-edges are \((x_{i+1},y_i)\). An edge \((x_i,y_l)\) for \(i<l\) would shortcut the path, giving a closer \(k\)-matching by augmenting on this shorter path and all the other paths. Hence the directed graph on this subset of \(W\)-edges, using \(i\to l\) for each off-diagonal edge \((x_i,y_l)\), is acyclic and contains the spanning backwards path. Its topological order is unique. Each path can therefore be recovered from its unordered subset of \(W\).

Record those \(k-j\) subsets as blocks of a partition of the \(k\) edges of \(W\) together with one dummy element. The dummy block contains precisely the unaltered edges. This gives the claimed injection. For sharpness, take the lower triangular \(k\) by \(k\) return matrix including the diagonal. Its only perfect matching is the diagonal. Every such partition produces a different valid matching by sorting each non-dummy block and shifting along it. For the five-return case the bounds for \(m_1,m_2,m_3,m_4\) are respectively \((15,65,90,31)m_5\). Also \(m_5\le B_6\) because every five-matching contributes at least one path.

**Lower bounds.** For any induced return matrix \(Y\), write \(\tau(Y)\) for its number of edges plus the following contributions for each pair of rows and each pair of columns with neighbor sets \(A,B\):
\[
 \min\{|A\setminus B|,|B\setminus A|\}.
\]
This is the exact minimum number of directed triangles in the marked tournament at fixed \(Y\). Each return edge gives a triangle through the mark. For a pair of rows or columns the two possible internal orientations give precisely the two mixed-triangle totals in the minimum; their difference is the difference of the two neighborhood sizes. Sorting by these sizes in the appropriate order on each side simultaneously attains every minimum and creates no internal triangles. Thus the odd-cycle expansion gives \(B_k\ge\sum_Q[1+2\tau(X-V(Q))]\), with \(Q\) ranging over matchings of size \(k-1\). Dropping just the mixed triangles gives \(m_{k-1}+2k m_k\). [THM-002, Odd Cycle Formula](../../../01-canon/theorems/THM-002-ocf.md)

At twelve exterior vertices the adjacent layers also obey \(3B_5\ge10B_6\). A five-cycle pack in the definition of \(B_6\) leaves \(s=0,1,2\) exterior vertices. It has at least \(3+s\) odd cycles, since each nontriangle even cycle consumes at least three exterior vertices. Remove an odd cycle to get a four-cycle pack. Its residual path count includes the odd-cycle expansion term using that removed cycle, with weight twice the path count on the \(s\) free exterior vertices. This count is one; the original residual count including the mark is at most one, one or three respectively. These charges are disjoint since the chosen odd cycle contains the mark, so the original pack can be recovered from each charged term. The worst ratio is \(10/3\) at \(s=2\).

## Exact balanced-cut envelope

**FINITE-EXACT.** For fixed \(X\) the extrema of \(B_6\) over both internal orientations occur when both sides are transitive. With one side fixed, the weighted score contribution from an arc on the other side is the weight of the vertex receiving its unit of score. Ordering by weights realizes all pairwise maxima simultaneously, and reversing this order realizes all minima. Apply this argument to each side successively at a global extremum. It suffices to permute the six integer weights \(1,\ldots,6\) on one side and sort the resulting six weights on the other.

The small independent [run-word check](RETURN-check.py) exhausts all 64 labelled two-by-two cuts and all 64 three-by-one cuts. Run `python3 -B RETURN-check.py`. The balanced replay reads every colour-preserving class of six-by-six return matrices generated by nauty. It computes the 36 cofactors by subset dynamic programming and omits precisely graphs admitting no five-matching. For each permanent it records the number of retained return graphs and the exact attainable minimum and maximum \(B_6\). The interval between the extrema may contain holes. The single zero-permanent row collects 61,879 singular return graphs admitting a five-matching. Exactly 241,084 of the 251,610 graphs admit a five-matching; 220 distinct values of the permanent occur. At zero permanent the attainable extrema of \(B_6\) are 1 and 15,120 before removing exterior sources and sinks. [Exact range table](RETURN-ranges.txt) · [Replay](RETURN.cpp)

```sh
clang++ -std=c++20 -O3 RETURN.cpp -o /tmp/chanpak-6cofactor
genbg -q 6 6 | /tmp/chanpak-6cofactor
```

## The residual polynomial after removing a pack

**PROVED.** For every marked tournament and \(j\ge k\ge1\),
\[
 \binom{j-1}{k-1} B_j(T)=
 \sum_{Q\in\mathcal P_{k-1}(T)} B_{j-k+1}(T-U(Q)).
\]
Choose which \(k-1\) members of a pack of \(j-1\) cycles to remove first. In particular the vector of \(\binom{j-1}{k-1} B_j(T)/B_k(T)\) for \(j=k+1,\ldots\) is a convex combination of the residual vectors \(B_{j-k+1}(T_Q)/H(T_Q)\), with weights \(H(T_Q)/B_k(T)\) when \(B_k(T)>0\). Each of the removed cycles consumes a disjoint return edge. Thus after removing \(k-1\) cycles the remaining sides have at most \(|L|-k+1,|U|-k+1\) vertices, and remaining matching number at most \(\nu-k+1\). The equality holds before any bounds or convex relaxation.

**FINITE-EXACT.** For \(k\ge3\) and twelve exterior vertices, every residual has at most nine vertices including the mark. The replay enumerates every tournament isomorphism class through nine vertices and every choice of its mark. It computes all induced path counts by endpoint subset recursion and all induced cycle counts by fixing the least vertex as start. Its pack recursion either leaves the least free exterior vertex in the residual or assigns it to an entire marked cycle on a chosen support. This enumerates unordered packs once each, with the correct multiplicity of cycles on a fixed support.

For example, when a balanced cut has matching number five, \(B_5/B_4\le57/92\), \(B_6/B_4\le6/115\), and \(B_6/B_5\le3/25\) whenever the denominator is positive. For the five–seven cut the three bounds are \(173/188,5/47,7/45\). The exact single-coordinate envelopes for all three surviving cut and rank choices are produced by [RETURN-ratios.py](RETURN-ratios.py) from the [residual census](RETURN-layers.txt).

Joint constraints are stronger. On either balanced cut, after deleting two cycles all residual sides have at most four vertices. One of the exact inequalities from this order-nine computation is
\[
 5880 B_6 \ \le\ 360 B_5+152385 B_7.
\]
It follows because \(-60B_3(S)+588B_4(S)-10159B_5(S)\le0\) on every eligible marked residual \(S\). Apply the pack-removal identity with \(k=3\). The [nine integer normals](RETURN-facets.py) give inequalities on the same vector \((B_3,3B_4,6B_5,10B_6,15B_7)\); each normal has maximum zero over all 503,044 eligible marked representatives of orders 2 through 9. The one-vertex residual has the same profile as the order-two residual. The selection of normals used a numerical hull, and each displayed inequality is certified by a signed integer dot product for every eligible marked representative.

Run the following in this directory to regenerate the ratio census, the coefficient envelopes, and the independent dot-product certificates. The profile stream is temporary native integer data.

```sh
clang++ -std=c++20 -O3 RETURN-layers.cpp -o /tmp/return-layers
for n in 2 3 4 5 6 7 8 9; do gentourng -q "$n" | /tmp/return-layers "$n"; done
python3 -B RETURN-ratios.py
for n in 2 3 4 5 6 7 8 9; do gentourng -q "$n" | /tmp/return-layers "$n" profiles; done > /tmp/return-profiles.bin
python3 -B RETURN-facets.py /tmp/return-profiles.bin
```

## The last two balanced return matrices

**FINITE-EXACT.** The joint return-matrix screen leaves the same required \(B_6=20{,}561\) on two balanced matrices at width 37. The first column gives their bicoloured graph6 strings. Transposing either matrix preserves its permanent and cofactor divisor.

| graph6 | distinct cofactor values | \(e\) | \(P\) | \(\gcd_{x,y} P_{xy}\) |
|---|---|---:|---:|---:|
| `K??EFr{~Fw^_` | 18, 24, 36, 48, 96, 120 | 31 | 192 | 6 |
| `K??Ffrw}Fw^_` | 18, 24, 36, 48, 96, 120 | 31 | 192 | 6 |

The exact balanced formula forces \(6\mid B_6\) on each matrix, for **every** orientation of the two internal six-vertex tournaments. The required value is 5 modulo 6. Hence both matrices are excluded for either sign of the target. The [small replay](RETURN-check.py) decodes both strings and evaluates each permanent by its permutation definition.
