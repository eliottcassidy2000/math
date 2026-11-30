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

## Exact balanced-cut envelope

**FINITE-EXACT.** For fixed \(X\) the extrema of \(B_6\) over both internal orientations occur when both sides are transitive. With one side fixed, the weighted score contribution from an arc on the other side is the weight of the vertex receiving its unit of score. Ordering by weights realizes all pairwise maxima simultaneously, and reversing this order realizes all minima. Apply this argument to each side successively at a global extremum. It suffices to permute the six integer weights \(1,\ldots,6\) on one side and sort the resulting six weights on the other.

The small independent [run-word check](RETURN-check.py) exhausts all 64 labelled two-by-two cuts and all 64 three-by-one cuts. Run `python3 -B RETURN-check.py`. The balanced replay reads every colour-preserving class of six-by-six return matrices generated by nauty. It computes the 36 cofactors by subset dynamic programming and omits precisely graphs admitting no five-matching. For each permanent it records the number of retained return graphs and the exact attainable minimum and maximum \(B_6\). The interval between the extrema may contain holes. The single zero-permanent row collects 61,879 singular return graphs admitting a five-matching. Exactly 241,084 of the 251,610 graphs admit a five-matching; 220 distinct values of the permanent occur. At zero permanent the attainable extrema of \(B_6\) are 1 and 15,120 before removing exterior sources and sinks. [Exact range table](RETURN-ranges.txt) · [Replay](RETURN.cpp)

```sh
clang++ -std=c++20 -O3 RETURN.cpp -o /tmp/chanpak-6cofactor
genbg -q 6 6 | /tmp/chanpak-6cofactor
```
