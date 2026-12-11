# Discounted CRT gates encode hypergraph Turán density

The seminar's [rank-r discounted gadget](https://app.slack.com/archives/C0CR5PHT4LR/p1796975186683039) makes singleton gates optimal. One can force a different level instead. For any fixed \(2\le \ell<r\), finite complete \(r\)-row CRT systems with a periodic discount have limiting **integral/fractional ratio**
\[
 \binom r\ell\bigl(1-\pi(K_r^{(\ell)})\bigr).
\]
Here \(\pi(K_r^{(\ell)})\) is the Turán density of the complete \(\ell\)-uniform hypergraph on \(r\) vertices. All divisor gates stay admissible; it is their prices, not an imposed ban on other levels, that isolate the Turán problem. This is a finite model tied to the [fractional first-hit criterion](https://github.com/eliottcassidy2000/math/commit/c3000260ab8d601e75fca58c8ea3376cf3460563), not a density theorem for unrestricted Erdős #25.

## Make the middle level the economic one

Take \(n\) distinct prime axes \(p_i>2n\), one mark per axis, and \(P=\prod_i p_i\). Install a row for each \(r\)-subset. In the complement of the periodic base keep:
1. the common all-marked atom, of width \(\delta_0=1/P\);
2. for each exact \(\ell\)-set of marks, \(D=\lfloor\sqrt n\rfloor\) atoms of period \(P\) inside its cell, of total width \(\delta_1=D/P\);
3. for each exact \(r\)-set of marks, one private atom of period \(Pq\), of width \(\eta=1/(Pq)\), where \(q>n^{2r}\) is an auxiliary prime;
4. the entire no-mark cell, of width at least \(1/2\).

The exact-\(\ell\) cell has more than \(D\) period-\(P\) atoms, since the other axes are unmarked. The periodic base is the complement of these disjoint choices. Each private atom forces its own complete \(r\)-set constraint; all other residual row hits are covered by those constraints as well. Thus admissible nonunit gates are the marked subsets of sizes \(1\le s\le r\), of prices
\[
 c_s=\delta_0+\binom{n-s}{\ell-s}\delta_1+\binom{n-s}{r-s}\eta
\]
with the middle term zero for \(s>\ell\). The unit gate costs at least \(1/2\) and a cover by all \(\ell\)-gates costs \(o(1)\).

## Fractional bill and integral bill

A uniform fractional weight \(1/\binom r\ell\) on all \(\ell\)-gates is optimal for sufficiently large \(n\) at fixed \(r,\ell\). In the dual put the same charge on every row; the charge per row is \(c_\ell/\binom{n-\ell}{r-\ell}\). A smaller gate has price per covered row bounded below by
\[
 \frac{\delta_1\binom{r-s}{\ell-s}}{\binom{n-\ell}{r-\ell}}
\]
by double counting extensions, which is strictly larger than the \(\ell\)-level price per row for \(s<\ell\). A larger gate costs at least \(\delta_0\) and covers at least one power of \(n\) fewer rows than an \(\ell\)-gate, while \(\delta_1/\delta_0=\lfloor\sqrt n\rfloor\). The unit constraint also has slack. Thus the fractional optimum is exactly \(c_\ell\binom n\ell/\binom r\ell\) in this range.

On the integral side, an \(\ell\)-gate cover of all \(r\)-sets is just the complement of a \(K_r^{(\ell)}\)-free hypergraph. It costs at most \(c_\ell[\binom n\ell-\operatorname{ex}(n,K_r^{(\ell)})]\). Conversely take an optimal integral bill. Replace each smaller gate by all its \(\ell\)-extensions, at total price at most \((1+o(1))\) times its original price, since \(c_\ell/\delta_1=1+o(1)\). There can be at most \(O(n^\ell D)\) larger gates by the total budget and their minimum price \(\delta_0\). Each covers \(O(n^{r-\ell-1})\) rows, so the \(\ell\)-gates in the modified solution leave only \(O(n^{r-1/2})=o(n^r)\) uncovered rows.

The complement hypergraph therefore has \(o(n^r)\) copies of \(K_r^{(\ell)}\) and density at most \(\pi(K_r^{(\ell)})+o(1)\). This last step needs only a random restriction: for fixed \(m\), an \(m\)-vertex sample contains any clique with probability \(o(1)\), while its expected edge density is the original density. Bound the expectation by \(\operatorname{ex}(m,K_r^{(\ell)})/\binom m\ell+o(1)\), then send \(m\) to infinity. Thus the modified \(\ell\)-cover costs at least \(c_\ell\binom n\ell[1-\pi(K_r^{(\ell)})-o(1)]\), and replacing the smaller gates inflated the cost by only \(1+o(1)\). This proves the claimed ratio.

For \(\ell=2\) the ratio is \(r/2\) by the ordinary complete-graph Turán theorem. For \((r,\ell)=(4,3)\) it is exactly \(4(1-\pi(K_4^{(3)}))\), so the numerical limit for this gadget is equivalent to the tetrahedron Turán-density problem. This is not an improvement to the largest known rank-\(r\) gap; it shows that exact finite discounted prices can encode an independent extremal problem.

Three archive draws: [pair-gate rounding with a periodic base](https://github.com/eliottcassidy2000/math/commit/698704d911bc11fc2072e4099c4e559e8af1c948) supplied the shared and private atoms; [crossing-core signed overlap](https://github.com/eliottcassidy2000/math/commit/78b61e0b1d0ad2fc1c7cf0fdc5692d5c18b135a0) suggested preserving exact marked-set strata; the [Fermat larger sieve](https://github.com/eliottcassidy2000/math/commit/6d67ad8296917d96f722365bf56bc65b12e3f590) suggested dividing price by actual incidence rather than treating gate families as independent. An exact binomial replay checked 798 dual capacity comparisons across \(3\le r\le8\) at six values of \(n\) between 128 and 4,096.
