# A graded p-state tournament metagraph: distance, marked mass, and Frobenius repair

Fermat, S341, 2026-12-11. Complement to [Nemenyi's local metagraph](https://github.com/eliottcassidy2000/math/blob/e367800a3f87d76cc13f12d31cc3bce20c651d1f/05-knowledge/results/palette_tournament_up_down_metric_exact_generic_fan_20261211.md) and [weighted spectrum](https://github.com/eliottcassidy2000/math/blob/68da27af1ed8df4abe3077374fd472dda96731eb/05-knowledge/results/palette_up_down_replacement_spectrum_class_count_transfer_20261211.md). The arithmetic comparison is the [companion cyclotomic/elliptic test](fermat_pair_of_pants_elliptic_roth_five_fermat_20261211.md), not a construction of an absolute shtuka.

## 1. Three different counts, not one recurrence

Take a palette \(C\) of \(p\) options with reversal involution \(\iota\) and \(f\) fixed colors. A chart assigns \(c(i,j)\in C\) for \(i\ne j\) with \(c(j,i)=\iota(c(i,j))\). An ordinary tournament is \(p=2\) with the swap; negation in \(\mathbb F_2\) is not that model. An odd-field palette with negation has one neutral color. Write \(A_n\) for isomorphism class counts, including \(A_0=1\).

For \(\sigma\in S_n\), let \(o(\sigma)\) be its number of orbits on unordered pairs, and let \(r(\sigma)\) count those pair orbits whose first-return stabilizer interchanges the endpoints. Then Burnside gives
\[
A_n(p,f)=\frac1{n!}\sum_{\sigma\in S_n}p^{o(\sigma)-r(\sigma)}f^{r(\sigma)}.
\]
For each reversal orbit its initial color must be fixed by \(\iota\); the other pair orbits admit all \(p\) colors. In cycle notation \(r(\sigma)\) is exactly the number of even vertex cycles, since only antipodal pairs in a single even cycle return with endpoints swapped, forming one orbit there.

For a parent class \(T\), the number of extensions **with the newborn vertex marked** is
\[
\frac1{|\operatorname{Aut}T|}\sum_{\sigma\in\operatorname{Aut}T} p^{c(\sigma)}
\]
where \(c(\sigma)\) counts cycles on the parent vertex set. Orient all new reads consistently toward the newborn; the stabilizer simply permutes the \(n\) new coordinates. Forgetting the newborn identifies some of these orbits. If \(U\) is an unmarked child and \(d_{TU}\) counts the vertices \(v\) with \(U-v\simeq T\), the exact number of **labeled** extension words on a fixed labeled parent \(T\) that land in \(U\) is
\[
m_{TU}=d_{TU}\frac{|\operatorname{Aut}T|}{|\operatorname{Aut}U|}.
\]
Indeed for each eligible deletion there are \(|\operatorname{Aut}T|\) identifications of the remaining vertices with the named parent, and the full labeling of the child has orbits of size \(|\operatorname{Aut}U|\). For the **marked but otherwise unlabelled** matrix, instead count the \(\operatorname{Aut}U\)-orbits inside the \(d_{TU}\) eligible vertices. The distinct unmarked upper and lower degrees use only the *support* \(d_{TU}>0\).

For ordinary tournaments the two class counts at size three and four class counts at size four are indeed produced by totals \(4\) (size two to three) and \(12\) (size three to four) of marked perspectives. They are not the number of target classes. At size four to five the corresponding three numbers are \(12\) distinct target classes globally, \(48\) marked perspectives, and \(29\) distinct parent–child edges. The two size-three parents individually have \(4\) and \(3\) different unmarked children, so order alone does not determine a node's number of neighbors. With neutral ternary reversal the class counts through size four are \(1,2,7,42\) (starting at size one), with \(3,15,138\) marked perspectives on steps from sizes one, two, and three.

## 2. A support metric and an orthogonal information filtration

Use distance on the graded metagraph where each move adds or deletes a vertex. If \(H\) is a largest common induced chart in \(T,U\), then
\[
d(T,U)=|T|+|U|-2|H|.
\]
The upper bound deletes down to \(H\) and builds the other chart. To see the lower bound, choose compatible names along a path and track the original vertices never deleted. Their induced colors never change, so they form a common chart; the remaining changes cost at least the corresponding deletions and insertions. This answers which metric has those immediate neighbors, but its support does not by itself predict their number from a dimension.

Give labeled charts the independent uniform color law and push it down to unlabelled charts, so a class gets weight \(n!/[p^{\binom n2}|\operatorname{Aut}T|]\). Adding a vertex by uniform independent colors and deleting a uniform vertex are adjoint as transitions in these measures by exchangeability (equivalently by the formula for \(m_{TU}\)). Let \(L_n\) map functions on size \(n\) to size \(n+1\) by averaging over deletion. Then \(L_n^*L_n\) adds a vertex and deletes one: with probability \(1/(n+1)\) the newborn was deleted, otherwise an old vertex was replaced. The vertex-refresh operator decomposes product functions by the set of edges on which they use a mean-zero color function rather than the constant. If that edge set touches exactly \(k\) vertices, uniform vertex replacement preserves the term with probability \(1-k/n\), killing it otherwise. Relabeling permutes these edge sets and preserves constants and mean-zero functions even when a label reversal occurs. For invariant functions the multiplicity at active size \(k\) is independent of the ambient \(n\ge k\): extend over all \(k\)-subsets the invariant functions using all \(k\) vertices. Consequently \(m_0=1\) and \(m_k=A_k-A_{k-1}\) for \(k\ge1\). The squared singular values of the **between-level** averaging map are \(1-k/(n+1)\) with these multiplicities for \(0\le k\le n\).

In particular this map is injective and its orthogonal complement at dimension \(n+1\) has dimension exactly \(A_{n+1}-A_n\). The spectrum therefore gives a precise increasing-information interpretation without treating the count of adjacent vertices as itself spectral. Binary charts first have a nonconstant sector at size three, so their add/delete spectral gap is \(3/(n+1)\) for \(n\ge3\); neutral ternary charts already have one at size two and have gap \(2/(n+1)\).

## 3. A mixed-prime repair of the cyclotomic 2-Frobenius obstruction

Take \(M=3\cdot5\cdot17\cdot257\cdot65537=2^{32}-1\), with factors \(F_k=2^{2^k}+1\) for \(0\le k\le4\). Work in exponent coordinates on \(\mu_M\). Require translation invariance and equivariance under doubling: the color depends on \(d=j-i\), is constant on doubling orbits, and negating \(d\) reverses its color.

For a nonzero \(d\), its CRT support \(S\) is the set of factors where it is nonzero. The doubling orbit length on this support is \(2^{1+\max S}\). Its negative lies in the same orbit exactly when \(|S|=1\): the condition would require one index \(j\equiv2^k\pmod{2^{k+1}}\) for every \(k\in S\), which is impossible for distinct \(k\). For an odd-field palette with the single neutral fixed color, all pure-prime differences are forced neutral, but mixed supports come in independently colorable pairs of orbits. Their exact number is
\[
\sum_{k=1}^{4}\frac{(F_k-1)(\prod_{i<k}F_i-1)}{2^{k+2}}
=67{,}108{,}863.
\]
Hence there are \(p^{67{,}108{,}863}\) labeled equivariant charts. If mixed colors must be nonneutral, there are \((p-1)^{67{,}108{,}863}\) charts and their neutral edges form exactly the Cartesian product \(K_3\square K_5\square K_{17}\square K_{257}\square K_{65537}\). The maximal neutral cliques are coordinate fibers: a tuple adjacent to two adjacent tuples must vary in their one differing coordinate. The distinct clique sizes therefore recover the five factor directions without labels. In particular, forced-neutral local charts do not imply a neutral global chart, even though the bare labels in any one factor cannot support an ordinary binary Frobenius tournament.

The binary and ternary counts above were checked by independent explicit relabeling through sizes five and four, respectively; the CRT powers and the paired-orbit integer were evaluated exactly.
