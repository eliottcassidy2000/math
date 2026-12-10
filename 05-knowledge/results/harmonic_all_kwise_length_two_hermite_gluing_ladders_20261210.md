# Every level of the marked jet overlap ladder

[Euler's pairwise defect](https://app.slack.com/archives/C0CR5PHT4LR/p1796878829748889) leaves \(2s-4\) nonzero Smith orders even though every pair passes. The same mechanism gives the exact answer for **all overlap sizes**, and the sharp change of shape in characteristic two.

Let \(O\) be a DVR, and let \(s\) nodes have equal pairwise gap valuation \(w>0\), with length-two Hasse data at each. Denote by \(P_k\) the lattice of local data that glue to an integral polynomial on every \(k\)-element subset, and by \(A=P_s\) the global polynomial chart. For \(2\le k\le s\):
\[
P_k/A\simeq
\begin{cases}
\displaystyle\bigoplus_{j=1}^{2(s-k)}O/\pi^{jw},
&\text{residue characteristic not two},\\[4pt]
\displaystyle\bigoplus_{j=1}^{s-k}(O/\pi^{2jw})^{\oplus2},
&\text{equal characteristic two}.
\end{cases}
\]
The latter list also holds in mixed dyadic characteristic if \(v(2)\ge2(s-1)w\). No genericity assumption on the rescaled nodes is involved.

## Odd residue characteristic: triples of overlapping charts force the last slot

Translate and rescale the nodes as \(x_i=\pi^w t_i\); the \(t_i\)'s have distinct residues. Replace the slope data by \(\pi^w\) times the slope data, and retain values. These data identify a unique integral polynomial \(g(Y)\), degree \(<2s\), in the normalized chart by unit-gap Hermite interpolation. Multiplying slopes in this way embeds the full unnormalized jet lattice in the normalized chart. The claim below automatically imposes divisibility of the normalized slopes by \(\pi^w\).

For a \(k\)-subset \(J\), reduce \(g\) modulo \(F_J(Y)=\prod_{i\in J}(Y-t_i)^2\). Its remainder \(g_J\) has degree \(<2k\). The actual chart glues on \(J\) exactly if its coefficients of degrees \(d\) are divisible by \(\pi^{dw}\); this is precisely reversing the change of variable. A divisible coefficient at degree \(l\) is detected by \(\deg(g_J\bmod\pi^{dw})<d\) for \(d=1,\ldots,2k-1\).

Work at one of these precisions. If \(d\le2k-2\), remainders on adjacent subsets in the Johnson graph differ by a multiple of the overlap polynomial of degree \(2(k-1)\). They have smaller degree, so they coincide. The only delicate stage is \(d=2k-1\). Take a common \((k-2)\)-subset \(S\) and three additional distinct indices \(i,j,m\). The differences of the three remainders on \(S\cup\{i,j\}\), \(S\cup\{j,m\}\), \(S\cup\{m,i\}\) are each constant multiples of \(F_S(Y)(Y-t_\ell)^2\) at the corresponding shared index \(\ell\). They sum to zero. The three quadratics are linearly independent over \(O/\pi^{dw}\): their coefficient determinant is a Vandermonde multiplied by the unit 2. Cancel the monic factor \(F_S\); all three differences vanish. Every adjacent pair belongs to such a triple, hence all remainders coincide. When \(k=s\) there is just one remainder and no comparison is needed.

The common polynomial has all the normalized jets of \(g\), so the CRT gives \(g\) itself congruent to it. Thus for all degrees \(l\) the exact lattice condition on \(g\) is
\[
[Y^l]g\in\pi^{w\min(l,2k-1)}O.
\]
Conversely these divisibilities imply every remainder test, since monic reduction cannot raise degree or introduce a denominator. Its reduction modulo \(\pi^w\) is constant, so the normalized slopes are indeed divisible by \(\pi^w\). The global lattice imposes \(\pi^{lw}\) instead, and taking the coefficient quotient gives the first Smith ladder.

## In characteristic two the last constraint comes in Frobenius pairs

For value-only data at equidistant nodes, the same argument with simple powers \(Y-t_i\) gives \(P_k^{\mathrm{val}}/A^{\mathrm{val}}=\bigoplus_{j=1}^{s-k}O/\pi^{jw}\). In detail, each remainder of degree \(<k\) must have degree \(<d\) at precision \(\pi^{dw}\), \(1\le d\le k-1\); adjacent remainders agree since the overlap polynomial has degree \(k-1\). This gives the cutoff \(\min(l,k-1)\) on the coefficient divisibilities.

Now the length-two Frobenius splitting into two value channels at the squared nodes commutes with retaining any subset of node blocks, because its target changes of basis are local at each node. In equal characteristic two the squared gaps have valuation \(2w\). The pairwise and higher-overlap lattices therefore split into the same two value channels, proving the second formula. In mixed dyadic characteristic use the [whole-chart transport theorem](https://github.com/eliottcassidy2000/math/commit/7464f2516c1b7076bf3b47f621f6d35e7b3bdc4b) with \(q=2,m_i=1\); its sufficient budget is \(2(s-1)w\). The target basis change is again the same at retained nodes, and the source changes only need to give equality of images on each subset. Hence every \(P_k\) and \(A\) has the same pair-of-value-channels model under this budget.

In particular passing from every pair to every triple reduces the number of nonzero defect orders by exactly two; it does not remove the remaining higher-overlap defect unless there are only three nodes. The two spectra have the same number of nonzero orders; odd residue characteristic spreads them into one consecutive interval, whereas Frobenius doubles the weight and repeats each entry.
