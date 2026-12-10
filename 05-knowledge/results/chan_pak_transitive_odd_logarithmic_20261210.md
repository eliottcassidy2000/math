# Two transitive interleaved suffixes give logarithmic coverage at every odd modulus

**Proved using Bourgain–Varjú, with an exact small ternary interface.** For every odd \(M\), the literal interleaved graft family obtained by using transitive suffixes of lengths 3 and 4 reaches **every primitive rooted pair modulo \(M\)** by a positive word of length \(O(\log M)\). Its fixed two-singleton strong completion therefore gives every residue modulo \(M\), with \(O(\log M)\) vertices and with count \(M^{O(1)}\). This includes every joint prescription at powers of 3 and all other odd primes. It does not give a dyadic lift or the exact target as an integer. [Cauchy's concurrent proof](cauchy_chan_pak_all_odd_moduli_logarithmic_witness_20261210.md) independently obtains logarithmic modular witnesses with the same literal letters; the fiber-rounding proof below also exhibits the dyadic last-letter restriction. The prior [logarithmic controller away from 6](chan_pak_interleaved_logarithmic_positive_20261210.md) used a cyclic suffix; the [different 3/7 repair](cauchy_chan_pak_interleaved_word_3_7_20261210.md) used a six-vertex nontransitive suffix and positive return loops.

## 1. A two-letter carrier with no odd determinant obstruction

Start from \((D,U)=(1,4)\) at the transitive triple rooted at its source. As in [the literal interleaving theorem](hardy_interleaved_suffix_exponential_count_family_20261210.md), apply two singleton grafts, then append the selected ordinal suffix preserving the current root. All transitive \(k\)-vertex suffixes have scalar count \(1\) and two-bin count \(2^k\); the \(E\) coordinate resets to zero. Lengths 3 and 4 therefore give
\[
 C_0=\begin{pmatrix}1&2\\16&16\end{pmatrix},\qquad
 C_1=\begin{pmatrix}1&2\\32&32\end{pmatrix}.
\]
They cost five and six vertices, respectively, and are invertible at every odd modulus. Root reachability persists, so two final singleton grafts are a literal strong completion with count \(D+2U\). The two letter ratios are again disjoint: the transitive suffix factors 8 and 16 multiply a graft ratio strictly between 1 and 2.

As before, \(D_2=\operatorname{diag}(2,1)\) is projectively \((C_1C_0^{-1})^{-1}\), and the matrix \(A=D_2^4 C_0/16=\left(\begin{smallmatrix}1&2\\1&1\end{smallmatrix}\right)\) is projectively a signed word. Use the [same two balanced identities](hardy_interleaved_modular_coverage_20261210.md#elementary-moves-from-the-two-literal-blocks): the scalars cancel because the two inputs have net exponent zero in each identity. Squaring their outputs gives the *same integral shears* \(U(12),L(6)\), now as fixed signed words in \(C_0,C_1\) over \(\mathbf Z[1/2]\). Let \(\Gamma\) be their subgroup in \(SL_2(\mathbf Z)\). It is Zariski dense and its congruence images have uniform expansion by [Bourgain–Varjú](https://arxiv.org/abs/1006.3365), including the images modulo powers of 3. Surjectivity at 3 is **not** assumed.

## 2. The residual obstruction is a bounded fiber partition

Fix odd \(M\), let \(Q=\gcd(M,9)\), and let \(X\) be the \(M\)-primitive pairs. Then every fiber of \(X\to\mathrm{Prim}_Q\) is contained in a single \(\Gamma\)-orbit. Over the prime-to-3 part, \(\Gamma\) contains every elementary shear, and at the 3-part its shears have all parameters divisible by 3. CRT makes these choices independent.

For \(3^e\) with \(e\le2\) the asserted 3-fibers are singletons. For \(e>2\), if both coordinates are units, change each in turn by multiples of 3 using the other unit coordinate; pairs congruent modulo 9 are in particular congruent modulo 3. If the second coordinate is a unit but the first is not, use an upper shear with parameter divisible by 3 to make the first exactly 3. Use a lower shear to change the second by any multiple of 9, and then another upper shear to reach the desired first coordinate. The other case is symmetric. Thus the orbits contain the entire fiber at every precision, with no assertion that the orbits are exactly those fibers.

The [exact finite replay](../../04-computation/experiments/chan_pak_transitive_odd_logarithmic_20261210.js) finds that the original letters act transitively on the 8 and 72 primitive pairs modulo 3 and 9. Those are the only nontrivial base interfaces. A mod-\(Q\) fiber always has size \(|X|/|\mathrm{Prim}_Q|\), by CRT and equal 3-adic lift multiplicities.

## 3. Glue orbitwise expansion through the finite interface

For a set \(B\subset X\), \(0<|B|\le |X|/2\), let \(\epsilon=\max_i|C_iB\setminus B|\). A fixed signed shear word moves the indicator by squared \(\ell^2\) distance \(|sB\triangle B|=O(\epsilon)\), by telescoping symmetric differences along its bounded number of letters. On each \(\Gamma\)-orbit the shear averaging operator has a uniform spectral gap, inherited from the congruence Cayley graph by quotienting. The sum of its Dirichlet inequalities on all orbits therefore gives
\[
                     \|{\bf1}_B-P_\Gamma{\bf1}_B\|_2^2=O(\epsilon),
\]
where \(P_\Gamma\) averages over good-shear orbits. Each \(Q\)-fiber is contained in such an orbit. Projection to functions constant on each \(Q\)-fiber can only make the squared approximation error smaller. Rounding each fiber average to its nearest Boolean value produces a union \(D\) of whole fibers with \(|B\triangle D|=O(\epsilon)\) (a minority vote costs at most twice its fiber's indicator variance).

If \(D=\varnothing\) or \(D=X\), already \(|B|=O(\epsilon)\). Otherwise a positive letter maps one included fiber to an excluded fiber, since the finite base graph is strongly connected. That edge has mass at least \(|X|/72\). By comparing \(B\) and \(D\),
\[
                  |X|/72 \le |C_iD\setminus D|
                   \le |C_iB\setminus B|+2|B\triangle D|=O(\epsilon).
\]
Thus the original positive walk has a uniform forward expansion on every set up to half the graph; the same argument with reversed letters yields backward expansion. Meeting the forward and backward reached sets as in the earlier proof gives \(O(\log |X|)=O(\log M)\) positive letters. For scalar \(t\) take the primitive pair \((t-2,1)\) and the fixed strong completion. Matrix row sums bound growth by a fixed factor per letter, hence the claimed polynomial height. The hard ternary part is the uniformly finite interface, not a higher-power proliferation of return-loop digits.

## 4. The dyadic restriction is literal, not a gap in the expansion proof

At the first letter \(D\) becomes 9. Every nonempty word has \(16\mid U\) and \(D\) odd, so all later updates \(D\mapsto D+2U\) preserve \(D\equiv9\bmod32\). The two-singleton scalar \(D+2U\) is therefore always 9 modulo 32, also on the empty word. The one-singleton scalar \(D+U\) of a nonempty word instead reads 25 or 9 modulo 32 according to whether the last suffix has size 3 or 4; the empty word gives 5. This both exposes a genuine limitation and provides a free last-letter dyadic sidecar. To cover arbitrary odd targets at 2 one needs a different physical completion or a genuinely new letter, not a stronger expansion theorem for the same two operations.
