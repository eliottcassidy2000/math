# Logarithmic positive words for the interleaved tournament controller

**Proved using Bourgain–Varjú expansion.** For every \(M\) coprime to 6, every primitive rooted pair modulo \(M\), and hence every scalar residue modulo \(M\), is realized by the literal [interleaved S225 word family](hardy_interleaved_suffix_exponential_count_family_20261210.md) with \(O(\log M)\) **positive** letters. The strong scalar witness therefore has \(O(\log M)\) vertices and count at most \(M^{O(1)}\). Within this binary one-completion grammar the universal scalar horizon is \(\Theta(\log M)\). This removes the last logarithm from [the elementary signed-to-positive bound](hardy_interleaved_modular_coverage_20261210.md). Moduli with a factor of 2 or 3, and economical exact integer counts instead of residues, are not settled.

## 1. Fixed generators, rather than a growing signed diameter

Use the two literal pair maps
\[
 B_0=\begin{pmatrix}1&2\\16&16\end{pmatrix},\qquad
 B_1=\begin{pmatrix}3&6\\24&24\end{pmatrix}.
\]
The elementary modular proof exhibits the upper shear \(U(12)\) and lower shear \(L(6)\) as **fixed** signed words in these two matrices over \(\mathbf Z[1/6]\), by squaring the displayed signed words for \(-L(3)\) and \(-U(6)\). Take
\(S=\{U(12),U(-12),L(6),L(-6)\}\subset SL_2(\mathbf Z)\).
Its generated group \(\Gamma\) is Zariski dense: the powers of each nontrivial shear are dense in their respective one-parameter unipotent subgroup, and these two algebraic subgroups generate \(SL_2\).

Modulo any \(M\) coprime to 6 these two shear parameters are units. Powers supply every elementary shear, and elementary elimination over \(\mathbf Z/M\mathbf Z\) gives the full \(SL_2\) group. In particular, for a primitive column \((a,b)^T\), choose by CRT some \(t\) making \(a+tb\) a unit (at each prime at most one forbidden \(t\) when \(b\) is nonzero). Shears then clear the other coordinate and bring the remaining unit column to \((1,0)^T\). Applying this reduction to the first column of any determinant-one matrix leaves just one upper shear. This verifies surjectivity at **all** moduli coprime to 6 and the transitive action on primitive pairs.

## 2. A spectral comparison that preserves both directions of reachability

By the [Bourgain–Varjú arbitrary-modulus expansion theorem](https://arxiv.org/abs/1006.3365), the symmetric Cayley graphs of the images of this fixed \(S\) have a uniform spectral gap. Their action on the primitive columns \(X\) has the same lower gap bound: view functions on \(X\) as functions on the group constant on stabilizer cosets. If \(C\subset X\), \(|C|\le|X|/2\), applying the quadratic gap inequality to its indicator gives some \(s\in S\) with
\[
                            |sC\triangle C|\ \ge\ \delta |C|
\]
for one absolute \(\delta>0\). Only the ordinary upper spectral gap is used; no aperiodicity assumption is needed.

Let \(K\) be the maximum signed word length of the **four fixed shears**, independent of \(M\). If \(\epsilon=\max_i|B_iC\setminus C|\), each positive or negative letter moves \(C\) by symmetric difference at most \(2\epsilon\), since the inverse is a permutation with the same symmetric difference. Telescoping along the fixed signed word for \(s\) gives \(2K\epsilon\ge\delta |C|\). Thus at least one **positive** letter expands the accumulated reachable set by a fixed fraction before it exceeds half the orbit. This proves \(O(\log|X|)\) forward steps to a set of size \(>|X|/2\), starting from \((1,4)\). The same argument with both arrows reversed proves that at most \(O(\log|X|)\) backward steps from any chosen target pair give another set of size \(>|X|/2\). The intersection concatenates a forward word and the reverse of the backward search. This proof never pays a finite-order inverse length and never claims spectral expansion of the determinant quotient.

Since \(|X|\le M^2\), this is \(O(\log M)\) literal letters. For scalar target \(t\), use pair \((t-1,1)\) and the one-singleton strong completion \(D+U\). Each letter adds five vertices and the completion adds one. The uniform row-sum growth \(\le48\) gives \(M^{O(1)}\) for the resulting Hamilton count. Conversely fewer than \(2^{L+1}\) words have length at most \(L\), so covering all \(M\) scalar residues takes at least \(\log_2 M-1\) in this grammar.

The [finite replay](../../04-computation/experiments/chan_pak_interleaved_sl2_20261210.js) additionally checks literal full-pair reachability modulo \(25,35,49,55,77,125,175\) and the three small projective examples; the proof uses the fixed integral shears instead of a finite subgroup classification. The improvement is from comparing the directed walk to fixed signed expansion, not from assuming the signed optimizer itself can be made positive at constant cost.
