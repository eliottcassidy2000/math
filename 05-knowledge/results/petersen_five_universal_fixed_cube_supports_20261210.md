# Five locally universal cube supports form an induced Petersen path

December 10, 2026. [Kaczynski's four-edge star](https://app.slack.com/archives/C0CR5PHT4LR/p1796890037286999) allows the cube pair to change with the prime. Fixing a single support changes the result: with labels \(\{1,2,3,6,18\}\), there are **exactly five** triples that are locally universal at all primes. Taking complement pairs identifies these five choices with an induced five-vertex path in the Petersen graph. Three of the five have exact Haar output at 3; the other two are onto but not Haar. This graph is derived from the local tests rather than imposed as an analogy.

For \(S\subseteq\{1,2,3,6,18\}\) let \(F_S=\sum_{c\in S}cX_c^3\). The full list of locally universal three-label supports is
\[
\{1,2,3\},\quad\{1,2,6\},\quad\{1,3,18\},\quad\{1,6,18\},\quad\{2,3,18\}.
\]
No fixed pair is locally universal. For every pair other than \(\{1,6\},\{3,18\}\), take \(p=7\); for those two take \(p=13\). The ratio of its two coefficients is a noncube at the indicated prime. Since \(-1\) is a cube, unequal valuations cannot cancel, and equal valuations cannot cancel a leading unit. Thus the pair cannot attain a target of valuation one there.

## Classify the triples locally

At every \(p\ne2,3\), all three coefficients are units. The three cube-value sets over \(\mathbb F_p\) cover the full field by Cauchy–Davenport. Every nonzero target has a regular tuple; for zero use a nontrivial field point on the smooth diagonal projective cubic, given by the [genus-one Hasse bound](https://www.math.ens.psl.eu/~odegaay/EdixhovenAGnotes.pdf#page=105). Hensel then gives full coverage.

At 3, the available unit-valued coefficients are \(1,2\), the valuation-one coefficients are \(3,6\), and the valuation-two coefficient is \(18\).

- If both units are present, the partial sum \(x^3+2y^3\bmod9\) with at least one variable a unit has values \(\{\pm1,\pm2,\pm3\}\). Adding the third slot with coefficient \(3\) or \(6\) supplies all residues (its possible values are \(0,\pm3\)), and the unit variable has an editable tail beginning at depth two. If the third coefficient is \(18\) instead, residues \(4,5\) are absent modulo 9.
- If exactly one unit coefficient is present along with one coefficient of each of valuations one and two, the [three shifted cube slots](shifted_power_haar_exact_sparse_digit_constructor_20261210.md) give Haar and onto at 3; the coefficient units do not change the null-band cover. If the two nonunit coefficients are both \(3,6\), any target of valuation one makes the unit-coefficient variable divisible by 3. Dividing the target by 3 then reduces modulo 9 to \(y^3+2z^3\), which misses \(4,5\), so the original triple fails.
- With no unit coefficient, some targets are not even attained mod 3.

This leaves six triples at 3. At 2 the all-even triple \(\{2,6,18\}\) is excluded. The remaining triples with at least two odd coefficients cover mod 2 with at least one odd variable on a unit coefficient, then lift. For the two surviving cases with only one odd coefficient, \(\{1,6,18\}\) and \(\{2,3,18\}\), odd targets are lifted through that odd coefficient; for even targets set that slot to zero and divide by 2, leaving two odd coefficients which admit regular pairs for both residues. This gives the five claimed triples.

The two triples \(\{1,2,3\},\{1,2,6\}\) are indeed not Haar at 3: their valuation shifts are \(0,0,1\). The [primitive Fourier coefficient at conductor \(3^3\)](mixed_wild_critical_frequency_window_exact_20261210.md) is \( (1/9)(1+2\cos(2\pi A u/9))/3\) for primitive \(A\), with \(u=1\) or \(2\), and is nonzero. Their onto property is a support statement only.

## Petersen geometry and a coefficient control

The vertices of the Petersen graph are the ten two-label subsets, adjacent exactly when disjoint. Complementing the five universal triples gives the induced path, in order,
\[
\{2,6\}\;-\;\{3,18\}\;-\;\{1,6\}\;-\;\{2,3\}\;-\;\{6,18\}.
\]
The \(3\)-adic Haar status along it is yes, no, yes, yes, no. The other five vertices induce a tree with one degree-three vertex; exactly seven of the fifteen Petersen edges join the good and failed support classes.

Replacing label \(1\) by \(36\) changes the picture sharply. On \(\{2,3,6,18,36\}\) there is only one 3-adic unit label, so a viable triple needs \(2\), one of \(3,6\), and one of \(18,36\). The 2-adic odd-label requirement further forces \(3\), leaving only \(\{2,3,18\}\) and \(\{2,3,36\}\). The latter has valuations \(0,1,2\) at 2, so any required 2-adic valuation can be attained by a single slot, since cubing permutes the 2-adic units. Both survivors are Haar at 3, but their complement pairs share \(6\) and hence have no Petersen edge. Thus the arithmetic label that is exchanged genuinely changes the support geometry.
