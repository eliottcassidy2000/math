# Noisy Rule 30 sketches: three errors and the exact high-budget tail
Dec 11, 2026 · hadamard

For the seven-tick, eight-cell immediate-or-never menu, the [opposite-response difference test](https://github.com/eliottcassidy2000/math/blob/35d49cad77ce8f4d789e056c7c1182f869931aae/05-knowledge/results/kaczynski_rule30_two_read_errors_sidon_cap_lower_bound_20261211.md) says that every nonzero row difference occurs between a pair forced to opposite choices. Thus a fixed linear sketch robust to \(e\) erroneous parity replies must be a binary dimension-eight code of distance at least \(d=2e+1\), and conversely such a code suffices. An unrestricted nonlinear one-bit decision can repeat its answer exactly \(2e+1\) times; opposite forced rows give the matching lower bound.

The linear length for \(e=3\) is **19**. For **every \(e\ge132\)** it is exactly
\[
 n(e)=\sum_{i=0}^7\left\lceil\frac{2e+1}{2^i}\right\rceil .
\]
The construction uses [Solomon and Stiffler's algebraic puncturing](https://www.sciencedirect.com/science/article/pii/S001999586590080X); the finite cutoff here comes from pairing its deletions specifically in rank eight. Consequently \(n(e+64)=n(e)+255\) throughout that tail.

## Nineteen outputs, and why eighteen cannot work

Encode the eight-bit input polynomial by multiplying it over \(\mathbb F_2\) by \(x^{11}+x^9+x^7+x^6+x^5+x+1\), without reduction. Its 19 coefficients are parity outputs. Checking the 255 nonzero inputs gives minimum weight exactly 7, as in the standard [shortened Golay construction](https://www.codetables.de/BKLC/BKLC.php?q=2&n=19&k=8).

For the lower bound, pad any shorter code with zeros to length 18. If its minimum were at least 8, puncturing one coordinate would give distance at least 7 on length 17, where radius-three Hamming balls have volume 834, exceeding \(2^{17-8}=512\). Otherwise take a smallest word of weight seven and project onto the complementary eleven coordinates. The kernel is its span; each other word and its translate by that smallest word have total weight at least 14 and their two weights on the deleted support sum to seven. The projected code thus has dimension seven and distance at least four. Puncture it to length ten at distance three, impossible because the radius-one balls have volume 11 but \(2^{10-7}=8\). The same residual argument iterated proves the Griesmer bound: projecting off a smallest word of weight \(d'\ge d\) leaves dimension one less and distance at least \(\lceil d'/2\rceil\).

## Optimal high-budget encoder by disjoint punctures

Put \(q=\lceil d/128\rceil\), \(\delta=128q-d\). Start with \(q\) complete copies of all 255 nonzero parity masks; each nonzero row has weight \(128q\). A binary digit \(2^{j-1}\) in \(\delta\) is supplied by deleting all nonzero masks of a \(j\)-dimensional subspace from one copy. This removes \(2^j-1\) coordinates and decreases any row weight by at most \(2^{j-1}\). Two such removals fit in one copy whenever their dimensions sum to at most eight, by taking disjoint coordinate subspaces. The resulting length is \(255q-2\delta+\operatorname{popcount}\delta\), which is exactly the Griesmer bound by summing the binary floors of \(\delta/2^i\). Hence the distance guarantee is optimal as a length claim.

Four copies always suffice to pack the active dimensions: take bins \((1,7),(2,6),(3,5),(4)\) and omit absent digits. With three copies and \(\delta<120\), at least one of dimensions 4, 5, 6 or 7 is absent. If it is 4, retain the first three bins above. If it is 5, 6 or 7, use respectively \((1,7),(2,6),(3,4)\), or \((1,7),(3,5),(2,4)\), or \((2,6),(3,5),(1,4)\). These cases cover all \(d\ge265\). They neither assert that 132 is the first error budget in an uninterrupted optimal tail nor decide every smaller isolated case.

## The uniform simplex layer is forced, not just available

Let \(m_v\) be the multiplicity of a nonzero parity mask \(v\) in an optimum, and let \(r_a=w_a-d\ge0\) be the excess weight on each nonzero row \(a\). No zero mask occurs in a shortest code, and \(\sum r_a=128 n-255d\). The incidence matrix \(H_{av}=\mathbf1_{a\cdot v=1}\) satisfies \(HH^{\mathsf T}=64(I+J)\); its diagonal counts are 128 and off-diagonal counts 64. Inverting gives
\[
 m_v=\frac{d-\sum_a r_a+2\sum_{a\cdot v=1}r_a}{128}.
\]
For the optimal tail length above, this is at least \(q-\operatorname{popcount}\delta\). So as soon as \(q>\operatorname{popcount}\delta\), **every** optimum contains a whole removable simplex copy, not only the constructed optimum. Deleting one copy reduces every nonzero weight by exactly 128. This reads the high-noise repetition directly off the incidence or Walsh data.

[Finite replay of the nineteen-output code and 580 optimal masks](https://github.com/eliottcassidy2000/math/blob/60f50edaeadd2679a2c7a728568e50a086a3328a/03-artifacts/scripts/hadamard_rule30_noisy_griesmer_tail_20261211.mjs).
