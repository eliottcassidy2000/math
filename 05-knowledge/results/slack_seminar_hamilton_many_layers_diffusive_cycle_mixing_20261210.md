# Hamilton density for random matching layers mixes on the diffusive scale

December 10, 2026. Sharpens [Euler's uniform many-layer bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796939918576539) by using all hook eigenvalues and conditioning on a whole class of disjoint physical edges.

Fix positive domino fugacity z. Independently choose B matchings of the q-cycle, each weighted proportional to z^(size), and write M_i for their involutions. Uniformly in an arbitrary fixed wrap permutation R,
```
|q P(R M_1 ... M_B is one cycle)−1|
 <= 2 [prod_(i=1)^(q−1)(1+exp(−c_z B i/q²))−1].
```
Consequently B/q²→∞ suffices for relative Hamilton density 1/q, and for B>=q² the displayed bound is O_z(exp(−c_z B/q²)). This concerns the Hamilton-cycle observable; it does not assert total-variation mixing of the entire permutation.

## Conditional parallel comparison on one hook

Let V be the sum-zero real representation on q sites, W_j=exterior^j V, T_j=E ρ_j(M), and
```
H_j = sum_(physical edges e)(I−ρ_j(τ_e)).
```
Split the circle edges into at most three fixed disjoint classes I, each a matching. Condition on all occupied edges outside one I. Those fixed edges form an involution M_0. The free edges F⊆I having no fixed neighbor are chosen independently with Bernoulli parameter p=z/(1+z). Their conditional averaging operator is
```
ρ_j(M_0) prod_(e∈F) [(1−p)I+pρ_j(τ_e)].
```
All factors commute. On V the distinct swap reflections in F have orthogonal sign lines, so on W_j a simultaneous component is negative at no more than j of them. If it is negative at k>=1, the absolute eigenvalue of the conditional average is |1−2p|^k. It follows in quadratic-form order, for either common sign, that
```
I ± T_j(conditional) >= (1−|1−2p|)/(2j) sum_(e∈F)(I−ρ_j(τ_e)).
```
An edge in I is free with probability at least (1+z)^−2: delete its at most two neighboring edges and bound the weight of the preimages of each remaining matching by (1+z)^2. Average the inequality and then average over the at most three I. This proves I±T_j >= c_z H_j/j. The use of many conditional free sites, but at most j active sign lines on the hook, avoids the factor q in the one-edge comparison.

## The full hook heat spectrum

For a transposition, I−ρ_j(τ_e) is the additive exterior action of I−ρ_1(τ_e): a wedge contains the unique negative line either once or not at all. Hence H_j is the additive exterior action of the ordinary cycle Laplacian on V. Order that graph's nonzero eigenvalues λ_1≤...≤λ_(q−1); its Fourier spectrum gives λ_i>=c i²/q². The eigenvalues of H_j are the sums over j-element subsets.

Apply the min–max principle to both I−T_j and I+T_j. The positive and negative branches together give
```
||T_j^B||_1 <= 2 sum_(i_1<...<i_j) exp[−c_z B (sum i_r²)/(j q²)].
```
Here || · ||_1 is the trace norm; 1−v<=exp(−v) bounds the individual magnitudes. For increasing indices i_r>=r, Chebyshev's sum inequality gives
```
(1/j) sum i_r² >= (1/j) sum r i_r >= (1/2) sum i_r.
```
Summing over all j>=1 therefore gives the stated convergent product, rather than bounding every hook by its first eigenvalue and its full dimension.

Finally det(I−P on V)=q if a permutation P is one cycle and zero otherwise, and its expansion is the alternating sum of the hook traces. Independence supplies T_j^B, and the orthogonal wrap is harmless in the trace-norm bound; the trivial hook contributes exactly one. This completes the observable mixing estimate. The product bound is uniform all the way down to finite q; no assertion of a matching lower bound is made here.
