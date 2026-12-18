# Henriksson's marked Euler factor is a switched cycle

Source: [Henriksson, v1, full TeX](https://hexagonmath.org/api/v1/works/2612.03876v1/source?path=main.tex), especially the Euler-product and zero-location sections. The paper reports a Lean-checked counterexample for the **full Selberg class**, not a counterexample for classical Dirichlet GRH, and says the results have not been independently reviewed. The finite statements below do not depend on the longer analytic proof or its reported formalization.

## Exact graph geometry and an optimal trace delay

For dimension d≥3 choose the named basis e₀,…,e_(d−1). For real |t|≤1 put q=√(1−t²) and set
```
U_t e₀ = t e₀ + q e₁,            U_t e_(d−1) = q e₀ − t e₁,
U_t e_i = e_(i+1)                 (1≤i≤d−2).
```
This is a cyclic shift except for one orthogonal two-port switch, and is orthogonal. Its ordinary weighted directed graph (not itself a tournament) has just three simple cycles: the loop of weight t at 0, the d−1 cycle of weight −t skipping 0, and the full d-cycle of weight 1−t². Loop and bypass can coexist as disjoint cycles. The permutation expansion therefore gives
```
det(I−XU_t)=1−tX+tX^(d−1)−X^d.
```
At d=25 this is the paper's local denominator. The root-circle claim becomes a direct consequence of orthogonality. For t=0 it is an ordinary length-25 permutation shift. For t=−1 it splits into one negative loop and an unsigned 24-cycle, giving (1+X)(1−X^24). The length-24 bypass is invisible to the log Euler coefficients through exponent 23: tr(U_t^k)=t^k for 1≤k≤d−2. The first two new trace terms are
```
tr(U_t^(d−1))=t^(d−1)−(d−1)t,
tr(U_t^d)=t^d+d(1−t²).
```
Thus a magnitude-only unit-circle test can pass at every prime while the signed traces encode a chosen first coefficient. This is a literal analogue of a named cycle read missing a different route in tournament matrices. Completing the underlying directed graph to a tournament introduces new walks and does not preserve this determinant.

The delay is optimal in dimension d for t≠0: Newton identities would force the coefficients of det(I−XU) through X^(d−1) to be exactly those of 1−tX if the first d−1 traces were t^k. But unit-modulus eigenvalues make the polynomial self-inversive, forcing the absolute value of its coefficient at d−1 to equal |t|, not zero. More generally any unitary realization matching the first m traces of this one real tap t with 0<|t|<1 requires dimension at least m+2 for m≥2. If dimension n≤m, Newton forces the degree-n polynomial to truncate 1−tX (contradicting its unit-modulus top coefficient, including n=1); if n=m+1, self-inversiveness forces the missing coefficient. The switched cycle attains m+2. This is a structural lower bound, not a claim that Selberg degree 25 is required.

## The scale numbers, and the square echo

| Quantity | Job in the source |
| --- | --- |
| 25,24,11,12 | Sphere/Fourier dimension and Euler degree 25; bypass length 24; power 11 in the spherical coordinate density, so its endpoint vanishing gives decay of order 12. |
| 9,16 | Prime-packet count N^9 and location N^16. Their quotient 9/16 balances magnitude in the model zero equation. |
| 11/20,23/40,1/80,3 | Vertical sides, their exact half-width around 9/16, and the imaginary cutoff used for a uniform approximation. At the sides the log-scale exponents are ±1/5. |
| 3/5,15,30,4/5 | Sequence weight exponent; radial power 25·3/5; scale factor from the normalization r_n=n^(1/25)/N² in that weight; and the forward prime-window exponent. |
| 5/2,64/63,1/63 | Uniform Mellin approximation error exponent and two Neumann-series bounds from the chosen 1/64 reserve. |
| 31/20,16 | Riesz-mean error exponent after shifting to 11/20; 16 in the denominator of the conditional prime-window lower count comes from explicit successive losses, not the packet location exponent. |

The shared square identity is 9+16=25, or 3²+4²=5². The identities setting the proof are instead the balance 9−16σ=0, local reciprocal degree 25, and quadratic distances in the Gaussian. Numerical equality is **not** a derivation of the degree or of the exponents. The unrelated [square velocity family in the Lonely Runner computation](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/04-computation/lrc14_U_vs_spread_klein_S279.py) includes the same (9,16,25) as positions in a list. The same archive's [21,20,29 Berggren step](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/odd_square_20260921_edges.md) puts 3 and 11 on genuinely related odd-root charts, distinct from the analytic constants here.

For the aliquot gallery, 9→4→3→1 and 16→15→9 merge, whereas 25→6 returns to the perfect singleton. Those are exact divisor-sum computations, not a map to the Fourier correction. The separate 2,3,11 clock does carry a useful structural idea: modulo 11, doubling has order 10, 3=2⁸ has order 5, and −1=2⁵ exchanges the two five-point cosets of ⟨3⟩. Consequently the ordinary signed count of a multiplier on these two cosets is a single exact parity read, just as the Euler switch separates the trace read from the total dimension. The carrier groups and operators are different.

## What the model estimate would imply more precisely

From the source's uniform O(N^−5/2) approximation alone, every center s_j=9/16+2πij/(16 log N) bounded a fixed positive distance from the horizontal edges of the rectangle has precisely one nearby zero, within O(N^−5/2/log N), uniformly in j. Indeed set w=16 log N(s−s_j). For |w|≤1/2, the linear term of 1−e^(−w) gives modulus ≥|w|/2. Also ζ(25s) is uniformly bounded away from zero on that rectangle by the absolutely convergent reciprocal Euler product. On a circle |w|=C N^−5/2 with fixed sufficiently large C, Rouché applies uniformly. This sharpens the source's fixed normalized radius for this statement; it does not independently establish its Mellin approximation.

A separate exact prime-packet estimate illustrates the split between occupancy and error. [Baker–Harman–Pintz, final page](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) gives a positive fraction of the expected prime count at exponent 21/40. At x=N^16, that local scale is N^(42/5), smaller than N^9. Tile a forward interval of length C N^9 log N by consecutive local windows. For large enough fixed C it contains at least N^9 distinct primes. Taking the first N^9 gives p/N^16=1+O(N^−7 log N), hence on the marked rectangle
```
sum_(p in packet) p^(−s)=N^(9−16s)+O(N^(2−16 Re(s)) log N).
```
The latter error is at most O(N^−34/5 log N). This improves only the prescribed-packet approximation; the larger correction-prime and truncated Mellin errors are separate. For a GRH certificate in tournament language, the relevant test is therefore not “can the graph store unitary local factors?” (it can), but whether it carries an additional global positivity/transport rule that excludes such assembled examples for the narrower arithmetic family.
