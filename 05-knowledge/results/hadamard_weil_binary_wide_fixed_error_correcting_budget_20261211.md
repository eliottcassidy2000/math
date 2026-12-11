# Exact error-correcting binary Weil landmarks in the wide regime

This extends the [noiseless binary reader](https://github.com/eliottcassidy2000/math/commit/4922bd3c66034d95d9f9e455915d683e3f3239ee). It differs from the [full pairing-order channel](https://github.com/eliottcassidy2000/math/commit/7c967c7b1e5a15b802dc924b18563faa4142e919): a binary answer only says whether the probe and hidden point share a row or column. Rows and columns are the two projective CRT symbols. A fixed bank may repeat references, and up to t of its replies can be adversarially changed.

For t≥1, m≥(t+1)² and n≥2m+floor(m/(t+1)), the exact fixed-bank budget on the m-by-n board is
```
(t+2)n − floor(m/(t+1)).
```
In particular the F₅ board has exact one-lie budget 20,100,933, rather than repeating its 13,400,194 noiseless probes three times.

**Distance condition.** Standard unique decoding under t binary errors is equivalent to Hamming distance ≥2t+1. Let d_j be the weight of all probes in column j, and a_ij the number at row i and column j. Targets sharing row i and differing in columns j,j′ have exactly
```
d_j − a_ij + d_j′ − a_ij′
```
distinguishing reads. A column of degree ≤t+1 is light. If there are at least two light columns, none can have degree ≤t: for a positive degree choose any touched row i and lose at least one from that degree, while for degree zero the failure is immediate. Likewise no light column can repeat a row, since losing two from t+1 gives the same obstruction. Their row supports must be disjoint, or a shared row gives only 2t tests between the two. Thus there are at most floor(m/(t+1)) light columns and the bound follows. If there is exactly one light column with positive degree, its saving against t+2 is at most t+1≤floor(m/(t+1)). If an empty column exists, every other column has outside degree ≥2t+1 at every row; consequently each has total degree ≥2t+2. This also gives the lower bound under the stated sizes. No light column is simpler.

**Construction.** Split rows into floor(m/(t+1)) disjoint groups of t+1 (ignore the remainder). Give each group one light column with one reference on every row of its group. Every other column has t+2 distinct row probes; choose these as consecutive rows cyclically, starting once at each row in each full cycle of m columns. There are at least two full cycles, so every row has at least 2(t+2) probes. For two targets on the same row, two light columns lose at most a single probe between them, a light and an ordinary column lose at most two, and two ordinary columns also lose at most two. Each case supplies ≥2t+1 distinguishing reads. For two targets on different rows, take the probes in the first target's row except at the second target's column. They all distinguish, and at most one is removed. This covers same-column and diagonally different targets alike. In fact the optimal construction uses no repeats, even though repeats are allowed in the lower bound.

For t=0 the full noiseless result is separate, with component structure controlling the near-square regime. The formula above applies to the actual F₅ factors for every integer t≤24, since m=642 and (t+1)²≤642 in that range. This is a decoding result assuming named references, not a claim of an adaptive error bound or a factoring method.
