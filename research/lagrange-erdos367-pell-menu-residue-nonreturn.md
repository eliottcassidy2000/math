# Pell calibration with arbitrary allocation menus: the 7/10 phase has no early dyadic returns

In the [flexible split](https://github.com/eliottcassidy2000/math/blob/c694b8a1cad34f21318eec65b7acf93732ea8cee/research/heraclitus-erdos367-flexible-allocation-pell-threshold.md) and [Ahlfors-regular split](https://github.com/eliottcassidy2000/math/blob/adb13c2336c6c887f3aca0804d50273a865f67b2/research/euclid-erdos367-fractal-allocation-metric-threshold.md) calibrations for Erdős #367, the CRT phase itself removes the need for local menu geometry. This gives an entropy criterion for arbitrary, possibly highly clustered and depth-dependent allocation menus.

Use the same calibration: a=2+√3, T_e=5^(e+1), H_e=6T_e, c_e=log(T_e)/log(a). A hit at j means
```
|2^(j+1)λ + 2c_e − (2/3)(1+λ)c_e δ − m| < 1/8
```
for some δ in a nonempty compact set F_e⊂[0,1], with m positive, m≡3 mod 6, m≡5^e mod T_e. Let M_e be the covering number of F_e by intervals of length 1/e. Let J_e be positive integers with J_e≥(2+ε)J_(e−1) eventually for some ε>0.

* If Σ J_e M_e/H_e converges, for almost every λ>0 only finitely many e admit hits with j≤J_e.
* If Σ J_e M_e/H_e diverges, for almost every λ>0 infinitely many e admit hits with J_e≤j<2J_e.

In particular for J_e≈H_e/(e M_e G(e)), whenever those windows obey the stated growth, the threshold sum is Σ1/(eG(e)). For M_e≈e^s this recovers the fractal denominator e^(1+s) without assuming Ahlfors regularity. It also permits e-dependent clustering and non-power packing growth. This is a theorem about a marked Pell calibration, not an upper bound for #367.

## Exact short-return exclusion

Dividing m by 5^e, the multiplier is 3 mod 6 and 1 mod 5, hence 21 mod 30. Thus **m/H_e≡7/10 mod 1**. On a fixed compact interval of positive λ, any hit forces x_j=2^(j+1)λ within C e of the progression r_e+H_e Z, with r_e=7H_e/10. If j and j+ℓ both hit, multiplication by 2^ℓ gives
```
H_e || (2^ℓ−1)·7/10 || ≤ C e (2^ℓ+1).
```
But the distance to the nearest integer on the left after division by H_e is at least 1/10 for every ℓ≥1: the numerator is odd. Thus there is no joint hit if 2^ℓ<c H_e/e, uniformly over both allocation choices. In particular neither a concentrated nor a scattered menu can generate short temporal correlations here. This uses the actual residue lane; it would fail at a fixed doubling phase such as zero.

## Proof of the metric criterion

Fix a compact dyadic interval [u,v] with u>0; constants may depend on it. A hit requires 2^j≫H_e since m≥5^e and corrections are O(e). The root for fixed m,δ is
```
λ(j,m,δ) = (m−2c_e+(2/3)c_e δ)/(2^(j+1)−(2/3)c_e δ).
```
Near [u,v], its derivative in δ is comparable to e·2^(−j), and the tolerance strip has length comparable to 2^(−j). A maximal η/e-separated net, for any fixed sufficiently large η, has size comparable to M_e: every net element covers O(η) intervals of scale 1/e while a 1/e interval contains O(1) such elements. Its inner strips are disjoint within each m group. For the upper bound a 1/e cover of the menu lets one enlarge the strips by a fixed factor. Groups have centers on the progression (r_e+H_e Z)/2^(j+1) and occupy radius O(e·2^(−j)) about their centers. Counting complete and clipped groups yields measure O(M_e/H_e) at each j that could hit. The convergence direction follows by the union bound and Borel–Cantelli.

For divergence, condition on a dyadic cell I of depth 2J_(e−1)+C₀ from the preceding stage. Keep only whole m groups inside I, and one dyadic cell Q of depth j+C₀ wholly in each net strip (choose C₀ sufficiently large; fixed on [u,v]). For J_e≤j<2J_e there are many complete groups in every I: the ratio of |I| to period H_e·2^(−j−1) tends to infinity, since J_e−2J_(e−1)≫J_(e−1) and log H_e=O(e). The retained event E_j has conditional probability comparable to M_e/H_e.

For k=j+ℓ>j, short-return exclusion gives E_k∩E_j=∅ when 2^ℓ<cH_e/e. For larger gaps, condition on a retained Q of E_j. Complete finer groups contribute O(M_e/H_e) to P(E_k|Q); at most a constant number of clipped groups contribute O(M_e·2^(−ℓ)), since each contains at most M_e-scale many strips, each of length O(2^(−k)). In particular the summed clipped error over all longer gaps is O(M_e e/H_e). No assumption on how the menu points cluster has been used.

Let Z count hits in the e-th block and p=M_e/H_e. Uniformly on each I,
```
E[Z|I] ≍ J_e p,
E[Z²|I] ≪ J_e p · (1+J_e p+e p) ≪ J_e p+(J_e p)².
```
The last inequality uses M_e=O(e). Conditional Cauchy–Schwarz yields success probability at least c·min(1,J_e p). Retained events are decided by dyadic depth 2J_e+C₀, so iterative conditioning bounds the probability of missing all blocks e≥e₀ by the product of their miss bounds, which vanishes under divergence. A countable compact dyadic cover yields the full claim.

The phase argument is distinct from the older local-packing proof. It is also checkable as an exact finite clock: the residues 2^ℓ·7 mod 10 for ℓ≥1 repeat 4,8,6,2, none returning to 7. The usual modular-table warning applies: a mod-2 or even/odd label alone would not tell you that the phase separation is uniform in the valuation depth e. It is the fixed denominator of the normalized CRT phase that makes the no-return window expand as H_e/e.
