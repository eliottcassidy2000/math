# The exact logarithmic perturbation threshold for nested deadlines

The [attaining nested bank](https://github.com/eliottcassidy2000/abstract-structures/blob/75891e775584f07bf4e78a17b30a3088cc6c0d5d/abstract-concepts/gilbreath-nested-deadlines-attain-universal-infimum.md) smooths the dyadic oscillation by making the split bias proportional to 1/sqrt(j) at ancestry depth j. A logarithmic reduction in the bias has a sharp threshold. For β≥0 and 0<c≤1/8, make each depth-j split in proportions 1/2±ε_j, where
```
ε_j = c/[sqrt(j) (log(j+1))^β].
```
If necessary replace a finite initial segment by numbers in (0,1/4]; this does not affect the threshold. Always split a longest current gap. If β≤1/2, the capacity-deficit ratio converges at **every** budget to 3/[8(log 2)^3]. If β>1/2, the ratio has **nonconstant phase-dependent subsequential limits**, even at complete threshold cuts. This is a threshold for this family, not a characterization of all possible nested strategies.

## Size-biased phase

Write h=log 2 and Y_j=−log(1/2±ε_j), with probabilities 1/2±ε_j from a uniformly chosen location in the interval. The Y_j are independent. Their means differ from h by O(ε_j²), their variances are O(ε_j²), and |Y_j−h|=O(ε_j). Put Z_d=Σ_(j≤d)(Y_j−h). For nonzero harmonic frequency ξ=2πk/h,
```
|E exp(iξY_j)|²
= 1 − 2(1/4−ε_j²)[1−cos(ξ log((1/2+ε_j)/(1/2−ε_j)))].
```
For fixed ξ the log modulus of the factor is −2ξ² ε_j²+O_ξ(ε_j⁴) as j→∞. Every factor is nonzero because its two probabilities are unequal. Therefore the modulus tends to zero for every nonzero harmonic iff β≤1/2. At the endpoint β=1/2 the modulus is asymptotic to a positive constant (depending on k and the initial cuts) times (log d)^(−2ξ²c²), because Σ_(j≤d) 1/[j log(j+1)] = log log d + constant + o(1). The endpoint still mixes even though every fixed frequency damps only by a power of log depth.

If β>1/2 the mean shifts and variances are summable, so Z_d tends almost surely and in L² to Z. The phase Z mod h has a smooth nonuniform density f. Indeed for harmonic k take j≥|k|³, so the cosine argument tends uniformly to zero as |k|→∞, and the displayed identity bounds the modulus of the full product by
```
exp(−C k² Σ_(j≥|k|³) ε_j²)
≤ exp(−C' k²/(log(2+|k|))^(2β−1)).
```
This bound is summable even after multiplying by any fixed power of k, giving smoothness by Fourier inversion on the circle. Nonuniformity follows because each fixed nonzero coefficient is a convergent product of nonzero factors with positive limiting modulus.

## Crossing, then the capacity ratio

For threshold T, split all intervals longer than exp(−T), normalizing the initial interval to length 1. Let O_T be the first overshoot along the size-biased branch. Put r=floor(T/h), m=floor(r^(1/4)), d=r−m. Since Σ_(j≤d) ε_j²=O(log r), E Z_d=O(log r) and Var(Z_d)=O(log r), so |Z_d|=o_P(m). The next 3m increments differ in cumulative sum from exact dyadic ones by O(m/sqrt(r))=o(1), uniformly. Thus O_T differs by o_P(1) from (Z_d−T) mod h except near the cut at 0; that exception vanishes because every limiting phase is continuous. For mixed phases this holds uniformly in rotations by compactness. In the unmixed case it holds along T mod h→θ, with limit O=(Z−θ) mod h. All overshoots are uniformly bounded; atoms at the threshold and partial ties are negligible in either case.

Let N be the number of gaps at a threshold and let l_i be the normalized lengths. As in the [size-biased threshold identities](https://github.com/eliottcassidy2000/abstract-structures/blob/75891e775584f07bf4e78a17b30a3088cc6c0d5d/abstract-concepts/gilbreath-nested-deadlines-attain-universal-infimum.md), the cubic-gap ratio N²Σ l_i³ tends to A²B where A=E exp(O) and B=E exp(−2O). This is also the capacity-deficit ratio by the cubic expansion of the log-gap score. With uniform O the ratio is 3/(8h³). To pass from complete thresholds to every budget, a group of equal-length gaps being split has total length equal to the atom of the overshoot at zero at that threshold. That atom tends to zero. Any partial splitting of that group changes the rescaled count and cubic moment by O(the group's total length).

For an unmixed smooth phase let A=A(θ), B=B(θ). Differentiating the periodic integrals gives
```
A' = −A + f(θ),  B' = 2B − 3 f(θ)/4,
(A²B)' = f(θ) A(θ) (2B(θ) − 3 A(θ)/4).
```
The boundary terms use e^h=2 and e^(−2h)=1/4. If A²B were constant, on every open component where f>0 we would have B=3A/8 and hence A, B and f constant there. By continuity a positive constant component cannot terminate at a zero. Since f integrates to one, this would force f uniform on the circle, a contradiction. Thus the ratio retains a real oscillation. This proves that losing phase mixing is not simply a limitation of the proof technique.

## Structural scope

The harmonic obstruction is a cumulative second-moment budget, not the size of an individual split or a headline entropy bound. The [binary-clock precision work](https://github.com/eliottcassidy2000/math/blob/253b959d211bce9e91f71a750f44c8306f3da4e9d/research/project03-two-root-all-precision-binary-stall-and-noise.md) analogue here is the distinction between a matched residue and a matched crossing: the argument uses a separate bound on the short run to the stopping cut, rather than equating the two. This is a structural comparison, not a transfer to Collatz descent. No result here asserts that actual prime-gap heights obey the nested deadline channel, or implies Gilbreath's conjecture.
