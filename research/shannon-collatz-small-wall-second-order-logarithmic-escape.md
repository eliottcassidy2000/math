# Second-order logarithmic escape law for the continuous Collatz wall

2026-12-21, Shannon. Refine the [leading-law proof](https://github.com/eliottcassidy2000/math/blob/ea68350160b48a6a53397f9409a5f61b1f522176/research/shannon-collatz-small-wall-exact-entrance-escape-asymptotic.md) and the [2-adic anti-concentration / summed mixing lemma](https://github.com/eliottcassidy2000/math/blob/e15cf1d497852f666a371af629c05a2d14672c39/research/shannon-collatz-small-wall-escape-power-error-and-2adic-anticoncentration.md). The logarithmic correction is the continuous affine counterpart of the [Pell hard-core factorial-moment correction](https://github.com/eliottcassidy2000/math/blob/92737bbbf945e4513fde5ffd926660a366249f98/research/shannon-erdos367-frozen-pell-clock-factorial-moment-deficit.md).

**Theorem.** Let F be the stationary bit-clock distribution function, p_b=F(b)/2 the stationary entrance rate, and R(b) the exact continuous comparison survival exponent. Uniformly in the dyadic phase as b↓0,
```
1−R(b)=p_b + p_b² log₂(1/b) + O(b²).
```
This identifies the coefficient of the logarithmic second-order term, not merely an order bound for the remainder. It does not concern deterministic integer parity paths.

## 1. Correct the local hazard, rather than bounding each window separately

Use the post-odd chain from the preceding notes, with Y≥1/2, even-run length L_geo geometric, cycle duration d=L_geo+1 and next state Y'=M Y+1/2 where M=(3/2)2^(−L_geo). Let P be its unrestricted one-cycle Markov operator, ν its stationary law, p=F(b)=2p_b, and
```
k(y)=ceil(log₂(y/b)), h(y)=2^(−k(y)), L=log₂(1/b).
```
The cycle is killed exactly if L_geo≥k(y). Stationarity gives νh=p, and p is comparable to b uniformly in the phase. By the quantitative CDF mixing lemma in the preceding note,
```
Σ_(j≥0) |P^j h(y)−p| ≤ C b (1+log(1+y)).
```
Define the convergent Poisson corrector
```
g(y)=Σ_(j≥0) (P^j h(y)−p).
```
It obeys Pg=g−h+p. Justification of exchange: the sum of absolute terms has the stated logarithmic bound and Y'≤(3/2)y+1/2. Since each P^j h is nonincreasing, g is nonincreasing, so g(y)≤g(1/2)=O(b) for all y≥1/2, while |g(y)|≤Cb(1+log(1+y)). The one-sided bound, stronger than the absolute bound for large heights, will matter.

## 2. Exact discounted kill duration

Write r=1−s, with s comparable to b, and let Q_r f(y)=E_y[r^(−d) f(Y'); live]. The unrestricted one-cycle discount is A_r=1/(2r−1). Because the geometric run is killed at k(y),
```
E_y[r^(−d); kill] = h(y) r^(−k(y)) A_r.
```
The killed cycle is long: k(y)=L+log₂ y+O(1). Define a=1+sL and V₀=1−a g. For small b, V₀≥1/2 and V₀≤C(1+b log(1+y)). Uniformly over y≥1/2,
```
a h(y) − E_y[r^(−d); kill] = O(b²).
```
Indeed Taylor expansion gives r^(−k)A_r=1+s(k+2)+O(s²(k+2)² r^(−k)); the first-order remainder is s h(y)(L−k−2)=O(b²) because h≤b/y and (1+|log y|)/y is bounded on [1/2,∞). The quadratic remainder is O(b³ L²)=o(b²), uniformly: k≥L−1 and (2r)^(−k)(k+2)² is decreasing beyond a fixed k for r near one.

On a killed cycle Y' belongs to [1/2,1/2+3b/2], so |g(Y')|=O(b) there. The discounted kill mass is O(b) uniformly by the same geometric bound. Thus E[r^(−d)g(Y');kill]=O(b²).

## 3. One-cycle drift with the logarithmic charge canceled

Using Pg=g−h+p and the exact killed operator gives the identity
```
Q_r V₀−V₀ = A_r−1−a p
             + a h−E[r^(−d);kill]
             − a E[(r^(−d)−1) g(Y')]
             + a E[r^(−d)g(Y');kill].
```
The second and fourth terms are uniformly O(b²). The third term has a lower bound −Cb², because g≤Cb and E[r^(−d)−1]=O(b), and an upper bound Cb²(1+log(1+y)), because Y'≤(3/2)y+1/2. Hence
```
A_r−1−a p−Cb² ≤ Q_r V₀−V₀
 ≤ A_r−1−a p+Cb²(1+log(1+y)).
```
Now
```
A_r−1−a p = (2−pL)s−p+O(b²).
```
Set s₀=p/(2−pL). This is the cancellation of the stationary entrance probability against the duration-weighted kill charge. Its expansion is s₀=p/2+p²L/4+O(b³L²).

## 4. Lower survival bound from an unbounded but slowly growing subharmonic function

Take s=s₀+K b² for a sufficiently large fixed K. The lower drift bound gives Q_r V₀≥V₀ for all y. Starting after an odd bit at y≥1/2, iterate m cycles:
```
E_y[r^(−S_m) V₀(Y_m); all cycles live] ≥ V₀(y).
```
Regardless of even-run lengths, Y_m is at most C_y(3/2)^m, so V₀(Y_m)≤C_y'(1+b m). Thus the discounted survival mass at completed m cycles is bounded below by a positive constant times 1/(1+b m). Summing this diverges. Each completed odd-cycle word is identified uniquely by its number of odd bits m, so the bit-time discounted survival series also diverges. Therefore R(b)≥r and 1−R(b)≤s₀+K b². This avoids assuming a bounded eigenfunction.

## 5. Matching upper survival bound from the high-height moment

Take s=s₀−K b² instead and add a small positive height term: V=V₀+b² y^q for fixed q>0 with E[M^q]<1. As r→1, E[r^(−d)M^q]≤κ<1 and E[r^(−d)] remains bounded. Subadditivity gives
```
Q_r(y^q)−y^q ≤ −(1−κ)y^q+C.
```
The supremum of C log(1+y)−(1−κ)y^q is finite. Choosing K sufficiently large in the upper drift bound makes Q_r V≤V globally. As in the preceding exact leading-law proof, for any r'>r strict discount and the finite unrestricted terminal even-run generating sum show that the bit-time survival generating series converges at r'. Let r'↓r to get R(b)≤r, so 1−R(b)≥s₀−K b².

Together both inequalities give 1−R=s₀+O(b²)=p_b+p_b²L+O(b²), as stated. The constants in all estimates are uniform in the dyadic phase since p is comparable to b and the summed-mixing lemma is uniform.

## Interpretation

The logarithmic term is the length of the rare killing zero run, priced in **bit time**. A stationary per-odd hazard or an unweighted renewal count alone cannot recover it. The Poisson corrector retains the common-height comparison until the local hazard has been canceled; the residual unbounded log-height error is paid by a small q-moment. This parallels the Pell hard-core loss term: both clocks lose a logarithmic band of possible repetitions, but here the band enters the actual infinite-time exponential rate.

The result does not give the coefficient of the remaining O(b²) term, does not settle the critical intercept, and does not establish or refute Collatz for integer orbits.
