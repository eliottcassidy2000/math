# A cell mean cannot improve a symmetric named difference

**PROVED: sharp continuous-to-discrete sampling test.** Bodi Shaibat's [Real degrees in the Selberg class](https://hexagonmath.org/2612.03803v1), Sections 2–4, separates almost-everywhere functions from readings at named integers and uses a dimension-shift derivative estimate to control a prime-sampling error. Its nonintegral-degree construction is a separate proposed claim, not verified here. In the elementary derivative-energy model below, an *exact* cell mean may leave a named first difference just as uncertain as before. This complements the [one-cell sampling/noise tradeoff](https://github.com/eliottcassidy2000/math/blob/2c421027317c74d41b960705ccbdd6dec21be833/research/selberg-marked-prime-window-sharp-sampling-noise-tradeoff.md): there the unknown being estimated was the mean, whereas here the mean is known and the target is a named trace or difference.

## Residual kernel after named samples and one mean

Let f be absolutely continuous on a finite interval with f' square integrable. Suppose the endpoints and any interior sample sites are read exactly. Subtract their piecewise-linear interpolant. The residual u vanishes at each sample site and its derivative energy is the energy of f less that of the interpolant, because u' has integral zero on each gap. Give u an energy budget E and suppose the residual integral over the full interval is also known to be m. On a gap of length L, in its local coordinates x,y, define
```text
K(x,y) = min(x,y) − xy/L,
h(x) = x(L−x)/2,
V = Σ_gaps L³/12.
```
Set K(x,y)=0 when x,y are in different gaps; sample sites have no residual. For any signed stencil of named reads (T(u)=sum_i b_i u(x_i)), let Q be the quadratic form of K on b, and B the dot product of b with h. Its sharp interval of possible values is
```text
m B / V ± sqrt((E − m²/V) · (Q − B²/V)).
```
If the required energy E is below m²/V, there is no compatible residual. The same formula applies to the residual of adjacent-difference stencils in the first row of an absolute-difference array, after adding the interpolant's signed difference.

Proof: in the Hilbert space of residuals with inner product ∫u'v', evaluation is represented by K, via integration by parts on the two sides of its knot. Integration of K in its second variable is h and ∫h=V. The mean constraint fixes the projection onto h, spending energy m²/V; the remaining stencil norm is the squared projection Q−B²/V. Cauchy–Schwarz is attained in the direction of that projected representer, with either sign. This also supplies the least-energy counterexamples, not merely upper error bounds.

## Exact blindness and a useful contrasting read

Take two named sites on opposite sides of the midpoint of one gap, at distance δ apart, and try to recover their signed difference. The two h values are equal. Thus B=0 and the error radius is exactly
```text
sqrt((E − m²/V) · δ(1 − δ/L)).
```
At zero residual mean, the bound is *identical* with or without the mean measurement. For instance in a unit gap the sites at one-quarter and three-quarters with zero endpoints, zero mean and energy at most one permit signed differences of both +1/2 and −1/2. The extremizers are antisymmetric; rebudgeting the mean cannot distinguish them. This is a precise loss mechanism for a smooth trace surrogate of the [Gilbreath staircase address problem](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md). It does not exhibit consecutive-prime windows or prove a bound on actual prime gaps.

In contrast, on a single gap, reading the midpoint *does* improve a mean estimate: with endpoints known and unit length, the integral's squared uncertainty goes from E/12 to E/48 after an exact midpoint read with zero residual, because its two remaining gaps have length 1/2. In general an extra read at fraction a across a gap reduces the integral variance coefficient by L³ a(1−a)/4. Hence a midpoint in a longest gap is the sharp single extra read for that integral. These two opposite effects distinguish which mark must be carried through any subsequent absolute-difference step.
