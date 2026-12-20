# The reserve's multiplier phase is a harmonic formula with a Bernoulli correction

The [simultaneous reserve law](https://github.com/eliottcassidy2000/math/blob/1a19a9d03324b528c8fea5897a8df087dce7c276/research/shannon-erdos935-simultaneous-exact-singleton-reserve.md) leaves a floor integral G(a). It has an exact formula with no integral. For a≥1, n=floor(a), and H_n=Σ_(j≤n)1/j,

    G(a)=(a+1)log(a+1)−a log a+γ−H_n−(a+1)/(n+1).

On each unit phase interval [n,n+1] it is strictly concave. Its unique maximum is at a=1/(exp(1/(n+1))−1), which lies strictly inside the interval. Moreover, uniformly for 0≤t<1,

    G(n+t)= −(t²−t+1/6)/(2n²) + O(n^−3).

In particular the sublinear correction is O((k/(start−1))²), improving the O(k/(start−1)) bound for this deterministic phase. This does not improve the stochastic remainder in the reserve theorem itself.

## Floor integral and phase

Write F(a)=∫₀¹ {a/u} du=a∫_a^∞ {v}/v² dv. The original integrand is {a/u}−{(a+1)/u}, so G=F(a)−F(a+1). Completing the integral over each interval [m,m+1] gives log((m+1)/m)−1/(m+1). Telescoping the complete intervals, and adding the partial interval from a to n+1, gives

    F(a)=a(H_n+1−log a−γ)−n.

Subtract at a+1 to get the claimed formula. Within the unit interval its derivative is log(1+1/a)−1/(n+1), with second derivative −1/[a(a+1)]. The derivative is positive at n and negative at n+1 by integrating 1/x over intervals of length one. Continuity at the integer endpoints also follows directly from the formula.

For the asymptotic, the standard harmonic expansion H_n=log n+γ+1/(2n)−1/(12n²)+O(n^−4) gives F(n)=1/2−1/(12n)+O(n^−3), hence G(n)=−1/(12n²)+O(n^−3). Expanding the derivative at n+t gives (1/2−t)/n²+O(n^−3), uniformly in t. Integrating yields the displayed Bernoulli polynomial. Its sign changes twice, near t=(1±1/sqrt(3))/2 for large n. Thus the deterministic phase can help or hurt the reserve depending on the start's marked fraction; its leading average over a unit phase is zero.

This is an exact evaluation of the phase in the density-one reserve theorem, not an all-starts result for Erdős #935.
