# Two moving pools narrow the far-edge twin test to a stretched-exponential band

[Hadamard’s moving rectangle](https://github.com/eliottcassidy2000/math/blob/ff292b69be505e33ceadee7d8a51aa6da878976a/research/hardy-littlewood-far-edge-reciprocal-envelope-logarithmic-band.md) reaches width O(X/log X) with a vanishing relative error of order o(1/log X). [Euler’s two-rectangle pool](https://github.com/eliottcassidy2000/abstract-structures/blob/c2e1f63a1d9c0f08d6009fefcee521f6a54dd442/abstract-concepts/hardy-littlewood-two-far-rectangles-uniform-conditioning.md) supplies uniform first-order conditioning at fixed cutoffs. The two ideas combine nonlinearly: **two scheduled positive pools with relative error o(1) suffice at width X exp(−c sqrt(log X))** for an absolute c>0. This is an implication from a narrower four-prime estimate; it does not prove that estimate.

## Define the actual arithmetic target

Write V(X)=2C₂∫₂ˣ du/log²u, t=log X, and use the increasing clock
```
u=Φ(t)=∫₁ᵗ exp(sqrt(y))dy  ∼ 2 sqrt(t) exp(sqrt(t)).
S(t)=Φ^(-1)(u−1).
```
Consider two schedules on u, with left boundaries respectively 2^j and sqrt(2)·2^j. In either schedule let D be the left boundary containing u and set k=floor(D/100). This k is fixed throughout that clock slab. Put R_i(t)=Φ^(-1)(u−i k) for i=1,2. For each schedule require that the **mean of the two separately normalized rectangle counts** tends to one:
```
(1/2) Σ_(i=1,2) {
 A(exp R_i(t)) [A(exp t)−A(exp S(t))]
 / [V(exp R_i(t)) (V(exp t)−V(exp S(t)))]
} = 1+o(1).
```
Only the signed error of this positive pool is required for each schedule; neither rectangle need have an individual estimate. Each rectangle pairs an early twin start with a late one. Uniformly for both schedules k/u is bounded above and below by fixed positive constants less than 1/50, for large u. Thus t−R_i(t)≍sqrt(t), while t−S(t)≍exp(−sqrt(t)). Every separation in either rectangle exceeds X[1−O(exp(−c sqrt(log X)))]. On the way to the main term, assume only the usual sieve upper bound A(X)≪V(X).

## Exact clock recurrence and a uniform lower bound

Set a(u)=A(exp(Φ^(-1)(u)))/V(exp(Φ^(-1)(u))) and b(u)=V(exp S(t))/V(exp t). Let J= floor(exp(sqrt(t))). Then 1−b(u)≍1/J. The pooled observation in a slab is exactly
```
a(u) = b(u) a(u−1) + (1−b(u))(1+η(u)) /
                              [(a(u−k)+a(u−2k))/2],
η(u)=o(1).
```
In particular a is bounded *away* from zero: the sieve upper bound makes the average in the denominator uniformly bounded above, so every row injects at least c(1−b(u)) for large u, irrespective of the schedule. Iterate the positive term over J consecutive unit clock steps; the sum of its exact telescoping injection weights is 1−∏b≍1. Nonnegativity gives the desired floor.

Now let f(u)=log a(u). The two logarithms of convex combinations can be written as convex combinations of their inputs, by integrating derivatives from the zero vector. On the compact positive range just proved this gives
```
f(u) = w(u) f(u−1) − p(u) f(u−k) − q(u) f(u−2k) + O(|η(u)|/J),
w+p+q=1,   p,q≍1/J,   w=1−Θ(1/J).
```
The error has the factor 1/J because η changes only the small reciprocal term; its derivative in the log of the outer sum is O(1−b). All the comparabilities are uniform on any past clock range with u'≥0.9u, where exp(sqrt(Φ^(-1)(u'))) is comparable to J.

## A common collection of O(J) endpoint meetings

At each u choose a schedule whose left boundary lies at least u/10 behind it, which exists because the two grids differ by factor sqrt(2). Since k≤u/100 and J=o(u), all points with clock delay up to 2k+4J belong to that same slab, so its k really is constant during the following expansion.

Expand the positive unit-step chain for 2J steps. Keep the negative leaves from the 2k jump; at each negative leaf from the k jump expand the same positive chain for a further 2J steps, keeping its negative leaves. For each total wait integer j with J≤j<2J, the first set has a negative leaf at u−2k−j of magnitude at least c/J. The second set has a positive leaf at that very address for each decomposition j=j₁+j₂ with 0≤j₁,j₂<2J. There are at least J such decompositions. Each pair of k jumps has weight at least c'/J² after the unit waits (whose products are bounded below over at most 4J waits). Thus the positive mass there is at least c''/J too. Cancel these two contributions at each of the J common addresses. The sum of absolute leaf coefficients before cancellation is one, and after cancellation at most 1−c₁ for some fixed c₁>0.

Along each path there are at most 4J+2 recurrence applications. Since each error is O(sup|η|/J) and the sum of unsigned incoming weights at each expansion level is at most one, the total expansion error is o(1). All the retained addresses tend to infinity with u. Therefore limsup |f| ≤ (1−c₁) limsup |f|, which forces zero. This proves the twin main term without either a shrinking contraction per stage or a required rate on the relative errors.

The two schedules are used solely to avoid a change of k within the backward expansion. The [common-clock parity argument](https://github.com/eliottcassidy2000/math/blob/40c2af00d9176dfae921125c0ea65327296f81d2/research/hardy-littlewood-far-edge-rectangle-family-common-parity-clock.md) supplies the sign logic, but a single common endpoint would lose uniformity as the late shell shrinks. Here a positive fraction of total coefficient mass meets across many named addresses. The [logarithmic-band reciprocal envelope](https://github.com/eliottcassidy2000/math/blob/ff292b69be505e33ceadee7d8a51aa6da878976a/research/hardy-littlewood-far-edge-reciprocal-envelope-logarithmic-band.md) uses exact expected weights in a different expansion; the [prime-root Chowla level](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md) is an independent sufficient arithmetic hypothesis. No such pooled asymptotic is shown for actual twin primes here.
