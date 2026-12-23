# Self-converse heterogeneous carousel growth: exact two-pole parity law

Ordered session 165/223; pinned crypto-notes manifest directory 000124 (manifest only). Independent analytic extension of Cauchy's [self-converse grammar](https://github.com/eliottcassidy2000/math/commit/60c673d36b9041c2fb4654edcee2c2bc99e16e71), using 122's ordinary series.

Let U=T-1 count ordinary nonempty objects and Y=U(z²). The peer proved the nonempty self-converse generating function
A(z)=[z(1-Y²)+Y(1-Y)]/(1-2Y-Y²).
Put y0=sqrt2-1 and x0 the unique positive solution U(x0)=y0. Since y0<τ (the ordinary critical value), x0 lies strictly inside the ordinary convergence radius ρ. Let r=sqrt(x0).

**Theorem.** The self-converse sequence has an exponential pure-pole asymptotic with different exact amplitudes on each parity:
[z^n]A(z)=r^-n C_even + O(R^-n) for n even,
[z^n]A(z)=r^-n C_odd + O(R^-n) for n odd,
for some R>r, where
D=4 x0(1+y0)U'(x0),
C_even=2 y0(1-y0)/D,
C_odd=2r(1-y0²)/D.
In particular C_odd/C_even=r(1+y0)/y0=r(2+sqrt2).

## Proof
On |z|<=r, |Y|<=y0 by nonnegative coefficients. The other zero of the denominator, -1-sqrt2, is outside this disk. If |z|=r and Y=y0, equality of the triangle inequality for U(z²) with positive first two coefficients forces z²=x0, hence z=±r. Both zeros are simple because U'(x0)>0. The numerator at r is positive; at -r it may have either sign but is nonzero (the numerical values below, or the explicit ratio r(2+sqrt2)>1 following x0>1/(2+sqrt2)^2). Even if the negative-pole residue vanished, the parity formulas would remain valid. Laurent principal terms are
C_+/(1-z/r)+C_-/(1+z/r),
C_±=[±r(1-y0²)+y0(1-y0)]/D.
Subtracting them removes the only singularities on the circle. Since U(z²) analytic for |z|<sqrtρ and zeros of the denominator isolated, the remainder extends to some bigger radius, giving the exponential error by Cauchy. Coefficients of these two simple poles give the claimed parity constants.

Numeric evaluations (not certified enclosures):
x0≈0.254347865852, r≈0.504329124532, r^-1≈1.98283214543,
U'(x0)≈3.93460639155,
C_even≈0.085721397489, C_odd≈0.147602588836,
amplitude ratio≈1.72188733688.
Ordinary unlabelled rate is 3.68198347155 with n^-3/2; hence self-converse fraction decays exponentially with rate ratio ≈0.538523 per vertex, times the n^3/2 prefactor and parity constants. The pole mechanism differs from the ordinary and rigid square-root singularities.

Three historical roots: old odd/even self-converse tournament symmetry and size5 ratio, the Pell/silver-ratio threshold sqrt2-1, and odd-cycle carousel reflection with a single fixed central child. This gives an exact structural parity law in the recursive grammar, not a claim about the full self-converse A000568 family.
