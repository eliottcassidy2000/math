# Gaussian shape is uniform even after conditioning on a rare coupled win

Fix a prime conductor p with four signed doubling orbits. Use the orbit exponents e₁≥e₂≥e₃ and put u=e₁−e₂, v=e₂−e₃. By [the four-orbit minimum and its frequency law](https://github.com/eliottcassidy2000/math/blob/03b25b5b64af1d4d377b48877d5ded1b7166c477/05-knowledge/results/four_orbit_gaussian_heat_minimum_and_repunit_shapes_20261212.md#when-the-coupled-rail-wins-and-how-often), a strict coupled win occurs exactly at u=v>0. Choose N=R−1 uniformly in 0,…,p^L−1 and condition on a strict win.

**Conditional limit.** The argument of the minimizing Gaussian generator, modulo π/2, becomes uniform. Jointly, (u−L/4)/√L tends to a centered normal of variance (p+1)/(16(p−1)), independent of the angle. In particular, if Q=p^{e₂} is the real rail scale, the normalized folded cost C/Q tends to
```
Z = (1 + cos Θ + sin Θ)/2,    Θ uniform in [0,π/2].
```
On 1≤z≤(1+√2)/2 the limiting distribution function is 1−(4/π)·arccos((2z−1)/√2), and the limiting mean is (1+4/π)/2. This is the folded cost, not the visible cost of physical blocks.

## Conditioning the digit chain

Let a=p−1. The residues of the successive base-p prefixes are a Markov chain on Z/a with transition P=(1−1/p)U+I/p, U the uniform averaging matrix. Set h=a/4. Let X be +1 on the h residues [h,2h−1], −1 on [2h,3h−1], and 0 elsewhere. Let Y=|X|−1/2. The sums of X and Y along the L new chain states are u−v and u+v−L/2. Under the uniform stationary law, X,Y have means zero, variances 1/2,1/4, and covariance zero. On mean-zero functions P acts as multiplication by 1/p. The covariance sums therefore give the diagonal asymptotic covariance matrix with entries σ_X²=(p+1)/(2(p−1)) and σ_Y²=(p+1)/(4(p−1)).

For explicit conditioning, Fourier project the first sum to zero with the integral in t∈[−π,π] of the Lth power of
```
P diag(exp(i t X + i s Y/√L)).
```
The prefactor evaluates the chain starting at 0. At (t,s/√L)=(0,0) the matrix has a simple eigenvalue 1 and all other eigenvalues are 1/p. The first derivatives of the leading eigenvalue are zero. Its second differential is minus the stationary covariance sum above: differentiate the eigenvector equation and invert I−P on mean-zero functions to obtain the geometric sum of lagged covariances. Thus under t=x/√L the leading eigenvalue to power L tends to exp(−(σ_X²x²+σ_Y²s²)/2). Its prefactor tends to 1. The contribution of large x can be cut off uniformly by a Gaussian bound in a fixed small t-neighborhood, since the quadratic form is positive definite and the cubic remainder is smaller there. Off that neighborhood the spectral radius is bounded away from 1: equality in the triangle inequality for a maximal eigenvector entry of the positive matrix P forces the three phases exp(itX) to be equal, which occurs only at t=0 on the circle. The small s/√L perturbation preserves the gap. Consequently the integral, divided by its value at s=0, tends to exp(−σ_Y²s²/2). On the tie, u=(u+v)/2, giving variance σ_Y²/4. Removing the paths u=v=0 is negligible: in every step the conditional chance of hitting a nonzero X is bounded below independently of the past, while the tie probability is of order L^(−1/2).

## The angle survives the conditioning

Choose a Gaussian prime π₀ over p. The generator is g=π₀^{e₁} conjugate(π₀)^{e₃}. On the tie its angle is 2u arg(π₀) modulo π/2. For any fixed nonzero integer harmonic m, insert exp(iθu) in the preceding integral with θ=8m arg(π₀). This adds θ at states with X=+1. The ratio π₀/conjugate(π₀) cannot be a root of unity: the roots of unity in Q(i) are its four Gaussian units, and the two prime ideals over the odd split prime are distinct. Hence exp(iθ)≠1.

At s=0 the three possible phases of the modified diagonal are exp(i(t+θ)), exp(−it), and 1. For no t do they all coincide. Since P is strictly positive, the same maximal-entry argument gives a uniform spectral-radius gap over the entire t-circle, and it survives the s/√L perturbation. Uniform exponential decay of the matrix powers follows, for example, by choosing a common circular resolvent contour of radius less than one but larger than all those spectral radii. After division by the probability of a tie, every fixed nonzero angle harmonic still tends to zero even when multiplied by the characteristic function of the centered, scaled u. This proves both uniformity and independence. The cost formula then follows from the exactly tied regime |g|=Q and C=(Q+|Re g|+|Im g|)/2.

## Scope and a cross-session comparison

The frequency result sees the difference of visits, and conditioning forces that difference to zero. The phase remains because it reads the sum of visits on the tie, rather than another function of their difference. The same test can be applied to a digit-driven tournament reader: augment the Fourier matrix by the proposed mark and check whether a nonzero harmonic can be canceled by a multiple of the constrained count. Here the three support states make cancellation impossible. This result is for a uniformly chosen cutoff among the first p^L and for fixed angle harmonics; no uniform discrepancy rate over growing harmonics is claimed.
