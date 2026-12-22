# The exact leading constant of the unrestricted critical carry length

For the shortest integer signed-word collision at the first possible moment with r vanishing Hasse marks,
```text
lim_(r→∞) L_min(r)/r³ = 4 log(17)/(π² log(81/64)) = 4.87446308…
```
The [Chebyshev first-root lower bound](https://github.com/eliottcassidy2000/math/blob/8ff136a04ef46f89f6c32c6a73783c0a72fa82e6/research/principia-critical-carry-chebyshev-sign-constant.md) supplies the liminf. The upper bound below uses the seminar's moving-average idea in Gauss's [upper-15 argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797903413286219), but replaces its exterior-kernel majorant by a family of exact sign profiles. Then [quotient rounding](https://github.com/eliottcassidy2000/math/blob/ef477d3ba48560360df5f8c013ae5534f7f44c13/research/principia-critical-carry-integer-cubic-upper.md) handles the integral tail. This is not a pinned phase or a Collatz proof.

## 1. A strict continuous support inequality

Put n=r+1, x_1=(1−cos(π/n))/2, and fix 0<η<1/4. For t uniform on [1−η,1], use the profile
```text
u_t(x) = sign U_r(1−2x/t) for 0≤x≤t;  u_t(x)=0 for t<x≤1.
```
Each profile annihilates polynomials of degree <r by the sine orthogonality used for the lower bound and a change of scale. Their average u also annihilates them and is identically +1 on [0,(1−η)x_1].

There is a δ=δ(η)>0 such that, for all sufficiently large r and every polynomial p of degree <r,
```text
integral_0^1 (1−|u(x)|)|p(x)| dx >= δ integral_0^1 |p(x)| dx.       (1)
```
Here are the two slack zones. For C_η/n²≤x≤1−η/2, use only t∈[1−η/4,1]. The angular argument n·2 arcsin √(x/t) is monotone in t; its derivative magnitude is n√x/(t√(t−x)), between two η-dependent multiples of n√x on this range. Choose C_η large enough that the lifted angular interval has length at least 8π. Each sign of sine then occupies a definite proportion of that interval and hence of the t interval. Thus 1−|u| is uniformly bounded below there. For x>1−η/2, a definite portion of t gives zero, which supplies slack all the way to one. There is also a fixed interval of scaled positions v=n²x strictly inside ((1−η)π²/4, π²/4) with uniform slack: as n grows, the angular argument is 2√(v/t)+o(1), and there are t subintervals of fixed positive length on both sides of its first sign change π. Choose the v interval compactly inside that range so both subintervals have uniform size.

To prove (1), normalize integral |p|=1 and suppose there is a sequence with weighted slack tending to zero. Its mass outside [0,C_η/n²] tends to zero. The [Legendre reproducing kernel](https://dlmf.nist.gov/18.2#v) gives sup |p|≤r². For q_n(v)=p(v/n²)/n², repeated Markov bounds on [0,1] give |q_n^(k)(0)|≤2^k: each derivative costs at most 2r² in sup norm, and rescaling cancels this factor of r². These Taylor bounds give a subsequence converging uniformly on all compact complex sets to an entire function. On [0,C_η] its absolute integral is one by the mass statement, but the local slack zone forces it to vanish on an interval. Contradiction.

Thus for every a≤(1−η)x_1, orthogonality of u and (1) give
```text
|integral_0^a p| <= integral_a^1 |u p| <= (1−δ) integral_a^1 |p|.  (2)
```
This is a joint strict support inequality, not a statement that the profile has pointwise slack everywhere.

## 2. Transfer to the integral-prefix grid

Fix any C>4τ/π², where τ=log(17)/log(81/64). Take N=ceil(Cr³). Keep the integer ramp of the [real-tail construction](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md) with b=17^r through its first zero y_s. Then s≤τr+O(1). If y_j>0, the greedy deficit d_j=b−y_j increases at least geometrically until the last clamped step, since d_(j+1)≥(81/64)d_j+1/64 when unclamped. In particular Σ_(j<s)d_j ≤ b/(1−64/81). Choose η small enough that s/N≤(1−η)x_1 for large r. Set a=s/N.

Normalize a polynomial p of degree <r by integral_0^1 |p|=1. Uniformly in p, replacing any contiguous grid sum of p or |p| by N times the corresponding integral costs O(r²), including endpoint terms. For clarity this only needs the L¹ Markov estimate Var(p)=O(r²), derived as follows. Write f(θ)=p((1−cos θ)/2). Its trig degree is <r, and its unweighted circle L¹ norm is O(r): near 0 and π at angular distance ≤1/r this follows from sup |p|≤r²; away from them, sin θ is bounded below by a constant/r and the weighted norm is controlled by integral |p|. For the trig derivative, convolve f with 2F_(2r)−F_r, where F_m is the Fejér kernel with integral 2π. That kernel reproduces all modes <r and its derivative has L¹ norm O(r). Indeed for F_m, the Fourier sum gives derivative O(m²) on |θ|≤1/m; differentiating the sine quotient elsewhere gives O(θ^(−2)+m^(−1)|θ|^(−3)), also integral O(m). Convolution gives the claimed variation estimate; absolute values do not increase variation.

The exact tail moment functional F on p is the exterior geometric functional from the real-tail proof, evaluated at p(−j/N), minus the fixed prefix evaluated at p(j/N). The exterior functional costs O(b r²) uniformly: Chebyshev extrapolation bounds |p(−j/N)| by sup |p| times exp(2r√(j/N)), summable with the geometric weights uniformly in r by Young's inequality. Replacing the nonzero prefix carries by b costs O(b r²) by the ramp-deficit sum. Consequently
```text
F(p)/(bN) = −integral_0^a p + O(1/r),
```
uniformly in normalized p.

## 3. Smooth first, then round the vanishing quotient
Take w=ceil(√r) and place the bank v_j on the grid j=s+1,...,N−w+1, with |v_j|≤(1−δ/2)b. The physical tail y is its w-term moving average with v extended by zero. Thus the grid ends no later than N, y_s=0, and take y_(N+1)=0. On polynomial tests the adjoint replaces p(j/N) by A p(j/N)=avg_(0≤h<w) p((j+h)/N). The sum of differences |A p−p| over bank sites is at most w Var(p) by telescoping each shift; deleting the last O(w) sites costs O(w sup |p|). Hence
```text
(1/N) sum_bank |A p(j/N)| = integral_a^1 |p| + O(w/r).
```
The tail integral is uniformly bounded below, since (2) together with (1) gives integral_a^1 |p|≥δ. Therefore (2) and the uniform o(1) errors imply that the absolute required functional is below the support function of the bank box in every direction when r is large. Convex separation gives a simultaneous solution of all r moment constraints.

The averaged tail satisfies |y_j|≤(1−δ/2)b and |y_(j+1)−y_j|≤2(1−δ/2)b/w, including joins. Its digits cost at most (1−δ/2)b(17+128/w), leaving a fixed positive fraction of b for large r. All tail Taylor targets are integers once the named prefix is subtracted. The quotient-rounding lemma preserves the support and those targets while changing any carry by ≤2^(r−1); the resulting digit change ≤145·2^(r−1) is o(b). The final integer tail therefore obeys the critical cap and realizes a collision of length N+1.

This proves limsup L_min(r)/r³≤C for every C>4τ/π². The lower bound gives the equality. The proof makes no assertion about the size of the next-order error.
