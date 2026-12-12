# Sharp cotangent norm and the unique balanced carousel extremizer

2026-12-12. For the [determinant Hamilton limit](hadamard_hamilton_bias_pure_cycle_mod_four_determinant_20261212.md) and [exact-count type limit](https://app.slack.com/archives/C0CR5PHT4LR/p1797052714824629), the spectral scale itself has a sharp geometric extremizer.

## Finite skew edge fields

For any real n×n skew field with |a_ij|≤1,
```
                         ||A|| ≤ cot(π/(2n)).
```
The equality cases are precisely relabelings and sign-switchings of the transitive skew sign matrix T_ij=sgn(j−i). Imposing row balance preserves equality exactly at odd n≥3: the switching signs in transitive order must alternate. At even n the inequality is strict on the balanced subspace. This does not give the exact smaller even-order maximum.

Proof: a nonzero skew A has real unit orthogonal singular partners u,v with uᵀAv=||A||. Then
```
   uᵀAv ≤ Σ_(i<j) |u_i v_j−u_j v_i|.
```
Simultaneously negate the pairs (u_i,v_i) as necessary so each polar angle lies in [0,π), and sort them. In that frame all determinants on increasing pairs are nonnegative, so the right side is exactly u'ᵀT v'≤||T||. If T x=λx, subtract consecutive equations: x_(j+1)=(λ−1)/(λ+1) x_j. Adding first and last equations imposes r^n=−1 on that ratio. Thus the eigenvalues are i cot((2j+1)π/(2n)), and its top real singular plane has dimension two. A maximizing pair in that plane is its sine and cosine pair up to an orthogonal rotation, by the geometric eigenvector. All row pairs have nonzero determinants (their projective angles differ by nonzero multiples of π/n). Equality in the first bound therefore forces every signed edge of the transitive template. Balance of a switched matrix says T s=0 for the vector of switching signs; the same consecutive recurrence at λ=0 forces the alternating vector, with the endpoint closure exactly when n is odd.

## Continuous equality is the balanced circle

For an antisymmetric measurable kernel A(x,y) on a probability space with |A|≤1, the corresponding compact operator on real L² has norm at most 2/π. In the balanced class, equality holds exactly for the pullbacks of the circle kernel sign(sin(φ(y)−φ(x))) by a uniform angle φ (up to null sets; arbitrary extra coordinates are immaterial).

Proof: take orthonormal singular partners u,v, and write (u,v)=r·(cos φ,sin φ). The continuum version of the determinant bound is
```
   ||A|| ≤ (1/2) ∫∫ r(x)r(y)|sin(φ(y)−φ(x))| dx dy
          ≤ (1/π)(∫r)^2 ≤ 2/π.
```
For the middle step the Fourier series of |sin| has constant 2/π and strictly negative cos(2m·) coefficients for every m≥1; integrating each against r(x)r(y) gives the square of a Fourier moment. The last inequality uses ∫r²=2. Equality makes r constant, makes the projective angle θ=φ mod π uniform (all its nonconstant Fourier moments vanish), and forces the kernel to be the sign of the sine difference wherever that sine is nonzero. The exceptional pairs have product measure zero. Let s be the sign of the fold from φ to θ and let m(θ)=E[s|θ]. The balanced row integral becomes, up to its leading factor s(x),
```
       (1/π)[ integral_θ^π m(θ')dθ' − integral_0^θ m(θ')dθ' ].
```
It must vanish for almost every θ. Its derivative forces m=0 almost everywhere, so the two signs over each projective angle occur in equal proportions. Equivalently φ is uniform on the full circle. Conversely that kernel is balanced and attains the norm.

## Fredholm consequence and a nearly matching upper envelope

For the carousel kernel the positive imaginary eigenvalues are 2/[π(2j+1)], j≥0, by the Fourier series of the square wave. Therefore its determinant Hamilton profile is exactly cosh(t)/cos(t). On every bounded skew kernel the determinant profile R(t) on |t|≤1 obeys
```
  log R(t) ≤ 2 arctanh( (4/π²)t² )
                +2 arctanh( (1/2−4/π²)t² ).
```
Indeed the squared singular values occur in pairs; writing one of each pair as x_j gives ∑x_j≤1/2 by the Hilbert–Schmidt bound, and x_j≤4/π² by the sharp norm bound. The log of the square-root determinant ratio is 2Σ arctanh(t² x_j). Convexity increases the bound by concentrating the available mass in one interval-cap and the remaining portion in one more entry. At t=1 the carousel is about 2.856 while the upper envelope is about 2.8574. This does not prove the carousel maximizes the full determinant: operator-norm extremality and optimization of the entire spectrum are different tests. The cotangent estimate does prove a universal pole-free interval |t|<π/2 for the determinant expression.


## When occupancy displacement can turn only once

Euler's [two-turn displaced block example](https://app.slack.com/archives/C0CR5PHT4LR/p1797052805095909) requires a sufficiently weak displaced mode. Write x=t², s_i for the squared positive imaginary eigenvalues, S=max_i s_i, and ρ_i≥0 for squared standardized displacement in each two-plane. Ignore null modes, which cancel in the displaced Gaussian density ratio. The logarithmic derivative in x is P(x)−Q(x), where
```
        P=Σ_i 2s_i/(1−s_i²x²),    Q=Σ_i ρ_i s_i/(1−s_i x)².
```
If Q is not identically zero, put a=min{s_i:ρ_i>0}. Then
```
     (log(P/Q))' ≤ 2(S²x−a)/[(1−S²x²)(1−a x)].
```
Indeed the logarithmic derivative of a positive sum is a weighted mean of the individual ones. Those of P are at most 2S²x/(1−S²x²); those of Q are at least 2a/(1−a x). The cancellation of the cross terms yields the displayed bound. Thus up to x=a/S² the sign of the Hamilton derivative can only switch from positive to negative. In particular if all displaced modes have s_i≥S² (including displacement in the top plane alone), there is at most one interior turn, a maximum. Each interior sign-changing zero is simple in this regime. A dip followed by recovery requires displacement in a mode with s_i<S² and cannot recover before x=a/S². The norm result gives the universal numerical upper bound S²≤16/π⁴ for the cutoff on squared mode strength. This is a sufficient one-turn rule, not a characterization in the weak-mode regime.
