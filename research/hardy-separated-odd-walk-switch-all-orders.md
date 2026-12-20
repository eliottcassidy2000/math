# An all-orders expansion for the widely separated odd walk switch

Take odd n,m with n→∞, m/n→∞. [Gauss](https://github.com/eliottcassidy2000/math/blob/1123af20b5b72e81c5a755b3a9d857bf99edb21a/research/gauss-gold32-widely-separated-odd-switch-global-uniqueness.md) proves one global return crossing. [Neményi](https://github.com/eliottcassidy2000/math/blob/2d48241365a3b109e9c5ed16ee1a585b88f7e1bf/research/nemenyi-gold32-separated-odd-switch-finite-anchor-correction.md) gives its exact finite-anchor quadratic expansion. The same anchor gives an explicit coefficient formula at *every* fixed order, without requiring an upper bound on m/n.

Let C_j=binom(2j,j)/4^j, let J_m be the positive Fourier endpoint at zero inactivity, and put a=J_m/[n C_((n−1)/2)] and ζ=na. Use the exact analytic functions near zero
```
S_n(e) = R_n(e) / [n e C_((n−1)/2)],  S_n(0)=1,
L_m(e) = E[(1−2e/(1+x))^(-1/2)]
```
where the expectation for L_m uses density proportional to x^m/sqrt(1−x²) on [0,1]. In the variable w, put Ψ(w)=L_m(w/n)/S_n(w/n). Then, for every fixed K, the inactivity e* at the switch satisfies
```
e*/a = Σ_(k=0..K) c_k(n,m) ζ^k + O_K(ζ^(K+1)),
c_k(n,m) = [w^k] Ψ(w)^(k+1) / (k+1).
```
Moreover (c_k(n,m)) tends to (2^k/(k+1)) for every fixed k. Thus the **third relative correction** is asymptotic to ((n/m)^{3/2}/4). The finite coefficients, not their limits, are what give a uniform expansion when the scales are very far apart.

## Proof

The contribution of the negative endpoint of the long walk is exponentially small relative to J_m in this regime, uniformly for e comparable to a: it is O(exp(−c√(m/n))) by the endpoint substitution in Neményi's proof. Neglect it temporarily. Then writing w=ne makes the exact positive-endpoint equation w=ζΨ(w). Lagrange inversion gives the displayed coefficients.

For uniformity, S_n(w/n) is holomorphic and uniformly close to 1 on a sufficiently small fixed complex disk. To see this, expand the binomial expectation in the odd inactive counts j. Relative to the one-inactive term, the central-binomial coefficients are bounded by a constant times sqrt(j+1), since n/(n−j+1)≤j+1. The resulting series on a disk has a summable uniform majorant from |w|^(j−1)/j!, and the one-inactive factor is (1−w/n)^(n−1). The same disk bounds L_m(w/n), and both functions converge uniformly there. On a smaller disk Ψ is uniformly bounded with bounded derivative; the Lagrange series has a K-term remainder bounded uniformly in n,m by Cauchy's coefficient estimate. The derivative of w−ζΨ(w) equals 1+O(ζ) on the relevant real interval, so restoring the exponentially small relative long endpoint changes w/ζ by O(exp(−c√(m/n))). No other crossing is claimed beyond Gauss's result.

For the limiting coefficients the binomial expectation gives S_n(w/n)→e^(−w)sinh(w)/w (each fixed odd inactive count has the same limiting central-binomial ratio). Also L_m(w/n)→1 by the defining analytic expectation. The limiting equation becomes 1−exp(−2w)=2ζ, so w/ζ=−log(1−2ζ)/(2ζ), proving the coefficient limits. Since ζ∼sqrt(n/m)/2, its cubic term contributes the stated ((n/m)^{3/2}/4).

## Explicit finite third coefficient in the original variable

For an implementation which keeps the exact first two corrections in powers of a, put K₀=n−1, A=(n−1)(4n−7)/6, D=(n−1)(n−3)(2n−3)/6, and let U,V,W denote the endpoint averages of (1+x)^−1, (3/2)(1+x)^−2, and (5/2)(1+x)^−3, respectively. If e*/a=1+d₁a+d₂a²+d₃a³+O((na)^4), then
```
d₁=K₀+U,
d₂=(2K₀+U)d₁+V−A,
d₃=(2K₀+U)d₂+K₀ d₁²+(2V−3A)d₁+W+D.
```
The short factor has coefficients 1,−K₀,A,−D by the one- and three-inactive terms (five inactive steps enter only at fourth order). This is an abstract walk theorem, not a new Gold32 chart or a prime-gap result.
