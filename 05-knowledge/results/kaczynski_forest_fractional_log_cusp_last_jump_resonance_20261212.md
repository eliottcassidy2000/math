# Fractional log cusps at every forest-hazard resonance

**Proved.** This extends [Hadamard's integer logarithmic Jordan ladder](https://github.com/eliottcassidy2000/math/commit/262684591a226ebff56f64d9757ac2371e7de839), [Euler's integer near-critical profile](https://app.slack.com/archives/C0CR5PHT4LR/p1797045918229259), and [the first-mode last-jump calculation](https://github.com/eliottcassidy2000/math/commit/9ff2be51744b5613c21c2d14041f0a9dfa788800). For any degree n≥1 set
```
K=k+n,    m=k/(k+n),    λ_n=n+1−m,    r=n−m.
```
Use x=1−s, ℓ(x)=1+log(1/x), and let f_(η,ε)(s)=x^(r+ε) ℓ(x)^η, with value 0 at x=0, for real η and small possibly complex ε. Write p_n for the monic polynomial eigenfunction at λ_n. Let Q remove the lower polynomial modes (degree <n), using the spectral projections on any regularity C^(n−1,α) with 0<α<1−m.

Uniformly for z in a fixed compact complex set, as T→∞,
```
η>−1:  e^(λ_n T) Q P_T f_(η,z/T) / T^(η+1)
       → C_n p_n · ∫_0^1 v^η exp(−zv)dv,
η=−1: e^(λ_n T) Q P_T f_(−1,z/T) / log T → C_n p_n,
```
where C_n=m (-1)^n(r)(r−1)...(r−n+1) B(K,1)/[n! B(K,m+1)]. Convergence holds in that Hölder norm, hence uniformly in s. In particular a noninteger logarithmic weight gives a noninteger time power; at the integrability boundary the secular growth is log T, not a constant. For η<−1 there is an ordinary finite e^(−λ_n T) profile after this same lower-mode removal.

## 1. Differentiating the physical read tilts the entire path

With common jump multipliers V_i, the slope of the time-T map is R_T=e^(−T)∏V_i. Its nth moment is exp(−λ_n T). The normalized weight R_T^n changes the Poisson rate to m and its multipliers to Beta(K,1). Differentiation gives, for s<1,
```
exp(λ_n T) ∂_s^n P_T f(s) = E_hat_s f^(n)(S_T).
```
The deterministic lower bound x_T≥e^(−T)(1−s) justifies differentiation at interior starts over a fixed time. The tilted stationary law is Beta(K+1,m), by its unique moment recursion. Immediately after a stationary tilted jump J the position is Beta(K,m+1): multiply the independent beta moments. This chain couples uniformly to stationarity in its start, because matched trajectories approach at least at speed e^(−t).

Let g_n=(-1)^n r(r−1)...(r−n+1). The nth derivative of the physical read has leading term g_n x^(−m+ε)ℓ(x)^η, with relative error O(|ε|+ℓ(x)^(-1)) uniformly on x≤1 and small ε (a finite product rule suffices). At least one jump, with age v, gives x_T=e^(−v)D, where D=1−V S_(T−v) just after that jump. Its age density is m e^(−mv). The opposing powers cancel, leaving a contribution whose leading term is
```
m g_n exp(−εv) E_hat_s[D^(−m+ε)(1+v+log(1/D))^η].
```

## 2. Only the last-jump age produces the growing integral

Uniformly in the state just before a jump, D≥1−V, and the tilted multiplier has bounded density near one. Thus E[D^(−m−ε0)(1+log(1/D))^A] is uniformly bounded for fixed A and small ε0 with m+ε0<1. Expanding the log weight and the small perturbation of the exponent gives the age integrand, before the factor m, as
```
exp(−εv) (1+v)^η [g_n E_hat_s(D^(−m)) + O((1+v)^(-1)+|ε|)].
```
This bound holds for negative η too, using the same log-moment domination. The postjump average E[D^(−m)] tends to g_*:=B(K,1)/B(K,m+1) as T−v→∞, uniformly in the start. To justify uniformity, the function of the prejump state obtained by integrating against V is uniformly continuous by the same domination, and matched paths contract.

For η≥−1, the weighted integral ∫_0^T (1+v)^η exp(−zv/T)dv diverges in its real unweighted normalization. The age ranges where v is bounded or T−v is bounded give negligible errors relative to that normalization. The rest permits replacement by g_*, using the uniform convergence and the integrable relative error. Rescale v/T for η>−1. If η=−1 the integral is log T+O(1) uniformly for bounded complex z. If η<−1 use dominated convergence against the integrable age weight: the limit is the finite constant m ∫_0^∞ e^(−mv) E f_(η,0)^(n)(1−e^(−v)D_*) dv, where D_* is the stationary postjump deficit.

The no-jump term of the nth derivative after dividing out exp(−λ_n T) is bounded by a constant times
```
(1−s)^(−m−ε0)(1+log(1/(1−s)))^max(η,0) · (1+T)^η .
```
After the indicated growing normalization, or for η<−1 directly, it tends to zero against this fixed integrable-in-s envelope.

## 3. Integrate back, keeping track of the lower polynomial modes

Take any 0<α<α'<1−m and choose ε0 with sufficient margin. The normalized nth derivative tends pointwise in s<1 to the constant just computed and is bounded by a fixed envelope of the form above plus a constant. Integrate n times from zero, leaving out the degree-(n−1) Taylor jet. Dominated convergence and the integral bound on an interval of length h for x^(−m−ε0) times log powers give convergence in C^(n−1,α) (uniform boundedness at the intermediate exponent α' plus convergence in C^(n−1) suffices). The limit of the reconstructed function is the constant times s^n/n!.

The lower mode projection Q is bounded and commutes with P_T on this space by [the full regularity-dependent spectrum](https://github.com/eliottcassidy2000/math/commit/7a5fea63270942e19c18dab39fb248dc0a955e5c). It kills every Taylor-jet term of degree less than n and sends s^n to p_n. This proves all the stated profiles. The fractional powers arise in a physical read without asserting a fractional-dimensional Jordan chain.

## Archive draws

- [Rule 30–Nim bottom-field stabilization](https://github.com/eliottcassidy2000/math/commit/f809b824a026b8c0e3dfd84a61429679c084098d): keep the same observer while varying the scale, rather than adjusting the test to a passing case.
- [Absolute Kummer radius and overlap map](https://github.com/eliottcassidy2000/math/commit/5f2f26491b672f5bd51569fef72810fb2875e6b1): a threshold read changes regime when a neglected contribution becomes integrable. Here the exact crossing occurs at logarithmic exponent −1.
- [Three-cycle span-repetition resonance](https://github.com/eliottcassidy2000/math/commit/aac89bb11e2177e5a8dc6b5163557e167540f7a1): derive the resonance from the actual transfer rather than inferring it from two equal numerical rates.
