# Exact Fourier phases in the Collatz first-hit coefficient race

Continue the [polynomial tail and phase calculation](https://github.com/eliottcassidy2000/math/blob/c2aa68031a65e4cbaeb227b985c63bcadc6c6ce3/research/collatz-first-hit-coefficient-race-polynomial-tail-and-phase.md). Let C_m count binary parity words of length m with no 111 and with nonnegative coefficient budget at every prefix. Keep α=log_3 2 and the constants ρ, λ, K and log coefficients b_m from that source. Put d_m=b_m/ρ^m and
```
U(z)=exp(Σ_{m≥1}d_m z^m),   W(z)=(1+ρ^(-1)z+ρ^(-2)z²)U(z)=Σ_{j≥0}w_j z^j,
f(x)=exp(−λ(1−{x})),        Φ(x)=K Σ_{j≥0}w_j f(x−jα).
```
Then the first-hit phase admits the uniform, quantitative coefficient read
```
m^(3/2) C_m/ρ^m = Φ(mα)+O(m^(-1/2)).
```
Every Fourier mode of Φ is nonzero, and its exact coefficient at any integer k is
```
Φhat(k)=K(1−exp(−λ)) W(exp(−2πikα))/(λ−2πik).
```
In particular |Φhat(k)| is comparable to 1/(1+|k|), so the periodic Sobolev threshold is exactly s<1/2. The jump at jα modulo one is −K(1−exp(−λ))w_j; there are no other jumps. One therefore cannot replace the same moving integer ceiling by a single averaged prefactor or any finite periodic read. These are coefficient-race natural-density counts, not a pointwise Collatz descent claim.

## Quantitative one-large-part estimate

The bounded span-one tilted step distribution in the cited proof has the local Gaussian estimate with absolute error O(k^(-1)) uniformly in the target. One proof is Fourier inversion: outside a fixed small neighborhood of the origin the characteristic function has modulus bounded away from one; inside, expanding the centered logarithm to quadratic order and integrating the cubic remainder gives O(k^(-1)). In the positive-part formula for b_m, write q=ceil(αm)+j, j≥0. The tilted geometric factor exp(−λj) bounds all errors. The Gaussian center offset is O(j+1), and k=m−q differs from (1−α)m by O(j+1). Summing the Gaussian and local-limit errors against the geometric weight yields
```
d_m = K m^(-3/2) f(mα) + O(m^(-2)).
```

Write U(z)=Σ u_j z^j. Nonnegativity and the largest-index argument give u_j=O((1+j)^(-3/2)): among h positive indices summing to j, one is at least j/h, and the sum of the others is bounded by (Σd_m)^(h−1). Summing with 1/h! absorbs the polynomial factor in h.

In the exponential coefficient, the contributions with a part larger than m/2 are **exactly** Σ_{0≤j<m/2} u_j d_(m−j): that part is unique. In all other h-part terms, two parts are at least m/(2h). Fix their positions, sum all the remaining coefficients, choose at most m possibilities for one big part and recover the other from the total. Their product is O(h³m^(-3)), so the remainder is O(m^(-2)) after summing h(h−1)(Σd_m)^(h−2)/h! with the polynomial factor.

Now replace (m−j)^(-3/2) by m^(-3/2) in the first sum. Its error is O(m^(-5/2) Σ_(j<m/2) j u_j)=O(m^(-2)), and extending the retained sum to all j costs O(m^(-3/2) Σ_(j≥m/2)u_j)=O(m^(-2)). The phase of each term is evaluated at its actual m−j, with no continuity approximation at an integer ceiling. Multiplying by the finite suffix factor gives the same error for C.

## Fourier and jump claims

Since the w_j are absolutely summable, Fourier integration can be done term by term, giving the displayed identity from the coefficient of the elementary exponential f. The prefactor of U in W has both roots of modulus ρ>1, and |U(z)| is bounded above and below by exp(±Σd_m) on the unit circle. Thus no mode cancels and the 1/|k| edge is sharp. The jumps follow from uniform summation and irrationality of α: at each orbit point only one summand has a jump. Every other point is continuous by uniform convergence of the finite continuous-at-that-point partial sums. This retains the exact discrete exit address even after taking the asymptotic law.
