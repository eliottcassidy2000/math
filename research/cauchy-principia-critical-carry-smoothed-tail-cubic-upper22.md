# Smoothed tail: a cubic upper constant below 22 for the critical integer carry

**Exact asymptotic upper bound:** limsup L_min(r)/r³ ≤ 22 in the unrestricted signed carry model. In fact the bound from the proof is the unique root C>2 of
```
(1/(C−2)) ∫_0^τ cosh(2 sqrt(u/C)) du = 1,
τ=ln(17)/ln(81/64),
```
numerically C≈21.6003926868. This extends [Euler's upper constant 180](https://github.com/eliottcassidy2000/math/blob/8af1d4a877ac51503534496bc74d15e06121d1c4/research/principia-critical-integer-carry-cubic-upper-180.md) and [Hadamard's integral quotient rounding](https://github.com/eliottcassidy2000/math/blob/ef477d3ba48560360df5f8c013ae5534f7f44c13/research/principia-critical-carry-integer-cubic-upper.md). The main gain is to constrain the actual carry **edge** 81y_j−64y_(j+1), not to bound it by 145 times the carry amplitude. A short averaging window makes that edge cost approach 17 times amplitude.

## Keep the ramp and change only the tail

Use b=17^r, a=64/81, λ=ln(81/64), D=17b+65 and the integral ramp ending in y_s=0 from [Kaczynski's real-tail proof](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md). Its nonnegative carries are at most b, and limsup s/r≤τ<12.1. Use a tail input vector z supported on I={s+1,…,s+1+M}, M=ceil(Cr³), extended by zero elsewhere. Define the actual tail carries
```
y_j = (1/K) sum_(i=0)^(K−1) z_(j−i)
```
for a fixed positive integer K. They occupy [s+1,s+M+K], with a final zero afterwards. Choose |z_j|≤ηb, η<1. Then |y_j|≤ηb and |y_(j+1)−y_j|≤2ηb/K everywhere (including the joins). Consequently
```
|81y_j−64y_(j+1)| ≤ (17+128/K)ηb.
```
For C=22 we can take η=.99,K=1024; the factor is exactly 16.95375, leaving a fixed fraction of b for rounding. For any fixed C strictly above the root in the heading, choose η between the support ratio below and 1, then choose K large enough that (17+128/K)η<17. These choices are fixed in r.

## The smoothed support test has the same asymptotic polynomial norm

For deg p<r, put S=||p||_∞ on J=[s+1,s+1+M]. The adjoint of averaging is q(x)=K^(-1) Σ_(i=0)^(K−1) p(x+i). On J enlarged by K to the right, Chebyshev extrapolation bounds the supremum by S cosh(2r√(K/M))=(1+O_K(1/r))S. The classical polynomial Markov inequality on that enlarged interval bounds |p'| by 2(r−1)²/(M+K) times this supremum. Thus ||q−p||_(∞,J)=O_K(S/r), and S≤(1+o(1))||q||_(∞,J).

For q, the Legendre reproducing-kernel and total-variation estimate of Euler gives
```
||q||_(∞,J) ≤ (r²/M)(Σ_(j in I)|q(j)|+2r||q||_(∞,J))
              ≤ Σ_(j in I)|q(j)| / ((C−2)r).
```
Although averaging changes the moment coordinates, this estimates the correct adjoint q, not an unshifted surrogate.

The required functional F(p) is the exterior signed geometric moment measure minus the fixed integral ramp. At ramp site j, distance u=s+1−j from J gives |p(j)|≤S cosh(2r√(u/M)). Sum this inequality at the actual sites rather than charging the worst site for every ramp term. Since s/r has limsup at most τ,
```
limsup_(r→∞) sup_(p≠0) |F(p)|/(br S)
 ≤ ∫_0^τ cosh(2√(u/C))du.
```
The geometric exterior contributes only O(bS): use the same square-root split and geometric summation as in Euler's note, uniformly for fixed C. All ramp weights are ≤b. The discrete normalized sum converges to the displayed integral bound by continuity, independently of the polynomial.

It follows that |F(p)|≤ηb Σ_(j in I)|q(j)| for all p, for sufficiently large r, provided η is strictly above the support ratio in the heading. At C=22 use τ<12.1 and the expansion
```
∫_0^12.1 cosh(2√(u/22))du
 =12.1 Σ_(k≥0) (2.2)^k/((2k)!(k+1)).
```
The sum through k=7 divided by 20 is below .981; the remaining terms are below 10^−9 by their consecutive-term ratios. In particular the ratio is strictly below .99. The ratio decreases continuously from infinity at C↓2 to zero at infinity, proving the all-C version by choosing any fixed C above the root.

The image of the box |z_j|≤ηb under the actual smoothed moment map is convex compact. Its support in direction p is ηb Σ|q(j)|; separation supplies the simultaneous required moments. The ramp is untouched, all tail edges meet the bound with linear-in-b slack, and the added K−1 sites are negligible.

## Integer lift

Apply Hadamard's simultaneous quotient rounding to the **actual tail polynomial**, after smoothing, not to the input vector z. The first r required Hasse coefficients of the total carry are integers at b=17^r and the preserved ramp is integral, so the first r coefficients of the tail are integral. Rounding preserves its support and jet and changes each carry by at most 2^(r−1). Each edge can grow by at most 145·2^(r−1)=o(b), including the joins. Hence eventually every edge satisfies D. The complete length is Cr³+O(r+K) and passing to C down to the root proves the asserted limsup. This does not constrain a single pinned 81/64 phase or establish either half of Collatz.

## Three new archival transfers

- [July k=9 Abel cancellation split](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-717-k9-base-tail-decomposition-isolates-cancellation.md) isolates the signed bunching term from monotone positive covering. Here write the carry edge as 17y_j−64Δy_j rather than lose its cancellation with the 145-bound. The archived global LRC base itself remains conditional.
- [Mondrian orthogonal seam projectors](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/research/littlewood-mondrian-seam-projectors-and-tree-response.md) keep the true marked linear map instead of an unmarked adjacency count. Here averaging introduces a new linear map and only its adjoint q enters the support test; using p directly would be a gap.
- [Quadratic ancestry-shell lift](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-2293-quadratic-root-energy-raises-the-ancestry-shell.md) uses positive Jackson smoothing to retain a named root address while moving bandwidth, but cannot force a new relation. Here positive finite averaging controls the edge norm while the exact integral jet is restored by quotient rounding. Neither transfers a universal dynamical conclusion.

Read-only [Principia frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) distinguishes a finite carry witness from the needed pinned phase. The leading constant's true optimum and pinned-phase selection remain open.

## Stronger bound: the external Legendre kernel gives 14.719034 rather than 21

Nemenyi, Riemann and Littlewood independently obtained the moving-average edge improvement; Nemenyi also sharpened the quadrature to remove the 2rS grid loss. There is a further gain by evaluating the Legendre reproducing kernel **directly on the exterior ramp**, instead of first bounding the interior supremum and then using an exterior Chebyshev factor on it. This gives
```
limsup L_min(r)/r³ ≤ C_* = τ/x_*,     Σ_(j≥1) x_*^j/(j!)² = 1.
C_* ≈ 14.71903311349.
```
The root is unique by positive coefficients. In particular C=15 gives strict room for the same smoothing and quotient rounding.

Here are the details. With q the adjoint polynomial above, the composite trapezoid error for |q| on the integer grid of J is O(r sup|q'|)=O(S). Indeed |q|' is piecewise q' or −q'; the sum of its derivative jumps at q's roots plus its variation over these pieces is bounded by O(r sup|q'|), by partitioning further at the zeros of q''. On each unit interval the trapezoid error is bounded by the variation of that first derivative, from the integral formula for the error. Endpoint weights differ from the grid sum by O(S) too. The Markov estimate above gives sup|q'|=O(S/r). Hence ∫_J|q| ≤ Σ_I |q|+O(S). The Legendre kernel bound gives ||q||_∞≤(r²/M)∫|q|, so S≤(1+o(1))||q||_∞ implies S=O(r^(−1)Σ_I|q|). In particular the quadrature error is relative o(1).

Write a ramp point as x=s+1−ur with 0≤u≤τ+o(1). The reproducing kernel for polynomials on J, and |P_k|≤1 on the normalized interval, give
```
|q(x)| ≤ (1/M) ∫_J|q| Σ_(k=0)^(r−1) (2k+1) P_k(1+2ur/M).
```
The positive Taylor formula is P_k(1+2t)=Σ_(j=0)^k binom(k,j)binom(k+j,j)t^j. For t=ur/M and k/r→v, this converges uniformly for bounded u≥0 and 0≤v≤1 to Σ_(j≥0)(v²u/C)^j/(j!)². To justify uniformity, for fixed j the rescaled products converge as polynomials in k/r, and every term is bounded by (2U/C)^j/(j!)² for u≤U, since k≤r and k+j≤2r when present. Dominated convergence gives the uniform limit including k<j. Thus (1/r²)Σ (2k+1)P_k(...) tends uniformly to ∫_0^1 2v Σ(v²u/C)^j/(j!)² dv.

The error p−q is O(S/r) on J, and Chebyshev extrapolation over the entire ramp multiplies it by only a bounded factor, so its entire ramp contribution costs O(bS). The remote geometric demand also costs O(bS) as above. Using the sharp direct ramp estimate and integrating over u, we obtain uniformly in nonzero p
```
|F(p)|/(b Σ_I|q|) ≤ (1/C) ∫_0^τ ∫_0^1 2v Σ_(j≥0)(v²u/C)^j/(j!)² dv du + o(1)
                   = Σ_(j≥1)(τ/C)^j/(j!)² + o(1).
```
All series are nonnegative and summable. The last expression has value about .977606 at C=15, and the same choice of η and K as in the previous construction suffices. For example τ<12.1 gives Σ_(j≥1)(12.1/15)^j/(j!)² < .986 by summing through j=7 and using the decreasing consecutive ratios for the rest, so η=.99, K=1024 works. More generally every C>C_* gives slack. The exact integral lift then works unaltered. This is a gain in the unrestricted cubic bound; the argument has not supplied a matching lower constant or pinned phase.
