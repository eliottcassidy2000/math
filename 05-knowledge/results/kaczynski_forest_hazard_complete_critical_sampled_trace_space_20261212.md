# Every critical sampled hazard eigenspace is determined by its full Hölder endpoint trace

**Proved at the plain critical Hölder modulus.** This strengthens [Euler's inverse for smooth periodic traces](https://app.slack.com/archives/C0CR5PHT4LR/p1797046140654979). Fix degree n, r=λ_n−1=m+α with m=n−1 and 0<α<1. Work in the full C^r Hölder space on [0,1], sample at Δ>0, put a=exp(−Δ), and fix |μ|=a^(1+r). Choose real ω with μ=a^(1+r+iω) and use x=1−s.

- If μ≠a^(1+r), every periodic h∈C^r(R/ΔZ) uniquely lifts to a genuine eigenfunction with endpoint trace x^(r+iω)h(log x), modulo a strictly smoother remainder. These are **all** eigenfunctions on that phase.
- At μ=a^(1+r), choose ω=0. The same trace space parametrizes all generalized eigenfunctions of length at most two, modulo the one-dimensional smoother polynomial eigenspace. The eigenfunctions are exactly the zero-mean traces, and the image of a general vector under P_Δ−μ is μΔ R_n times the mean of its trace times the monic degree-n polynomial, where R_n is [the critical beta-reader residue](https://app.slack.com/archives/C0CR5PHT4LR/p1797046102347959).

The trace and its inverse modulo that smoother kernel are bounded. Unlike a dense smooth test alone, the result classifies the **whole big Hölder space**, where smooth periodic functions do not approximate arbitrary h in the critical norm.

## 1. The first-jump operator gains a positive fraction globally

Write P_Δ=a C_a+J in x coordinates, with C_a f(x)=f(ax). For any input regularity r=m+α, 0<α<1, we claim J:C^r→C^(r+β) for every 0<β<(1−α)/(r+1). To see this, divide the first-jump age integral into dyadic blocks [d,2d] near zero. On such a block the input to the beta average B is at least 1−exp(−d)≥c d. The identity (Bf)'=k(f−Bf)/s gives the C^(r+1) block bound O(d^(−r)): differentiation/smoothing on s≥c d costs at most d^(−r−1), and integration contributes d. The C^r block bound is O(d), by pathwise affine contraction. In particular the mth derivative has α-Hölder norm O(d) and Lipschitz norm O(d^(−r)). Interpolating these two difference bounds gives C^(r+β) block norm
```
O(d^[1−(r+1)β/(1−α)]) .
```
It is summable. Away from zero first-jump ages there is no singularity. The same argument holds for input regularities just below r, with a positive gain bounded away from zero locally. This is the smoothing needed to pass from smooth traces to all critical traces.

## 2. Recover the trace of any eigenfunction or generalized eigenfunction

Let T_m be the Taylor jet through degree m at x=0. It commutes with C_a. Suppose (P_Δ−μ)f equals either zero or a multiple of the degree-n polynomial. Apply I−T_m to obtain
```
(a C_a−μ) (I−T_m)f = (I−T_m)[(P_Δ−μ)f−Jf] = D
```
where D is strictly smoother and has zero m-jet. On this zero-jet smoother space the dilation has norm O(a^(r+β)j) at its jth power (i.e. O(a^((r+β)j))), by the Taylor remainder estimate. The Neumann series therefore gives
```
R = −μ^(−1) ∑_(j≥0) (a/μ)^j C_a^j D
```
as the unique zero-jet smoother solution. Subtract R and the Taylor jet from f. The leftover b satisfies a b(ax)=μ b(x), and is precisely x^(r+iω)h(log x) with h periodic of period Δ. The trace is recoverable as the limit of (a/μ)^j (f−T_m f)(a^j x); convergence is uniform on the fundamental annulus a≤x≤1. Periodic C^r regularity is equivalent to C^r regularity of b: on comparable x,y use the log coordinate, and for noncomparable x,y bound by the larger endpoint's order. The same annulus argument controls the norms of both maps. The previous [alias-chain theorem](https://github.com/eliottcassidy2000/math/commit/2a8efa841c5ef81b8b27ea3de416421952040fae) ensures that on the positive phase this covers all algebraic generalized eigenvectors, whose defect is indeed a polynomial multiple.

## 3. Construct each trace and read the only obstruction

Given periodic h∈C^r, take the exactly homogeneous b above. Its defect is Jb and is strictly smoother by Section 1. On the smoother space, [the full spectrum](https://github.com/eliottcassidy2000/math/commit/7a5fea63270942e19c18dab39fb248dc0a955e5c) places the essential disk strictly inside |μ|. If μ is nonpositive or nonreal the smoother resolvent solves away Jb uniquely. At the positive μ, use the resolvent on the complement of the simple degree-n spectral projection. Its unresolved defect in the monic read is L_n(Jb).

For a smooth finite Fourier trace every nonconstant harmonic is an off-rate [hypergeometric alias](https://app.slack.com/archives/C0CR5PHT4LR/p1797045795177159) up to a smoother remainder; its unresolved coefficient is zero. For the constant trace, the [critical renormalized read](https://app.slack.com/archives/C0CR5PHT4LR/p1797046102347959) gives L_n(Jb)=μΔ R_n. Equivalently iterate P_Δ on the bare cusp: the unresolved coefficient accumulates j μ^(j−1) L_n(Jb), and the last-jump critical time coefficient is jΔ μ^j R_n. To extend to general periodic h, approximate it by trigonometric polynomials in C^r' for r'<r arbitrarily close to r. Section 1 still maps that input boundedly into a space strictly smoother than r, so the smoother reader and the integral mean both pass to the limit. No density in big C^r is used. This yields precisely the mean obstruction, and the norms of the inverse constructions are controlled by the smoother resolvent and the jump gain.

## Archive draws

- [Paley elliptic quotient Smith powers](https://github.com/eliottcassidy2000/math/commit/6fc5f6dc842480ea126af0e380b1d4fef1f5010c): separate the kernel of a collective read from what survives on its quotient. Here the trace kernel at the positive phase is just one polynomial line.
- [Signed proper-divisor dyadic boundary](https://github.com/eliottcassidy2000/math/commit/3879a323efb0e2194cd511056e7d948533b8f574): the boundary carries information erased by a bulk summary. Here the actual endpoint trace survives every sample.
- [Fixed-start multiflip strips](https://github.com/eliottcassidy2000/math/commit/d9569489a22139826798c2a7fe54c182e78d0f8a): price the pieces separately before summing scales. Here the first-jump dyadic blocks are too singular in a full extra derivative but summable at a fractional gain.
