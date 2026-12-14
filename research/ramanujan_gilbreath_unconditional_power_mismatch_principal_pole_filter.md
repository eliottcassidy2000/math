# Anchored prime parity breaks unconditionally within every superlinear power

Let p_i be the odd primes in order and b_i=(p_(i+1)−p_i)/2 mod 2. **For every fixed A>1, each shift P≥1 has b_(i+P)≠b_i for some i=O_A(P^A).** This follows by splitting on whether the supremum of real parts of the nontrivial mod-four zeros is strictly below one or equals one. It uses neither RH nor the existence of a rightmost zero. In particular, [the unconditional height-five timing bound](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md) now excludes **all sufficiently late height-five wall arrivals**: choose A>1 and θ>7/12 with Aθ<1. The asymptotic cutoff is not effective here, and the remaining finite interval is not certified by this analysis. This is not a proof of Gilbreath or all-depth exclusion of height five.

## 1. Periodic prime ranks and the two alternatives

Let χ be the nonprincipal character modulo 4, S(n)=sum_(i≤n) χ(p_i), C(x)=sum_(p≤x) χ(p), and Θ the supremum of the real parts of the nontrivial zeros of its L-function. Thus 1/2≤Θ≤1. A half-gap bit period P gives the prime signs a period Q=2P throughout the corresponding prefix. Suppose, toward contradiction for arbitrarily large Q, that such a sign period persists through rank N=floor(Q^A). Let m=S(Q)/Q and R(r)=S(r)−mr, 0≤r≤Q. Then
     
    S(n)=mn+R(n mod Q) for n≤N,      and m=o(1)
    
by the prime number theorem in classes modulo 4. We use two different analytic observables.

**Case Θ<1.** The standard pointwise truncated explicit formula gives ψχ(x)≪x^Θ(log(2x))². To see this directly, evaluate at a half-integer (changing x without crossing an integer), truncate at a height T comparable to x² avoiding zero ordinates as in the standard formula, use Re ρ≤Θ and sum 1/|ρ|≪log² T by the unit ordinate count. The truncation error at a half-integer is at most polylogarithmic here. Removing prime powers and partial summation preserve the envelope x^Θ times a fixed log power for C(x). (At Θ=1/2 the signed square contribution is within that envelope.) Thus at prime ranks S(n)≪n^Θ log^K(2n) for a fixed K. Comparing S(n+D) and S(n) with D=Q floor(N/(4Q)) and n=D gives |m|≪N^(Θ−1)log^K N. Moreover |R(r)|≪Q^Θ log^K(2N) for r≤Q. Hence for any 1<a0<a1<a2<A, throughout Q^a0≤x≤Q^a2,

    |C(x)| ≪ (x N^(Θ−1) + Q^Θ) log^K(2N) ≪ x^(Θ−η)

for a fixed η>0. There is a power margin in the drift because a2<A and Θ<1, and in the fluctuation because a0>1. Passing to the log-weighted prime race by partial summation gives a power saving on Q^a1≤x≤Q^a2: the historical integral through Q^a0 is O(Q^(a0 Θ) log^K Q), and a1>a0 absorbs it. The prime-power terms may also be discarded near a targeted zero of real part >1/2. If Θ=1/2 use the existing [mod-four RH linear result](https://github.com/eliottcassidy2000/math/blob/17e3608a26faafc13c4d423cc9b1b8736ad96faa/research/gilbreath_mod4_rh_linear_dyadic_mismatch_20261214.md). If Θ>1/2 the resulting power saving for ψχ, with a smaller η, contradicts the Gaussian isolation in §2, using a χ zero close enough to Θ. This reproves and strengthens the [prior fixed-strip argument](https://github.com/eliottcassidy2000/math/blob/a2a6c5e84068ab9142e01077d9d904f4de4e68ee/research/ramanujan_gilbreath_prime_mismatch_from_any_fixed_zero_free_strip.md); here the pointwise explicit formula avoids the loss to exponent 4/3.

**Case Θ=1.** Use the *centered* prime race C(x)−mπ_odd(x), not C(x) itself. For Q^a0≤x≤Q^a2, periodicity gives this exactly as R at the corresponding rank, so its magnitude is ≤2Q, even without any spectral upper estimate. Partial summation changes this into

    |θχ(x)−mθ(x)| ≪ x^(1−η),    Q^a1≤x≤Q^a2,

for some η>0: above Q^a0 the centered counting function is O(Q), earlier it is O(x) trivially, so the earlier partial-summation contribution is O(Q^a0); the omitted prime 2 affects only a bounded term. Prime-power corrections O(x^(1/2)log²x) give the same power saving, with suitably reduced η, for F(x)=ψχ(x)−mψ(x). This centered von Mangoldt race has a principal pole contribution −mx. The crucial next step is to **annihilate that pole exactly** in the test, rather than estimating m times the principal prime race by an asymptotic.

For both cases, the pointwise formula used here is the usual truncated Dirichlet and zeta explicit formula, as in [Davenport §§17,19](https://ebooks.karbust.me/Mathematics/Harold%20Davenport%20-%20Multiplicative%20Number%20Theory%20%281980%29%20%5B978-1-4757-5927-3%5D.pdf#page=126). The proof works at all sufficiently large real x by evaluating the step sums at floor(x)+1/2.

## 2. Isolate one zero and, when necessary, remove the principal pole

Use E=Θ in Case Θ<1 (where F=ψχ) or E=1 in Case Θ=1 (where F=ψχ−mψ). Let y=(a1+a2)log Q/2, and choose r>0 so |w|≤r y implies that e^(y+w) is in the power-saving interval above. Choose small λ>0, with λ<1 and λ<r²/100. Pick a fixed χ zero ρ0=β0+iγ0 with β0>1/2 and 0≤E−β0<min(η/4,λ/16,r²/(100λ)). In the second case such zeros exist because Θ=1, regardless of ζ.

Let L(z) be a polynomial vanishing at ρ−ρ0 for every other χ zero with |Im ρ−γ0|<1. In the centered case also impose these zeros for ζ zeros in the same height band, other than ρ0 if it is common, and impose L(1−ρ0)=0 to remove the pole. All required roots are nonzero, so L(0)≠0. The degree and coefficients are fixed as Q grows. Let g_y be the mass-one Gaussian of variance λy and k_y=L(−d/dw)g_y. Test

    T_y = integral k_y(w) exp(−ρ0(y+w)) F(exp(y+w)) dw.

A zero at ρ enters with its explicit-formula coefficient times exp((ρ−ρ0)y)L(ρ−ρ0)exp(λy(ρ−ρ0)²/2). The principal pole vanishes identically in the centered case. Nearby competing zeros vanish. For a remaining zero, write d=Re(ρ−ρ0), Δ=Im(ρ−ρ0). Then |Δ|≥1 and

    d + (λ/2)(d²−Δ²) ≤ −(λ/4)Δ²,

since −1≤d≤E−β0<λ/16. The zero count makes the remaining sum exponentially small, even after the fixed polynomial. The targeted coefficient is
     
    −L(0)[mult_χ(ρ0)−m mult_ζ(ρ0)]/ρ0,

with m interpreted as zero in the uncentered case. It tends to a nonzero value because m=o(1); possible common zeros do not present a problem. Thus T_y cannot tend to zero. These computations can start with the distributional formula on y+w≥2: extend the zero terms to the full Gaussian for evaluation, and the missing far-left part is exponentially small by the unit-bin local L² estimate and Gaussian decay. Fixed explicit-formula remainders are negligible. This is the same Gaussian manipulation as in the fixed-strip proof, now with the extra principal root and bounded ζ coefficients.

But in |w|≤r y the pointwise saving for F proves exponential smallness after normalization by β0. Outside, the rough ψ envelope e^(E u) times polylogarithms is enough (trivial or Chebyshev at E=1). Its product with the Gaussian has exponent (E−β0)y+(E−β0)w−w²/(2λy), with a negative margin on that tail by the choices above; fixed derivatives and logarithms are harmless. Therefore T_y→0. Contradiction.

For bounded shifts, exact infinite periodicity would give mean zero by the PNT in classes and bounded C(x); the same isolated-zero test (or the linear RH proof for Θ=1/2) rules this out. There are only finitely many bounded shifts, so an enlarged constant covers them. The argument addresses the height-five obstruction because it needs some power strictly below 12/7, not the sharper linear estimate.
