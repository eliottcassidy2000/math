# Elliptic RH from one-sided lower bounds at three discrete prime knots

Source: [OpenAI, The Riemann hypothesis for elliptic curves over Q and their symmetric powers, December 19, 2026](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/paper.pdf), §1.2 equations (1.2),(1.3) and §3.1.5 Lemma 3.20. The linked preprint asserts the RH for all symmetric powers and develops lattice-based arithmetic intersections; its Dedekind RH lemma invokes earlier ERH work. We extracted the actual paper text. We have not independently audited its global height and packet estimates. The reduction below is a separate proof of what one needs to check on the prime side.

Let E/Q be an elliptic curve and a_p=p+1−#E(F_p) for good primes, a_p=0,±1 at bad primes. Let a_{p,j}=π_p^j+barπ_p^j at good primes, a_p^j at bad ones. Fix 0<h<log 2 and put
    W_h(d)=sum_p sum_{j>=1} (log p) a_{p,j}/p^j * (h−|d−j log p|)_+,
    S_h(d)=sum_p (log p) a_p/p * (h−|d−log p|)_+.
The paper's full weighted trace bound is |W_h(d)|=O(1).

**Theorem (one-sided criterion).** It is enough to prove S_h(d)≥−C at the following three families of discrete knots:
    d=log p,       if a_p<0;
    d=log p−h,     if a_p>0;
    d=log p+h,     if a_p>0.
The constant C can depend on E,h but not p. Checking them only for sufficiently large p also suffices. This implies that every zero of the completed Hasse–Weil L-function is on the critical line. In particular taking h=log(25/24), these are exactly X=p for negative traces, and X=24p/25 or 25p/24 for positive traces. The same reduction works for any entire symmetric-power L-function after unitary normalization (and separately for its entire quotient if a pole has first been removed).

## Proof

1. **Prime powers are a bounded correction.** By Hasse, |a_{p,j}|≤2p^{j/2} including a bound for bad primes. For j=2 the terms are at most 2h log(p)/p, with p between exp((d−h)/2) and exp((d+h)/2). Chebyshev's θ(x)=O(x) yields O_h(1). For j≥3, p^{-j/2}≤exp(−(d−h)/2) and p≤exp((d+h)/3), and the number of j is O_h(d+1). Another Chebyshev bound gives O_h((d+1)e^{-d/6}), bounded uniformly. Thus W_h−S_h=O_h(1). At fixed symmetric-power degree m use normalized bounded trace |b_m(p^j)|≤m+1 (or m+2 after removing a trivial factor).

2. **Exact knots.** Every term is a signed tent. Its slope increases only at the usual tent center if the sign is negative, and at the two ends if positive. Every local minimum of a continuous piecewise-linear function is at such a nonnegative slope-jump knot or on a constant segment with an endpoint of that kind. More formally, on any compact interval between consecutive slope-increase knots all slope jumps are nonpositive, so the function is concave and its minimum occurs at an end. The initial value S_h(0)=0. If there is a tail without slope-increase knots, nonnegative sparse tent gaps or the occurrence of later primes ensure the same lower bound (indeed for each nonzero term its positive/negative sign itself provides a slope-increase knot). Coincident knots may be included redundantly. This converts the three discrete lower bounds to W_h(d)≥−C' everywhere.

3. **A lower bound alone rules out off-line zeros.** For Re z>1/2 the exact bilateral tent transform, which equals the integral on d≥0 since h<log2, is
    integral_0^infty W_h(d)e^{−zd} dd = K_h(z) [−L'/L(E,1+z)],
    K_h(z)= (2 sinh(hz/2)/z)^2.
The multiplier is nonzero for Re z>0 and strictly positive at positive real z. Add a sufficiently large constant C' to W_h to get nonnegative f(d). Its Laplace transform F(z)=K_h(z)(−L'/L(E,1+z))+C'/z is meromorphic in Re z>0. At any real pole z=a>0 it has strictly negative residue: L(E,s) is entire, and a zero of order r gives residue −r, multiplied by K_h(a)>0. Gamma factors in this half-plane introduce no real poles or zeros in L itself. There are no other singularities of F in Re z>0.

Suppose the Laplace integral of f has abscissa of convergence A>0. By positivity it must be singular at the real abscissa: if analytic there, choose a real x0>A sufficiently close so the Taylor series of F(x0−t) converges for some t>x0−A. Its coefficients are nonnegative moments ∫ d^n f(d)e^{−x0 d}dd/n!. Monotone convergence implies ∫ f(d)e^{−(x0−t)d}dd finite, a contradiction. Hence F has a pole at A, but its residue is negative, giving F(x)→−∞ as x↓A despite its nonnegative integral for x>A. Contradiction. Therefore A≤0, F is holomorphic in Re z>0, and the nonvanishing K_h rules out any zero of L(E,1+z) in that half-plane. The functional equation gives the other side. This explains why *lower* rather than upper bound has the decisive sign. A real zero to the right would create a negative exponentially growing contribution.

The argument uses the ordinary established analytic continuation/functional equation for E. It does not give the missing prime-side bound or verify the paper's claimed proof. In the paper the two-sided bound is obtained by a global height inequality and local intersection saving with two sign choices. Here the sign of the log-derivative residue removes the need for the opposite inequality once a uniform lower bound has actually been proved. Conversely under RH the usual tent-smoothed explicit formula gives the bounded two-sided window (the critical-line zero terms are absolutely summable after multiplication by K_h via standard zero counting), so the one-sided discrete test is an equivalent diagnostic for E with those standard analytic properties.

## Connections to the corpus
- The old [Riesel harmonic wheel](https://github.com/eliottcassidy2000/math/blob/a196f904e82af2ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md) has exact phase-sensitive cancellation: here the signed kink rather than all real positions is the appropriate finite register.
- The [eight-prime zero-delay Gilbreath certificate](https://github.com/eliottcassidy2000/math/blob/8f1104324e219c1c00a11b5f28012a0d5bfa43cf/research/erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md) similarly separates positions with a genuine possible violation from redundant reads; it is a finite analogue, not an RH transfer.
- [Global mixed-minor content](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f77da954373a5af94bbba8bd39433266f80bbc08/research/shannon-global-mixed-minor-content-exterior-product-budget.md) gives an exact finite version of comparing local Smith budgets to an archimedean norm. The source's §1.2 instead needs an unbounded height theory for synthetic Frobenius intersections, which we have not reconstructed. 
- The user’s previous 24/25 outgoing-prime knot idea is literal here: a fixed log-window h=log(25/24) corresponds to 24/25 dilation at the left knot, with two other sign-specific families. 
