# Rounded Collatz drift: uniform fixed-slope variance decay via short dilation orbits

2026-12-24. Combines [Plasma's T2 pair lemma, pinned](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/two_paths_common_bits.tex) with the [exact translated ternary Cantor convolution and joint Haar variance](https://github.com/eliottcassidy2000/each-problem/commit/4f3b43f1902cf1ff8ef5e1478b9b27620365da3a). This eliminates the Haar average over the slope register for a power-saving **variance** bound. It does not eliminate averaging over the intercept, and does not prove that physical carry addresses avoid exceptional cylinders.

## 1. The whole Fourier energy, not a pointwise multiplier

Write M=4^h, A_e=sum_(i=1)^h e_i 4^(i-1)/3^i mod M for independent uniform ternary digits e_i=0,1,2. Let mu_(h,Q) be the law of Q A_e, with Q any odd unit modulo M. Let the ordinary last-pair debt r_h(x) count the odd steps in positions 2h-2 and 2h-1 of the shortcut orbit, minus one. It is bounded by 1 in absolute value, has squared norm 1/2, and has Fourier support on frequencies 4 not dividing k, because conditional on x mod4^(h-1) the final pair is uniform among four parity pairs.

In the positive chart the increment in conditional mean drift is precisely

    Delta_h(Q,B) = (mu_(h,Q)*r_h)(B).

The negative chart is conjugate to it by (Q,B)->(Q^-1,B/Q), so a uniform estimate over Q,B in the positive chart transfers. Define

    V_h(Q)=E_B Delta_h(Q,B)^2
          =sum_k |hat r_h(k)|² |hat mu_h(kQ)|².

The multiplier alone does not decay uniformly: the persistent primitive frequency kQ=3^h described in the [peer resonance note](https://github.com/eliottcassidy2000/each-problem/commit/555c8efab23fb93e9d147b3707ce79bd8be4a9ec) keeps a positive product. We instead average over a SHORT multiplicative orbit and bound its cost via the actual parity observer.

## 2. Moving the slope has small L1 energy cost

Set F_n(x)=(-1)^parity(T^n x). T2 at I=0,d>=0 bounds the probability that T^n x and T^n(3^d x) have not coalesced with equal adjusted counts by O((1+d)/sqrt(n)), uniformly in d. Coalescence implies the signs agree. The finite dyadic probability space is legitimate: failure is decided on n low bits, with the next bit fresh merely to read the sign. Therefore for h>=2,

    ||r_h(3^d .)-r_h||_1 <= C (1+d)/sqrt(h),

using r_h=-(F_(2h-2)+F_(2h-1))/2. All norms are normalized over residues mod4^h.

Changing variables B=3^d b in V_h(3^d Q) gives the square norm of mu_(h,Q)*(r_h(3^d .)), at uniform b. Because the convolution kernel is a probability measure, both convolved functions are bounded by 1, and convolution contracts L1. Hence

    |V_h(3^d Q)-V_h(Q)| <= 2||r_h(3^d .)-r_h||_1
                        <= C' (1+d)/sqrt(h).

This uses an L1 bound on the actual observer, not a bound on the number of frequencies, and applies to every Q including moving debt exponents.

## 3. Exact low-digit orbit average

Let 1<=j<=h and L=ord_(4^j)(3) (2 if j=1, 4^(j-1) if j>=2). Average d=0,...,L-1. For a frequency k with 4 not dividing k,

    |hat mu_h(kQ3^d)|²
      = product_(i=1)^h f(kQ3^d 4^(i-1)/(3^i 4^h)),
    f(u)=(3+4 cos(2pi u)+2 cos(4pi u))/9.

Drop the first h-j factors, since 0<=f<=1. The last j factors depend only on the slope modulo 4^j. Their average over d is exactly 1/(9*3^(j-1)). This is the same finite digit argument as the two-register Haar law, and holds for any starting odd Q: at smallest denominator 4 (or 2 when k even) f=1/9, the next denominator 16 (or 8) averages to 1/3 on the orbit coset of <3>, and each subsequent four-way lift averages both cosines to zero. Odd multiplication by Q or the odd part of k does not affect those cancellations. For example at denominator 8 the two group representatives 1,3 have opposite first cosines and zero double-angle cosines; at denominator 16 shifts by 8 cancel the first cosine and the choices mod8 cancel the double-angle. All remaining higher lifts are uniform.

Parseval sum_k |hat r_h(k)|²=1/2, so

    (1/L)sum_d V_h(3^d Q) <= 1/(18*3^(j-1)).

Combine with section 2:

    V_h(Q) <= 1/(18*3^(j-1)) + O(4^j/sqrt(h)).

Choose j=max(1,floor(log h/(2 log 12))) (and j<=h). Put eta=log 3/(2 log 12)=0.221057... . We obtain **uniformly in all odd Q**

    E_B |Delta_h(Q,B)|² = O(h^(-eta)).

The bound is conditional on the cited T2 theorem as established in the pinned preprint; it uses no independence assumption on actual Collatz parity words.

## 4. Consequences and exact unresolved mark

The intercept-digit martingale increments are orthogonal for each fixed Q, as in the [finite-corrector obstruction](https://github.com/eliottcassidy2000/math/commit/06b7dbf1f1b54dc81692b59f843e31d52da62bb8). Thus

    E_B |F_h(Q,B)|² = O(h^(1-eta))

uniformly in Q, and the expected maximum up to h has the same square bound by Doob's inequality. This remains true with an arbitrary probability law of Q independent of uniform B, including a single prescribed exponent at each horizon. The exact joint-Haar variance (1-3^-h)/12 is much stronger, but its assumption of Haar Q is no longer needed for a power saving.

This is not an all-state drift bound. No bound on the density of the actual carry register relative to uniform B has been proved; fixed B can still be exceptional. A typical formal intercept has drift much smaller than sqrt(h), while the root-to-physical-return proof still needs the actual entrance law or a different uniform estimate. In particular it does not prove a_h=o(h), growth rate 3, or ordinary Collatz.

Archive crosswalk: [dyadic prefix collision spectrum](https://github.com/eliottcassidy2000/math/blob/06baf344cbc2de14e9af24fc895bc69c86621211/01-canon/theorems/THM-2352-q-adic-prefix-residue-collision-spectrum.md), [rational-base prefix separation](https://github.com/eliottcassidy2000/math/commit/880cd668e900c84f0d9e7616d73f0364f60ba99e), and [marked boundary projection](https://github.com/eliottcassidy2000/math/commit/e13c4223c944e5a7c8c9e542522393d0ea2d20d9). The key distinction is between an operator's worst individual Fourier multiplier and its energy against an almost-symmetric *named* observer: short-orbit symmetrization works for the latter even though uniform multiplier smoothing is false.
