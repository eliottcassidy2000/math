# Weighted-height Matveev fence for consecutive near-maximal Collatz runs

**Proved** for actual positive integer shortcut dynamics, using the original Matveev lower bound. This excludes a near-maximal renewal highway, not arbitrary Collatz trajectories.

## 1. Exact two-run inequality

Use shortcut T(x)=(3x+1)/2 for odd x, x/2 for even x. Write two consecutive odd-run starts as

    x=2^L u−1, y=2^M v−1,  u,v positive odd,
    3^L u + (2^h−1)=2^(M+h)v,  L,M,h≥1.

Here L,M are the exact maximal consecutive odd lengths and h the intervening halving length. The exit from the first odd run is 3^L u−1; y is the next odd start. The formula is exact, not an estimate of a symbolic model.

Let A=max(1,ln u,ln v), T=M+h and

    B=max(1,L ln3/A,T ln2/A).

Matveev's original [2000 paper](https://www.mathnet.ru/links/11696330cc866d273c92c771a63da235/im314_eng.pdf), pp.1218–1219, equation (1.3) and Corollary 2.3, permits this **weighted** B, with the third algebraic number u/v carrying exponent one. Specifically, for a nonzero logarithmic linear form in n=3 positive rationals, D=1, kappa=1, use A1=ln3, A2=ln2, A3=A, and C1(n)≤2^(6n+20). Corollary 2.3 allows dependent logarithms and the paper explicitly permits alpha_j=1. Thus for the nonzero real form

    lambda=L ln3−T ln2+ln(u/v)

we have ln|lambda| > −K A ln(eB), K=2^38 (since ln2 ln3<1). The distinction from the familiar unweighted exponent maximum is essential.

By the exact identity, d=(2^h−1)/(2^T v) satisfies 0<d<2^(-M)/v≤1/2. Hence |lambda|=−ln(1−d)≤2d<2^(1−M)/v. Also 2^h<3^L u because M≥1, v≥1, so 2^T v<2·3^L u and T ln2<L ln3+ln u+ln2. In particular B≤2+(L ln3+ln2)/A. Combining yields the explicit effective bound

    M ln2 + ln v < ln2 + K A ln(e[2+(L ln3+ln2)/A]).     (★)

The constant is deliberately conservative. For any sequence L→∞ with A=o(L), the RHS is o(L) because z ln(1/z)→0. This is stronger than replacing B by max(L,T), which only yields O(A ln L).

## 2. Consequences

(i) **Exponential cofactor fence for a single transition.** Fix δ>0 with h≤(log₂3−δ)L. Then the identity gives M ln2 ≥ δ L ln2−A. Choose a positive ε=ε(δ) small enough that K ε ln(e[3+2/ε])+ε<δ ln2/2. If A≤εL and L is large, monotonicity of a ln(e[2+c/a]) for a>0 and (★) contradict this lower bound. Consequently max(u,v)≥exp(c_δ L) for some effective positive c_δ, not merely exp(c L/ln L).

(ii) **Forced substantial descent between consecutive near-maximal runs.** If ln u=o(L) and ln v=o(M) along transitions with L→∞, then M≤(L ln3+ln u+ln2)/ln2=O(L). Therefore A=o(L), and (★) yields

    ln(y+1)=M ln2+ln v=o(L)=o(ln(x+1)),
    h/L→log₂3.

No bounded cooling hypothesis is necessary. In particular a hypothetical infinite nonperiodic positive orbit cannot have all sufficiently late odd runs asymptotically maximal, meaning ln u_j=o(L_j). If L_j stays bounded along an infinite subsequence, this assumption bounds u_j there and forces a repeated integer, impossible in a nonperiodic orbit. Otherwise L_j→∞, and consecutive such runs eventually strictly decrease, also impossible.

More quantitatively there exists an effective absolute ε>0 such that no nonperiodic orbit can ultimately have ln u_j≤ε L_j for every odd-run start. Indeed for a high transition, M≤2L if ε is sufficiently small, so A≤max(1,2εL). Choose ε so small that the RHS of (★) is <(L ln2)/2 for all sufficiently large L. Then y+1<sqrt(x+1), contradicting indefinite high starts. Low L with bounded u belongs to a finite set. This is a density-of-run restriction, not an assertion that every orbit has small cofactors.

## 3. Rising motif extension with a marked bridge

Fix two shortcut bit motifs W,V of lengths p,q, odd counts r,s, with 3^r>2^p and 3^s>2^q. Their affine fixed points ξ,η are negative rationals of odd denominators d=3^r−2^p and e=3^s−2^q (not necessarily reduced). A maximal W-repeat k has x=ξ+2^(pk)u/d, exit ξ+3^(rk)u/d, where u positive integer and v₂(u)<p. The analogous next V-repeat ℓ gives y=η+2^(qℓ)v/e with v₂(v)<q. A real transition of h shortcut steps, a odds, carry C, obeys

    e 3^(rk+a)u − d 2^(qℓ+h)v = 2^h de η − e 3^a d ξ − de C.

The exact carry is C=Σ_j 3^(a−j)2^(t_j), with positions 0≤t_1<...<t_a<h. Since t_j≤h−a+j−1, C≤2^(h−a)(3^a−2^a). Divide the error by 3^(rk+a): its magnitude is at most a fixed W,V constant times (2^(h−a)+1)/3^(rk), because 2^h/3^a≤2^(h−a). It is nonzero whenever qℓ+h≥p: the first term has dyadic valuation v₂(u)<p, the second at least p.

Suppose h−a≤(r log₂3−δ)k and h=O(k). If A=max(1,ln(eu),ln(dv))=o(k), the exact height comparison gives qℓ+h=O(k) and qℓ≥δk+(log₂3−1)a−o(k), so the residual is nonzero and the ratio logarithm is exponentially small in k. Apply the same weighted Matveev bound with (3,2,eu/(dv)), coefficients (rk+a,−qℓ−h,1). It requires A ln(e[1+O(k)/A])≫_{W,V}δk and therefore A=Ω(k); contradiction. With constants fixed, either endpoint cofactor is ≥exp(c k) for sufficiently high k. This handles all fixed rising motifs, including all-odd and 110 (ξ=−5), with arbitrary actual linear-duration bridges. For superlinear bridge duration the weighted bound retains the actual exponent scale k+h+ℓ; one may not replace it by k.

## 4. Archive bridges and boundaries

* [Successor-forest exclusion](https://github.com/eliottcassidy2000/math/commit/0f51b58731aa26081deeea5b19a00efa0999f418) cancels repeated coarse factors via exact divisibility and exponential size; this is complementary, requiring only one real two-run transition rather than a repeating word.
* [110 dyadic renewal](https://github.com/eliottcassidy2000/math/commit/5e6d7e41162c06807da884fb2a2c4b6fac0b564a) preserves named actual affine heights on certified cylinders; here the marked factor u/v must remain in the logarithmic form. Probability coverage cannot substitute for this pointwise inequality.
* [S242 cofactor boundary](https://github.com/eliottcassidy2000/abstract-structures/commit/3a92fbb77cccf1104fdd75b13aee5378d1eda5c8) separates cofactor from raw observable in an unrelated tournament setting; this is a structural analogy, not a shared theorem. [Named algebraic registers](https://github.com/eliottcassidy2000/abstract-structures/commit/72697d3f8f37d3ae1b8ce25af59508b2f996bf94) similarly keeps marked multiplicative data.

All the inequalities above are effective but the universal numerical constants are enormous. This does not exclude large-cofactor runs, arbitrary long variable motifs, nor generic Collatz orbit profiles. The next test is to force entry into one of these strongly contractive adjacent-run families without conditioning on the actual cofactors.

## 5. Reduced rational height and an integrated all-orbit rarity law

The preceding bound improves further without any small individual cofactor hypothesis. Put g=gcd(u,v) and A=max(1,ln(u/g),ln(v/g)), the actual height used by Matveev for u/v. The exact identity implies g divides 2^h−1. Also

    T ln2=L ln3+ln(u/v)−ln(1−d)≤L ln3 + A + ln2,

with d as in §1. Hence the same (★) holds with this smaller A, while the left side retains the FULL ln v. In particular put X=ln(x+1). L ln3≤βX, β=log₂3, and along any consecutive-run pair

    X_next ≤ β X,   X_next ≤ C A ln(e[2+X/A])

for an effective universal C (e.g. C=2^40 suffices after absorbing ln2 and the fixed factor β+1 inside the logarithm). The first bound follows simply because y+1≤3^L u and β≥1. The second follows from (★), A≥1, and β<2. These bounds are exact, with no asymptotic dependence on u,v. Thus low reduced-ratio height relative to X forces contraction even when each individual cofactor is large. Conversely if X_next≥θX for any fixed θ>0, then A≥c_θ X, by monotonicity and z ln(1/z)→0.

For a nonperiodic positive orbit set a_j=A_j/X_j and S(a)=max(0,ln[β/(C a ln(e(2+1/a)))]). At every step

    ln X_(j+1)−ln X_j ≤ ln β−S(a_j).

All integer states of a nonperiodic orbit are distinct, so X_j→∞. Summing and taking limsup gives the exact integrated rarity inequality

    limsup_(N→∞) (1/N) Σ_(j<N) S(a_j) ≤ ln β.

This controls a whole range of cofactor-ratio severities simultaneously; for any ε with S(ε)>0 the upper density of transitions a_j≤ε is at most ln β/S(ε). In particular any subfamily with a_j tending to zero has zero upper density among run transitions. This is log-log height accounting, not a bound on unweighted odd-step time density. It extends the adjacent-small-individual-cofactor frequency test but still provides no unrestricted lower bound on how often such low reduced heights occur.
