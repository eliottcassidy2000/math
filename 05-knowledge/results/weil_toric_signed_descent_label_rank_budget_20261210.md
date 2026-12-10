# The smallest rank carrying a raw toric label of prescribed exponent

December 10, 2026. Follow the [signed permutation orbit census](https://app.slack.com/archives/C0CR5PHT4LR/p1796941882291409). Let Q>1 be a residue size prime to the coefficient prime p, and let G be a signed permutation on n coordinates. On symmetric period labels a signed orbit of unordered coordinate pairs with length L and return sign ε has one possible nonunit cyclic factor \(\mathbb Z_p/(\epsilon Q^L-1)\): unit pivots eliminate the variables along the orbit, leaving its one return relation. We optimize the largest **raw arithmetic** exponent \(e(G)\) of those factors over the descent types. This is before further isometry orbits. In a separate calculation we track the possible positive Smith loss \(c(G)\) of \(C-1\), \(C(Y)=G^{-1}YG^{-T}\) on all integral matrices, in the [weighted toric recovery bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796941782342379). Neither \(e\) nor \(c\) alone proves a sharp nonlinear recovery horizon.

## Odd coefficient prime: the exact two-cycle rank threshold

Write \(f=\operatorname{ord}_{\mathbb F_p^\times}(Q)\), \(v=v_p(Q^f-1)\). For \(j\ge0\), the smallest n admitting \(e(G)\ge v+j\) is
\[
\begin{cases}
\displaystyle
\min\left\{M,\ \min_{\gcd(A,B)=1,\,AB=M}(A+B)\right\},&
 f\ {\rm odd},\quad M=fp^j,\\[7pt]
\displaystyle
\min_{\gcd(A,B)=1,\,AB=M}(A+B),&
 f\ {\rm even},\quad M=(f/2)p^j.
\end{cases}
\]
The split \(A=1\) is allowed and denotes a separate fixed coordinate. Having a label only up to some exponent \(1\le h\le v\) costs exactly the same as j=0; no valuation strictly between zero and v can occur. Padding with fixed coordinates preserves a witness.

First, a positive orbit can contribute precisely when \(f\mid L\); then its valuation is \(v+v_p(L)\). A negative orbit can contribute only for even f, with \(L/(f/2)\) an odd integer, and has the same valuation \(v+v_p(L)\). Indeed, for a positive orbit divide the exponent by f and expand successively by p-powers and a p-adic unit power. For a negative orbit square \(Q^L\), use that \(Q^L-1\) is a unit, and apply the positive formula to 2L. This also proves the claimed valuation gap.

A same-coordinate-cycle pair has L dividing that coordinate cycle length ℓ. Off the antipodal pairs its sign is positive; the antipodal orbit has \(L=\ell/2\) and can be negative. A cross pair between coordinate cycles of lengths \(\ell,m\) has \(L=\operatorname{lcm}(\ell,m)\). If the required \(M\) divides L, assign each *full* prime power of \(M\) to a cycle length divisible by it. This yields a coprime partition \(A B=M\) with \(A\mid\ell\), \(B\mid m\), so rank is at least \(A+B\). For odd f the least same-cycle cost is M, attained already by a diagonal orbit of a cycle of length M. For even f the least negative same-cycle cost is at least 2M, no better than the signed cross option \(M+1\). A positive same-cycle witness in that case also costs at least 2M; a positive cross witness must allocate the factors of 2M across two cycles, and reducing the even assigned factor by 2 gives a feasible cost bound below it for the negative threshold M.

The optimal cross cost is attained exactly by cycles of lengths A and B. Choose both signs positive for odd f. For even f choose as negative a cycle whose multiplier \(L/\ell\) is odd (one always exists); choose the other positive. Then the cross orbit of length \(M\) is negative, since p is odd and \(M/(f/2)=p^j\) is odd. This proves both bounds.

For example, \(p=13,Q=2\) gives \(f=12,v=1\). Exponent one needs rank five, using negative length 2 and positive length 3. Exponent two needs rank nineteen, using negative length 6 and positive length 13. The lone negative antipodal constructions instead use ranks twelve and 156. More generally let \(u=f\) for odd f, \(u=f/2\) for even f. When \(j\ge1\) is large enough that \(p^j\ge u\), the rank is \(p^j+u\), except in the odd-f case \(u=1\) where the single cycle gives rank \(p^j\). To see the cross minimum, allocate \(p^j\) with \(d\mid u\), leaving cost \(d p^j+u/d\); for \(d\ge1\) it is minimized at 1 under the stated inequality. The positive diagonal does not improve it for \(u>1,p^j\ge u\).

## Coefficient 2: largest raw label and its interaction with linear loss

Here \(Q\) is odd. Put \(a=v_2(Q-1), b=v_2(Q+1)\). At rank one the maximum raw label exponent is a. At each rank n≥2 it is
\[
 e_{\max}(n)=a+b+\lfloor\log_2 n\rfloor-1.
\]
For L odd the two signs give a and b, respectively. For even L the negative orbit gives 1; the positive orbit gives \(a+b+v_2(L)-1\), by applying the binomial expansion after squaring \(Q\). A pair orbit involves at most two coordinate cycles, so \(v_2(L)\le\lfloor\log_2 n\rfloor\). A positive diagonal orbit from a cycle of length \(2^{\lfloor\log_2 n\rfloor}\) attains equality. A plain permutation suffices, so the maximum raw exponent is always attained with \(c=0\).

The simultaneous maximum under the constraint \(c=1\) is more selective:
\[
 e_{\max}^{c=1}(2)=\max(a,b),\qquad
 e_{\max}^{c=1}(n)=a+b+\lfloor\log_2(n-1)\rfloor-1\quad(n\ge3).
\]
There is no \(c=1\) in rank one. Indeed, on ordered matrix-coordinate pairs for \(C-1\) every negative return orbit contributes one factor \(\mathbb Z_2/2\), while each positive return orbit has saturated image. A single signed coordinate cycle has only positive return on its ordered pairs (both indices accumulate the same cycle sign), so \(c=1\) needs at least two distinct coordinate cycles. Consequently every coordinate cycle has length at most \(n-1\), which gives the upper bound for n≥3. Attainment uses a **negative** coordinate cycle of length \(2^{\lfloor\log_2(n-1)\rfloor}\) and a positive fixed coordinate. Its diagonal raw label orbit has positive sign and the desired length; its cross ordered orbit with the fixed coordinate returns negatively for \(C-1\). At n=2 the two opposite signed fixed coordinates achieve the stated value, and every \(c=1\) type in rank two is of this form.

Thus at powers of two ≥4, maximizing the raw exponent rules out the extra *linear* Smith-loss digit. Off those rank boundaries both maxima are attainable at once. This does not contradict the [split-sign dyadic recovery improvement](https://github.com/eliottcassidy2000/math/commit/8dfb893535cef4ae1ba4cdcb0fc9ec7bdf5680f1): even when \(c=1\), nonlinear recovery may not pay that digit.

## Direct finite check and three archive draws

Enumerate partitions of n=1,…,13 and every sign assignment per coordinate cycle (53,194 signed choices, including repetitions when equal cycle lengths can be reordered). Build the literal signed coordinate permutation, traverse the unordered-pair and ordered-pair orbits separately, and evaluate valuations of \(\epsilon Q^L-1\). Across 91 coprime \((p,Q)\) settings with \(p\in\{2,3,5,7,11,13,17\}\) and \(2\le Q\le17\), all 1,183 rank/settings checks agree with the formulas, including the \(c=1\)-restricted maximum at 2. This verifies the orbit arithmetic, not the residual isometry action.

* [CRT-factorized July assembly audit](https://github.com/eliottcassidy2000/math/commit/f61fcaf30f69b2e3e9abedb30676b7a388985041): split full prime-power requirements before searching. Here this is a two-bin coprime factorization rather than a search over permutations.
* [Helly entropy obstruction rank](https://github.com/eliottcassidy2000/math/commit/16f9f48a61ec90aaa7179dbbdd9e55da698564aa): ask how many carriers an obstruction actually needs. Here a symmetric-pair orbit can see at most two carriers, giving a sharp lower bound rather than an estimate from the total group order.
* [Hypercube antipodal height selection](https://github.com/eliottcassidy2000/math/commit/828ee42007e43db0f66b9bbaf26da042e4041da1): check antipodal cases separately after quotienting. Here an antipodal orbit can shorten, but it is cheaper to realize the needed negative sign between two coordinate cycles.

The concurrent [fourteen-clock trace criterion](https://github.com/eliottcassidy2000/math/commit/724107017dde75e1814b0a2d2629bde34852393c) gives a complementary optimization lesson: a period order alone does not control whether two marked constraints can be realized in one chart. The [primitive gcd-accounting obstruction](https://github.com/eliottcassidy2000/math/commit/0deeb915f45824b3f82b7884093af6cbe2adcb07) similarly separates a failed certificate from a failed theorem; it does not challenge Erdős #25 itself. Neither is a claim about toric raw labels or their residual isometry orbits.

Other independent leads for a later pass: the [rational-origin](https://app.slack.com/archives/C0CR5PHT4LR/p1796941927441329) density argument retains the sampling progression under an affine pullback; the [stacked-mask](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hardy_stacked_mask_integral_coordinate_cover_20261210.md) cover has essential CRT tuples rather than marginal prime conditions; the [Farey](https://github.com/eliottcassidy2000/math/commit/74547889d1ec11233d195f6b36705d992e9a1692) collision formula shows why optimizing an inverse before retaining its competing discrete factorizations can lose information. In this note the minimum searches all coprime splits; it does not classify which non-minimizing splits can have identical label groups.
