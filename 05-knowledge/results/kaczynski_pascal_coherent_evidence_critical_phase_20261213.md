# A scalar phase transition for coherent Pascal evidence

Start with [Euler's first joint-probe theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/e9552a4699508bc67ea0d9c3ff153d95399c11d4), the [sharp local screening result](https://github.com/eliottcassidy2000/math/commit/f31089dc49498581517e09c50f9494dc08ee9de8), and the [full soft decoder](https://github.com/eliottcassidy2000/abstract-structures/commit/0eb10f6071021d210520ec935d15c68fb0c39579). On one particular cone of likelihoods, the full p-entry message closes to **one scalar plus one marked value**. In this cone the local threshold composes exactly across all depths, and the homogeneous ternary chart has a sharp soft-evidence threshold at excess likelihood √3. This is a theorem about coherent evidence in the prime-field model, not about typical noisy observations or integer Gilbreath.

## A whole fan collapses to one scalar

Fix a marked legal Pascal codeword. At each leaf i, let the unary likelihood be proportional to 1+λ_i·1_{x=a_i}, with λ_i≥0 and a_i its value in the same marked word. A missing observation has λ_i=0. Subtract the marked word at all ports; legality and the uniform prior on private coefficients are unchanged. Now all marked values are zero. If child messages at a fan are proportional to 1+λ_j·1_{x_j=0}, the output has exactly the same shape at the parent z, with new strength
```
λ_out = B/A;
A = Σ_(|S|≤t) p^(−|S|) ∏_(j∈S) λ_j,
B = p^(−t) Σ_(|S|≥t+1) ∏_(j∈S) λ_j.
```
Here t is the number of private coefficients at that fan. In particular, **λ_out>0 if and only if at least t+1 child strengths are positive**. The mark must be globally compatible for this formula, not chosen separately inside each subtree. The argument makes no assumption of independent posterior child values.

Expand the product of child factors before averaging the uniform private coefficients. Each subset of at most t evaluations vanishes with probability p^(−|S|), for every fixed parent z, by Vandermonde. If more than t distinct evaluations vanish, a degree-at-most-t polynomial is zero identically. This forces z=0 and the t private coefficients to be zero, of conditional probability p^(−t) when z=0. Thus the parent message is A+B·1_{z=0}. The denominator A is positive, and there is no sign cancellation. For arbitrary incompatible marks, this argument cannot replace the full p-entry likelihood: different high-multiplicity zero tests after re-centering could point to different parent symbols.

## Exact multi-scale support and weak-signal order

A set of informative leaves exposes the marked root precisely when it passes the recursive threshold rule (at least t+1 exposing children at each participating fan). For a leaf set of cardinality as small as possible, if d_j denotes the minimum cost in leaf count of turning on child j, the parent minimum is the sum of the t+1 smallest d_j, with infinity for impossible children. In the homogeneous radix-by-level Pascal tree with digits t_1,…,t_m of H−1, the minimum number of physical read locations is exactly ∏_(i=1)^m(t_i+1). This is a location count, not the total rank of the whole code.

With weak leaf strengths λ_i=ε w_i, w_i>0, an active child has λ_j=c_j ε^{d_j}+o(ε^{d_j}), c_j>0. The leading parent coefficient is exactly p^(−t) times the sum of ∏c_j over all (t+1)-child subsets attaining the smallest possible sum of d_j. The denominator tends to one and larger subsets have strictly greater positive degree. This proves the same threshold in true analytic order, not just in whether a real expression happens to be nonzero. For ternary degree-one fans the minimum is 2^m among 3^m leaves. At m=3 only eight of the 27 leaves need to be informative; at weak equal strengths information first appears at order eight. There are exactly 3^(1+2+4)=2187 minimum marked leaf sets: choose the one unused child at each of the seven active internal nodes. Each leading monomial has coefficient 3^(−7), so for uniform ε the leading coefficient is exactly one. The lowest-order signal and the leaf count coincide here because the chosen mark is coherent and the expansion is nonnegative.

## Soft-evidence phase diagram

For p identical strengths L at a fan of type t, let F_t(L)=B/A. For L>0, F_t is strictly increasing: differentiate the quotient or compare the mean exponents in numerator and denominator (the former are all strictly larger). For 1≤t≤p−2, F_t(L)/L is also strictly increasing. In fact the numerator after dividing by L uses degrees at least t and includes degrees >t, while the denominator uses degrees at most t. The ratio tends to zero at L=0, and to infinity at L=∞. So there is precisely one unstable positive fixed point, with every positive initial strength below it tending to zero and every one above it tending to infinity. At t=0 the exact ladder is 1+F_0(L)=(1+L)^p and all positive strengths amplify. At t=p−1 the term of degree p−1 in A already gives F_(p−1)(L)≤L/p, so every finite strength attenuates.

This also covers repeating digit patterns: a finite composition has strictly increasing ratio to L (multiply successive ratios, and each intermediate argument increases). It has a unique positive critical point if the block contains both a digit t≥1 and a digit t≤p−2, since those conditions give respectively vanishing ratio at zero and diverging ratio at infinity. All-zero blocks amplify and all-(p−1) blocks attenuate. This statement concerns iteration of the same evidence/block rule; it does not assume that averaging arbitrary noisy observations commutes with the recursion.

For p=3,t=1 one obtains
```
F(L) = L²(1+L/3)/(1+L),     L* = √3,     F'(L*) = √3.
```
With a uniform parent prior the probability of the marked value is (1+L)/(3+L), so the critical posterior confidence is 1/√3. The perturbation scale is also exact: starting at L*+δ, the number of iterates before leaving any fixed sufficiently small neighborhood of L* equals log(1/|δ|)/log √3 + O(1). Indeed Taylor gives L_next−L* = √3 (L−L*)(1+O(|L−L*|)); sufficiently close to the fixed point the magnitudes grow geometrically, so the sum of the log distortion terms stays bounded until exit.

For comparison, exact observations independently kept with probability q and otherwise erased obey q↦Pr(Bin(p,q)≥t+1), because the deterministic support rule acts separately on the independent child sets. In the same ternary chart this is q↦3q²−2q³, with critical q=1/2. These are two kinds of channel, not interchangeable confidence scales: the soft result conditions on a single coherent mark with weak evidence, while the erasure result randomizes where exact copies of that mark are available.


## A sharp failure outside the coherent cone

The same expansion prices arbitrary point-centred likelihoods 1+λ_i·1_{x_i=a_i}. Low subsets |S|≤t give the same A, independent of their centres. A higher subset contributes at most one term, p^(−t)∏λ_i times the indicator of the leading coefficient of its fitted degree-at-most-t polynomial; it contributes zero if the marked values on that subset are inconsistent. Thus the exception is not a smaller positive scalar: the competing fitted polynomials can return distinct parent centres.

For a ternary degree-one fan, take incompatible marks a_0,a_1,a_2 at positions 0,1,2 and equal finite positive strength L. Their three pair slopes are all distinct in F3: if two were equal, the common index would make the whole triple affine. There is no three-point fit. Each pair therefore adds exactly L²/3 at its own parent symbol, and the three additions make the parent likelihood **exactly constant**. All three children may have arbitrarily concentrated but finite preferences, while every parent mode is erased. Unequal strengths return the three separate pair-product bumps instead. So the √3 threshold cannot be transferred by keeping only the observed children’s confidence magnitudes.

## Archive transfers

- [The inverse Collatz family of 27 and its Moran recursion](https://github.com/eliottcassidy2000/math/commit/806f0d3b321807422205a9ec042ac6d616a098a1): study the recursive transfer and its critical point rather than finite level counts. Here both the rational map and its physical likelihood interpretation are exact, without any transfer to Collatz stopping.
- [Common-shift Pollock templates and their ternary lift criterion](https://github.com/eliottcassidy2000/math/commit/f52045f05c276e3e708023880a464060198f0eff): the lift must use a common mark, not independently favorable local choices. The same distinction is what lets the Pascal fan sum have one δ term instead of competing distinguished parent values.
- [Golden gap and Pisano phase-sensitive wheel](https://github.com/eliottcassidy2000/math/commit/2426a6b984285005dfc390d171e6a9b111b5ee14): a register can see only part of a threshold or recurrence when its phase tag is discarded. Here discarding the marked symbol destroys the precise one-scalar rule, while preserving it gives the critical √3 exactly.
