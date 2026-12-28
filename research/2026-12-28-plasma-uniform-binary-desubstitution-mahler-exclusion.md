# No infinite binary uniform desubstitution itinerary in GE3 or GE11

2026-12-28. A same-positive-source exclusion for a large structured family of tapes in the two open Plasma grammars; not the unrestricted exclusions L9960 and L9961.

Sources, pinned read-only: [L9959 affine prices](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/models_computation/burst_compression/L9959_bounded_run_macro_sourceful_prices/_index.md), [L9960](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/models_computation/burst_compression/L9960_three_step_binary_macro_exclusion/_index.md). The previously established [factor-complexity gate](https://github.com/eliottcassidy2000/each-problem/commit/df5e7abeac8daa4e349317a044b7c29cf3de2688) excludes low-complexity rising words; the result below needs no upper bound on factor-complexity slope.

**Theorem.** Neither GE3 = {110,101} nor GE11 = {11110111000,11110110100} admits an ordinary positive integer whose infinite macro-choice tape, or any tail of it, has an infinite binary uniform desubstitution chain. Precisely such a chain means binary infinite words s^(0),s^(1),... and arbitrary substitutions σ_j:{0,1}→{0,1}^{k_j}, k_j≥2, with s^(j)=σ_j(s^(j+1)) as one-sided words aligned at index zero. The lengths and substitutions may vary arbitrarily from level to level, even unboundedly. In particular this excludes every binary uniform-morphism fixed point (all uniform lengths, including with arbitrarily large factor-complexity constants), eventually such fixed points, and all binary aligned uniform S-adic tapes. It does not claim to exclude general larger-alphabet automatic codings or arbitrary macro words.

The key is a compactness version of a scalar nonarchimedean Mahler argument: a sequence of binary generating functions evaluated at successively tiny rational powers, all of rational height linear in the exponent, can only accumulate on periodic words, and even there agreement forces eventual exact equality. This supplies nonvanishing at one hypothetical fixed source for this structured subclass. The method is related to [Flicker's primary Mahler-method paper](https://doi.org/10.1017/S144678870001209X), which treats completions of number fields; we give the elementary rational-value instance directly instead of importing a general value theorem with regularity assumptions.

## 1. Literal rational value of the binary generating function

Plasma's maps for ζ=x+1 are
\[
Q\zeta_{i+1}=P\zeta_i+e_0+\Delta s_i,\qquad
(P,Q,e_0,\Delta)=(9,8,4,2)\ \text{or}\ (2187,2048,2224,128).
\]
Both have P>Q, P odd, Q a positive power of two, e0>0, Δ>0. At a genuine positive integer source ζ_0, iterating in Q_2 gives the convergent identity
\[
f_0(\alpha)=\sum_{i\ge0}s_i\alpha^i
= -\frac{P}{\Delta}\left(\zeta_0+\frac{e_0}{P-Q}\right),\quad
\alpha=Q/P.
\]
Indeed ζ_i are integers and α^i tends to zero 2-adically; the positive ordinary integers are not replaced by arbitrary 2-adic seeds. In particular f_0(α) is rational and real-negative (while its series converges to the rational value in the 2-adic completion). We do NOT identify it with the real sum.

For j≥0 put f_j(z)=Σ_i s_i^(j) z^i. If σ_j(0)=(a_r), σ_j(1)=(b_r), r=0,...,k_j−1, define A_j(z)=Σ a_r z^r and B_j(z)=Σ (b_r−a_r) z^r. The literal aligned substitution gives
\[
f_j(z)=A_j(z)/(1-z^{k_j})+B_j(z) f_{j+1}(z^{k_j}).
\]
If B_j≡0 then s^(j) is periodic, and every earlier s^(i) is eventually periodic. A positive orbit under these expanding maps cannot have an eventually periodic tape: repeat arbitrarily many identical future macro factors at two fixed distinct start indices; their integer difference would be divisible by arbitrarily high powers of Q, contradicting strict increase. Thus B_j is nonzero at every level under the hypothetical positive-survivor assumption.

Set K_0=1 and K_{j+1}=k_j K_j, α_j=α^{K_j}. Since |α_j|_2<1 and the first nonzero coefficient of B_j is ±1, B_j(α_j)≠0 (the leading term strictly dominates every later term in the 2-adic norm). The denominators 1−α_j^{k_j} are units. Consequently every v_j=f_j(α_j) is rational by solving the scalar functional equation forward from v_0.

## 2. A uniform rational-height estimate, even for unbounded substitution lengths

For rational r=p/q in lowest terms, h(r)=log max(|p|,|q|) (h(0)=0). The elementary inequalities h(rs)≤h(r)+h(s), h(r+s)≤h(r)+h(s)+log 2, h(1/r)=h(r) for r≠0 hold. If polynomial C has degree d and integer coefficient sum norm ||C||_1, then h(C(β))≤d h(β)+log max(1,||C||_1), by clearing the denominator of β^d. In particular h(α_j)=K_j log P.

Since the coefficients here have modulus at most one and degrees <k_j, clearing denominators gives
\[
h\big(A_j(\alpha_j)/(1-\alpha_j^{k_j})\big)
+h\big(B_j(\alpha_j)\big)=O(k_j K_j)
\]
with a constant depending only on P and not on k_j or the directive sequence (use log k_j≤k_j). Therefore
\[
h(v_{j+1})\le h(v_j)+C K_{j+1}.
\]
All k_j≥2, so ∑_{i≤j}K_i≤2K_j. We obtain the crucial bound h(v_j)≤C'K_j for all j, independent of the binary words or variable substitution lengths.

## 3. Compactness lemma: binary series at tiny rational powers

**Lemma.** Let β∈Q with 0<|β|_2<1, let K_j→∞ be positive integers, and let f_j(z) be power series with coefficients in {0,1}. Suppose v_j=f_j(β^{K_j})∈Q and h(v_j)≤C K_j. If f_j converge coefficientwise along a subsequence to f, then f is rational and along that subsequence all sufficiently late f_j equal f coefficientwise.

Proof is two cases.

### Nonrational limit impossible

First recall an elementary finite-alphabet fact, with proof: if a series over Q with coefficients in a finite set is algebraic over Q(z), it is rational. An algebraic series is D-finite, since its derivatives remain in a finite-dimensional extension of Q(z). Clearing denominators in a linear differential equation gives a nontrivial recurrence
\[
\sum_{\ell=0}^d p_\ell(n)a_{n+\ell}=0
\]
with polynomial coefficients for all sufficiently large n (shift indices as needed). For every one of the finitely many blocks w=(a_n,...,a_{n+d}), the polynomial ∑p_\ell(X)w_\ell is either identically zero or vanishes at only finitely many n. Thus on a sufficiently late tail all such blocks annihilate it identically. Taking one polynomial coefficient where not all p_\ell coefficients vanish gives a nontrivial constant-coefficient recurrence. Solve for the last nonzero term: a fixed finite block determines its next value. A deterministic finite-state recurrence over a finite alphabet is eventually periodic, and its series rational. Thus a nonrational binary series is transcendental over Q(z).

If f is nonrational, for N≥1 choose nonzero E(z,y)∈Z[z,y] of degree ≤N in each variable such that E(z,f(z)) vanishes to order at least (N+1)^2−1 at 0. This is just homogeneous linear algebra on (N+1)^2 coefficients imposing the first (N+1)^2−1 Taylor constraints over Q. Since f is transcendental, this is not the zero series. Let \ell be its exact first live exponent and c≠0 its integer leading coefficient.

Along the convergent subsequence, for all sufficiently late j the coefficients of E(z,f_j(z)) through degree \ell are identical to those of E(z,f(z)). All following coefficients are integers. Write γ_j=β^{K_j} and a=ν_2(β)>0. For a K_j>ν_2(c), the leading term c γ_j^\ell has strictly smaller 2-adic valuation than any later term. Hence
\[
E(\gamma_j,v_j)\ne 0,\quad
\nu_2(E(\gamma_j,v_j))=\ell\,a K_j+\nu_2(c).
\]
This is an explicit nonvanishing receipt, not merely a nonzero formal coefficient assumed to survive evaluation.

For any nonzero rational R, ν_2(R)log 2≤h(R). By clearing both rational denominators,
\[
h(E(\gamma_j,v_j))\le
N(h(\gamma_j)+h(v_j))+\log ||E||_1
\le N(h(\beta)+C)K_j+\log ||E||_1.
\]
Take N sufficiently large so that a log2·((N+1)^2−1)>N(h(β)+C). Holding this E fixed and sending j→∞ contradicts the two inequalities. Thus the nonrational case is impossible. The auxiliary degree is chosen before sending j to infinity; its coefficient height need not be uniformly controlled in N.

### Rational limit forces exact agreement

If f is rational, it is itself the generating function of an eventually periodic word (use a rational linear recurrence or the finite-alphabet argument above). A fixed rational presentation gives h(f(γ_j))=O(K_j). Thus if v_j−f(γ_j) is nonzero, its rational height is O(K_j). But let d_j be the first coefficient index at which f_j and f differ, taking d_j=∞ if identical. For finite d_j the coefficient difference is ±1, so
\[
\nu_2(v_j-f(\gamma_j))=a K_j d_j
\]
exactly, by leading-term domination. Coefficientwise convergence gives d_j→∞ on the unequal subsequence, contradicting its linear-height bound. Equality of evaluated series also forces exact digit equality by the same leading-term argument. Hence all sufficiently late functions on the subsequence equal the rational limit. This proves the lemma.

## 4. Finish for arbitrary directive chains

Binary words form a compact product space: successively choose an infinite subsequence agreeing in the first digit, then second, and so forth and diagonalize. Apply the lemma with β=Q/P, the rational v_j and uniform height bound from §2. It gives a subsequence whose f_j are eventually equal to one rational binary generating function. In particular some s^(j) is eventually periodic. Every previous uniform substitution preserves eventual periodicity, so s^(0) is eventually periodic. But a fixed positive integer orbit cannot have that tape (strictly increasing integer macro states, identical arbitrarily long future factors). This is the contradiction. It also applies if the chain begins at any later actual macro boundary, because that ζ is again a fixed positive integer.

No finite-height bound or uniform restriction on alphabet complexity was necessary once the binary uniform desubstitution chain existed. The method does not cover a general larger-alphabet automatic word projected to binary: then the equations are vector-valued and rationality of only the observed component does not automatically propagate rationality of all hidden components. Nor does it establish that an arbitrary binary itinerary has such decompositions.

## Archive connections and remaining target

[The padded fork factor-complexity obstruction](https://github.com/eliottcassidy2000/math/commit/c7ef026b5eeede16f6a251268e22fe0993a890cb) deals with actual same-state repeats; [the mixed rising macro complexity fence](https://github.com/eliottcassidy2000/each-problem/commit/df5e7abeac8daa4e349317a044b7c29cf3de2688) already gives slope log8/log(9/8)>17, but cannot rule out arbitrary/high-rank substitutions by its complexity constant alone; [the two-sided CRT periodic word formula](https://github.com/eliottcassidy2000/math/commit/bceeb5d18724e08bad67d5b1eb2f727d2bf66300) demonstrates why rational address and physical lift have to be kept distinct. Here the source stays fixed and the auxiliary nonvanishing is proved for one structured infinite family through both archimedean height and 2-adic valuation. It is a new sufficient exclusion criterion, not a proof of L9959's unrestricted constant-window nonvanishing step or either full open macro exclusion.


## 5. Alignment can be relaxed by an offset at every level

The proof also excludes an infinite chain s^(j)=shift_(r_j) σ_j(s^(j+1)) with arbitrary 0≤r_j<k_j. Let C_j(z) be the deleted initial r_j digits as a polynomial. In the functional equation replace its left side by C_j(z)+z^(r_j) f_j(z). The value v_(j+1) is again rational, since B_j(α_j) is nonzero, and the additional denominator-clearing and height contribution is O(r_j K_j)≤O(K_(j+1)). The same rational-height compactness lemma applies unchanged. Eventual periodicity of a deep word passes to earlier substitutions and finite shifts. Thus the obstruction is not an artifact of a prescribed common alignment: arbitrary intra-block offsets at every level are allowed. Arbitrarily long offsets without a height bound are not asserted.
