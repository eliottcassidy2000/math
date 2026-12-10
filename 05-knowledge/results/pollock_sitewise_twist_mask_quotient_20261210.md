# The sitewise Pollock twist is a parity syndrome with a quartic clock

**Exact result in the limiting hidden-sign model.** A retained mask has a computable number of independent twist bits, rather than just being visible or invisible to the two constant twists. Conditional on the emitted word, the complete list of compatible syndromes is an affine subspace. For the period-four twist \(0011\) versus zero, forbidding consecutive triples gives a quartic zero-error clock; for the constant opposite twist the same filter gives the known quintic clock. No finite-field or integer transfer is claimed.

## 1. Quotient for arbitrary sitewise twists

Write bits in \(\mathbf F_2\). Let the hidden \(X_i\) be independent fair bits, \(e_i\) arbitrary fixed bits, and
\[
 U_i=X_i,\qquad V_i=X_{i-1}+X_{i+1}+e_i.
\]
At retained sites \(i\in S\subset[1,L]\), generate symbols independently given these pairs using the [four local distributions](pollock_twist_chernoff_common_word_20261210/README.md). The unnormalized rows in the order \(00,01,10,11\) are
\[
 (6:1,3:2,0:2,-3:4),\quad (4:3,-2:6),\quad
 (-2:3,1:6),\quad (0:9),
\]
each with denominator nine.

On each parity line place an edge between \(i-1,i+1\) for each \(i\in S\); pin the vertices in \(S\). On each component take the intervals between consecutive pins. Let \(P_j\subset S\) be the set of edge centers of interval \(j\); let \(a_j,b_j\) be its endpoints. Put \(r\) equal to the number of these intervals and define
\[
 q_j(e)=\sum_{i\in P_j}e_i,\qquad
 U_{a_j}+U_{b_j}+\sum_{i\in P_j}V_i=q_j(e).                    \tag{1}
\]
These are all the conditions on the retained local pairs. To see sufficiency, extend any assignment to the hidden \(X\)'s along each parity path from any one pin (or an arbitrary initial vertex on a pinless component); each subsequent pin agrees exactly when (1) holds. Each solution has the same number of preimages under the resulting affine linear map. The edge sets \(P_j\) are nonempty and disjoint, so all \(2^r\) syndromes occur as \(e\) varies and give different affine supports. The four emission rows are linearly independent, by inspection of symbols \(6,4,1,0\) in that order; the tensor map is injective on signed measures. Therefore **exactly \(2^r\) distinct observed word laws** occur on this mask. Two vector twists give the same law precisely when their syndromes agree. Constant twists differ exactly when some interval has odd length, recovering the earlier [odd-path test](slack_seminar_pollock_invisible_mask_regular_language_20261210.md).

With \(m=|S|\), one always has \(r\le\max(0,m-2)\): the extreme sites cannot be edge centers of a pinned interval, and each counted interval uses at least one distinct center. For \(m\ge3\) equality is equivalent to a contiguous mask on its span. Equality forces every interval to have length one and every interior retained center to have both neighbors pinned; conversely an interval has one such check at each interior center.

For iid Bernoulli retention of density \(\rho\) on \([1,L]\), the expected rank is exactly
\[
 \mathbb E r=\sum_{1\le 2\ell<L}(L-2\ell)\rho^{\ell+2}(1-\rho)^{\ell-1},\qquad
 \lim_{L\to\infty}\frac{\mathbb E r}{L}=\frac{\rho^3}{1-\rho+\rho^2}.
\]
Indeed a pair at distance \(2\ell\) requires both endpoints and all \(\ell\) opposite-parity centers retained and the \(\ell-1\) interior same-parity pins absent, without constraints beyond the endpoints. This counts independent checks, not the probability of actually reading them without error.

## 2. Exact zero-error information in any emitted word

The alphabet splits into \(\{6,3,0,-3\}\) and \(\{4,-2,1\}\), revealing \(D_i=U_i+V_i\) exactly. The \(D_i\) are jointly uniform for every twist: among any nonempty selection of the linear forms \(X_{i-1}+X_i+X_{i+1}\), the smallest index contributes a coordinate absent from all later selected forms. Substituting \(V_i=U_i+D_i\) into (1), put
\[
 H_{j,i}=\mathbf 1_{i\in P_j\cup\{a_j,b_j\}},\qquad
 C_j(D)=\sum_{i\in P_j}D_i.
\]
Then \(HU=q+C(D)\). The matrix \(H\) has full row rank: the space (1) has dimension \(2m-r\), and every \(D\) has a fiber of dimension \(m-r\) by the surjection just proved. Within that fiber \(U\) is uniform.

Let \(A\subseteq S\) be the positions whose symbol is \(0\) or \(-2\). At each position outside \(A\) the symbol pins \(U_i\) uniquely. At each position in \(A\) both choices of \(U_i\) have positive conditional probability. Consequently, given the word, its **entire compatible syndrome set** is
\[
 C(D)+H_{S\setminus A}U_{S\setminus A}+\operatorname{im}(H_A).
\]
It has exactly \(2^{\operatorname{rank}H_A}\) elements. In particular the observed zero-error syndrome quotient has rank \(r-\operatorname{rank}H_A\); a linear combination of checks is exact iff it annihilates every ambiguous column. This includes cases where no row is directly readable but a combination is: for \(S=\{1,2,3,4\}\), the length-one checks have supports \(123\) and \(234\). If exactly positions \(2,3\) are ambiguous, neither individual bit survives and their sum does.

## 3. An even check gives a genuinely quartic clock

With a single check of length \(\ell\) and no other retained sites, (1) constrains only the two endpoint \(U\)'s and the \(\ell\) center \(V\)'s. An observed word rules out the opposite check value exactly when all its sites have unambiguous symbols. The four conditional probabilities of an unambiguous symbol are \(7/9,1/3,2/3,0\). Their average is \(4/9\), and the first- and second-bit Walsh coefficients are \(1/9,5/18\). Conditioning the independent local pairs on (1) therefore gives the exact success mass
\[
 b_\ell(q)= (4/9)^{\ell+2}+(-1)^q(1/9)^2(5/18)^\ell .
\]
For odd checks this agrees with the [all-odd path hierarchy](pollock_sparse_decoder_all_minimum_odd_path_rates_20261210.md).

Now propose each reveal independently with probability \(\rho\), retaining a proposal unless both its neighbors were proposed. With two-sided proposals the mask never has a consecutive triple. The shortest nonempty check is \(11011\), of length two; it does not distinguish the two constant twists. But the twist \(e_i=\lfloor i/2\rfloor\bmod 2\) satisfies \(e_i+e_{i+2}=1\), so this even check always distinguishes it from zero when all four symbols are unambiguous. The two success masses are
\[
 q=0:\ 1049/26244,\qquad q=1:\ 999/26244.
\]
In \(L\sim t\rho^{-4}\) sites, the probability of a cluster of at least five retained sites with successive gaps \(\le2\) is \(O(L\rho^5)=O(\rho)\) by a union bound over its first five sites. Different such clusters use disjoint hidden signs and emitted random choices given the mask. On the complementary event every cluster has at most four sites, and only \(11011\) has a check: for length one there would be a triple, and length \(\ell\ge3\) requires at least five sites. An isolated marked \(11011\) occurs with probability \(\rho^4(1+O(\rho))b_2(q)\) per start, by specifying its four proposals and finitely many bounding absences. Overlapping distinct starts require at least five proposals; starts at sufficiently large fixed separation are independent. The factorial moments at \(L\sim t\rho^{-4}\) thus converge to those of a Poisson variable of mean \(tb_2(q)\) (any group of overlapping starts of size at least two loses at least one power of \(\rho\)). Consequently the first zero-error time \(\tau\) satisfies
\[
 \rho^4\tau\ \Longrightarrow\ {\rm Exp}(b_2(q)),\qquad
 \rho^4\mathbb E\tau\longrightarrow 1/b_2(q).
\]
For the mean, test one isolated \(11011\) at fixed, sufficiently widely spaced candidate positions. Their proposal and symbol sets are disjoint, yielding a uniform exponential tail on the rescaled time. The finite endpoints can remove only a bounded number of starts. This quartic clock arises from changing the twist, not by admitting triples.

The [exact JavaScript replay](../../04-computation/experiments/pollock_sitewise_twist_mask_quotient_20261210.js) checks 223,948 hidden assignments across masks and twists, 21,845 support projections, 105 rank coefficients, and the single-check masses for lengths 1, 2 and 3. Archive inputs: the [Wick private-row obstruction](https://github.com/eliottcassidy2000/math/commit/953bd74d01e337fbb47711f917e0f707a7a4fc5a) suggested eliminating ambiguous columns rather than individual tests; [Collatz alternating moving-run chords](https://github.com/eliottcassidy2000/math/commit/ec8e89b5063af7b73b1c83afcbb2397cc82452a6) suggested separating intervals between consecutive marked endpoints; the [crystallographic dimension hierarchy](https://github.com/eliottcassidy2000/math/commit/8c85fbb5ab16a90872e2fb9cb498fa6a8af92ec4) suggested counting the dimension of the quotient before inspecting a favored direction.
