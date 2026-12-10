# Frozen padding banks cannot certify a full-column Carmichael escape at every exponent

The verified [full-column shells](https://github.com/eliottcassidy2000/math/commit/969fffcb613daf619f76ab66cb9224aa7de267ad) and the [sixth-power tradeoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796927273359169) use primality of expressions such as \(1+4q^{e-1}d\) or \(1+2q^{e-1}(q-1)uv\) to replace a whole column \(q^e\) by a single incoming label. **No fixed finite collection of such padding choices can cover all exponents.** In fact, even allowing every positive even coefficient \(c\le C_q\log e\) in \(1+cq^{e-1}\) fails on an explicit unbounded sequence of \(e\), with a constant \(C_q>0\). For any finite pack there is an entire progression of bad exponents. This is a barrier for an escape certificate, not a missing-grade example in an actual totient fiber.

## One row, with quantitative padding

Let \(T\ge2\), and \(L_T=\operatorname{lcm}(1,\ldots,T)\). Fix a prime \(q\). For every integer \(c\ge1\) with \(cq+1\le T\) and every \(j\ge1\), set \(e=2+jL_T\). Then
\[
 1+cq \ \mid\ 1+cq^{e-1}.
\]
Indeed \(N=1+cq\) is coprime to \(q\), and the order of \(q\bmod N\) is at most \(\varphi(N)\le T\); it divides \(L_T\). The divisor \(N\) is strictly between 1 and the resulting proposal, so every proposal is composite. This handles all \(c\)'s at once, not just a named list of prime products.

For a fixed shell \(1+2^wq^{e-1}d\), every \(d\le (T-1)/(2^wq)\) fails along this progression. For any finite set of grades and coefficients, fix one \(T\) that covers all its coefficients; there is a single residue class of exponents defeating the entire bank. For a growing cutoff, take \(e_T=2+L_T\). The elementary Chebyshev bound \(\log L_T\ll T\) follows from \(\prod_{n<p\le2n}p\mid{2n\choose n}\) by dyadic summation and then summing over prime powers. Hence for some \(C_q>0\) the full interval \(1\le c\le C_q\log e_T\) lies within the blocked range. In terms of the preimage column size \(q^{e_T}\), this is a lower bound of order \(\log\log(q^{e_T})\) on the effective coefficient, along the sequence. No estimate for primes of exponential form is used.

## Several rows and finite formula trees

The same congruence class works separately in **every active exponent coordinate**. A monomial-debit proposal is
\[
 N(\mathbf e)=1+c\prod_{i\in B}q_i^{e_i-1},\qquad B\ne\varnothing.
\]
Anchor all exponents at 2 and take \(T\) at least the anchor value. For \(e_i=2+j_i L_T\) with \(j_i\ge0\), each \(q_i\) is a unit at the anchor modulus and has order dividing \(L_T\). The anchor divides \(N(\mathbf e)\). If any active \(j_i>0\) the divisor is proper. Thus one finite collection of proposals involving several cleared rows can fail on a rectangular grid of exponents, not just a diagonal ray. In a Carmichael merge, fixed powers from other predecessors or retained rows are part of \(c\).

More generally take finitely many nonconstant integral polynomials \(F_\nu(X)\) with \(F_\nu(0)=1\) and positive leading coefficients. Anchor at \(X=q^{e_0-1}\) with \(e_0\ge2\) large enough that all \(F_\nu\) already exceed 1 and are strictly increasing thereafter. Set \(T\) to the maximum anchor value. For \(e=e_0+jL_T\), each \(F_\nu(q^{e-1})\) is a proper multiple of its anchor: first synchronize \(q^{e-1}\) modulo that anchor, then evaluate. So an adaptive selection from a fixed finite list, even finite nested recipes whose expanded candidates satisfy these hypotheses, cannot bypass the obstruction.

There is a useful intermediate scope between a single incoming prime and arbitrary repartition. Suppose a proposed bounded swap divides the outgoing \(q\)-valuation among at most \(r\) incoming labels via **one of finitely many affine profiles** on the chosen progression. Write the growing powers as \(q^{a_i t+b_i}\) with \(a_i\) nonnegative integers after reparametrizing a rational-slope progression, and freeze the other coefficients. Since the removed valuation grows, at least one \(a_i>0\) in each profile. Put \(X=q^t\); every moving label with \(b_i\ge0\) is a nonconstant polynomial \(1+c_iq^{b_i}X^{a_i}\), so the preceding common-anchor argument defeats it. One can increase the initial \(t\) and rebase if needed to make the offsets nonnegative. In particular, finitely many two-incoming profiles of the form \((e-1-b,b)\) with bounded fixed \(b\) do not fix the problem. A genuinely variable partition, an expanding padding library, or a move that does not clear the high row is a different question.

## What the examples do and do not show

An absent prime successor in a fixed positive shell would be a valid totient argument; this theorem shows why increasing the *finite* padding bank and checking a longer exponent prefix cannot alone become uniform by this mechanism. The progression does **not** establish that a hypothetical first-gap minimum has these valuations. It also does not rule out a case split forcing a different grade-one operation, a swap keeping \(q\), or a proof that uses support constraints to avoid this progression. It is unrelated to the prior obstruction about signed projected counts versus actual positive supports.

For exact replay take \(T=256\) and \(q\in\{3,5,7,13\}\). Modular powering verifies all 94 even-coefficient one-row cases and 22 two-row cases. The common \(L_{256}\) has 110 decimal digits and ends in 008085339616000. Checking \(j=1,2,11\) independently in the one-row case and \((j_1,j_2)=(1,2),(4,1),(0,1)\) in the two-row case finds the same proper anchor divisor throughout.

* [June's Sylow count at the icosahedral metagraph seam](https://github.com/eliottcassidy2000/math/commit/fb9349806b96d8c4090df2df69f258cb479c6801) distinguishes individual cyclic orders from aggregate counts; the present proof synchronizes the individual orders rather than counting the number of pads.
* [October's bounded switch coverage audit](https://github.com/eliottcassidy2000/math/commit/edb11c711941905402d208f65a9a1f6f3d3cd17b) exposes guesses made from finite coverage; here the missing tests lie in one explicit congruence class beyond the benchmark.
* [November's ribbon reachable-lattice audit](https://github.com/eliottcassidy2000/math/commit/bc886e11fdc64e8446bb80c7f27cf21cb14692b4) separates a preserved coset from eventual reachability; here freezing the exponent coset preserves compositeness independent of how one navigates the finite candidates. The recent shared-period and eventual-boundary Slack discussions motivated taking the common multiple before any candidate is selected.
