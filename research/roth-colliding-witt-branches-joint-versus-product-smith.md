# Colliding Roth branches: the joint overlap is unchanged, the product need not be

This answers the collision excluded in [Euler's named-form extension](https://github.com/eliottcassidy2000/math/blob/b0f12ec9db0e4b1cad8c50bfdf175d5635b978cf/research/roth-short-witt-overlap-arbitrary-marked-form-multiplicities.md) in two separate senses of “require both.” The chart is the ordinary balanced Roth graph overlap, not the full released Witt admissibility filtration. No global auxiliary polynomial is constructed here.

Let S=Z/p^k (or its finite unramified extension), and let W_D consist of homogeneous binary degree-D forms g invariant under independent formal p-small shifts of U and V. This is the ring condition on g in the [short Witt overlap](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3155140f996404bf5b18bb4014c00bf31b03e42f/notes/witt-short-chart-overlap-descends-through-roth-graph-discounts.md). Write g(t)=g(t,1), and read a requirement at a root a as membership in (t−a)^r.

## 1. Separately imposed branch conditions collapse by residue, at all precisions

In S[u], g(a+u)=g(b+u) whenever a≡b mod p. This follows by specializing the shift parameter, with u independent. In particular
\[
(t-a)^r\mid g(t)\ \Longleftrightarrow\ (t-b)^r\mid g(t).
\]
The distinction is not erased from the original rings; it is erased exactly from this invariant read. Therefore all separately imposed inequalities on one residual branch combine by maximum, even at arbitrary precision. On a short branch with root a,
\[
g((a+u)^p)=g(a^p+u^p),
\]
because the binomial cross terms are p-small. Comparing coefficients gives the long order ceil(r/p) at the residual Frobenius branch a^p. Root orders at distinct residues can still be combined by product because their representatives differ by units. For Galois-stable demands grouped over a common finite unramified splitting ring, the resulting conditions descend by monic division using Frobenius-stable representatives (e.g. Teichmüller representatives). Consequently Euler's existing layer formula applies to the *distinct residual orbits* after taking the maximum within each orbit, with orbit size as the degree. This part concerns separate constraints; it does not convert a product containing repeated residual factors to a separate system.

## 2. A literal product needs one additional equation in the one-slip cluster

Put one root at 0 by homogeneous translation, take a nonzero lift difference a with v_p(a)=e≥1 (cap at k), and demand
\[
P(t)=t^{M-1}(t-a)\mid g(t),\quad 2\le M\le D.
\]
Diagnostic: this is equivalent to the separate conditions together with the scalar reading
\[
J_a(g)=\sum_{j=M-1}^D g_j a^{j-(M-1)}=0.
\]
Indeed the separate conditions force the first M−1 coefficients to vanish, and after the monic division by t^{M−1}, the remaining divisibility condition is evaluation at a. No division by a occurs. Reading g(a) on the original witness instead multiplies J by a^{M−1}, which can annihilate the entire decisive direction.

Here is its exact price at all precision layers. Define
\[
w_j=\max(0,k-1-\min(v_p(j),v_p(D-j))),\qquad v_p(0)=+\infty .
\]
The formal shift test is exactly g_j∈p^{w_j}S: comparing the coefficient from a shift by p in the variable with exponent n gives the necessary r=1 condition v_p(g_j)+1+v_p(n)≥k for n>0. It is sufficient, because v_p(binomial(n,r))≥v_p(n)−v_p(r) and r−v_p(r)≥1. Apply this in both variables; the joint condition follows by composing shifts. Homogeneous translation preserves it.

For ambient precision i (0≤i≤k), set
\[
m_j(i)=\max(i,w_j),\quad
\eta_i=\min\bigl(k,\min_{M-1\le j\le D}\{m_j(i)+e(j-M+1)\}\bigr).
\]
The separate lattice at layer p^i has \(\sum_{j=M-1}^D(k-m_j(i))\) powers of p worth of free coefficients. The image of J is precisely the ideal p^{η_i}S (each independently variable summand gives the indicated principal ideal, and the minimum ideal valuation generates their sum). Hence for the product module Q,
\[
F_i=\log_p |Q\cap p^i S^{D+1}|=\sum_{j=M-1}^D(k-m_j(i))-(k-\eta_i).
\]
Then F_i−F_{i+1} counts ambient Smith exponents ≤i; missing columns have exponent k. For an unramified extension use the residue field cardinality as the logarithm base. These formulas give a complete filtered count even where the pair of root evaluations sees no distinction at all.

At the critical degree D=M=p^{k-1} with k≥3, the coincident product t^D permits a unit coefficient. For t^{D−1}(t−p^e) the only candidates in that degree are scalar multiples of the product, and the exponent D−1 slot forces the scalar valuation to be at least max(0,k−1−e). Thus one nonzero separation digit can demand k−2 further digits in the top coefficient while the separate root conditions are literally identical. Smallest along this family: mod 8 in degree 4, X^4 works at the coincident product, but X³(X−2Y) permits only even scalar multiples. The separate demands X³ and X−2Y do permit X⁴. The extra read is evaluation *after a monic division*, not another head point.

Replay: [101 small configurations and 36,529 invariant candidate polynomials](../experiments/roth-colliding-witt-branch-smith.js), using formal binomial shift checks and monic long division, independent of the image-size calculation.

## Cross-session hooks

- [Aliquot 20/41/42](https://github.com/eliottcassidy2000/math/commit/a916c02400610a02810785ddf61e97575c8bfc9b): separate named factors from pooled support; multiplicative placement matters.
- [Pell inventory](https://github.com/eliottcassidy2000/math/commit/d05dd79854c67aaf8a390fda3d8dab7d5ce1fc8c): preserve independent orderings. Here unweighted evaluation and valuation-ordered evaluation require different registers.
- [Rotated Borsuk shell](https://github.com/eliottcassidy2000/math/commit/d975c15fca75b3894b3bd79a79768469c1be17bc): replace an outer estimate by the first shell where two equally sized configurations diverge. Here we compute that shell exactly.
- [Tetrahedral disclosure](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cafc7b4dc1fbb77b28dc15a6bb666a74229b8d47/notes/tetrahedral-carry-disclosure-exact-dual-and-obstruction.md): overlapping local requirements may look unchanged while their joint construction carries a separate read. Different categories; no claim that the two gaps are numerically related.
