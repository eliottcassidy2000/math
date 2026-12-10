# Erdős #25: a log-log first-hit moment suffices for almost every rotation

**PROVED, conditional.** For the activated singleton classes of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), let $b_m$ be the Haar mass of integers first covered at modulus $m$ in the undelayed profinite union. If

    Σ_m b_m (1 + log log(3m)) < ∞,                              (1)

then for Haar-almost every common unit rotation (multiply the residue modulo each modulus by the same profinite unit) the activated union has logarithmic density equal to the undelayed Haar mass. This improves the prefix test with weight log(2m). It does not cover every singleton family and it does not select the identity rotation.

## 1. Random depth charts price a certificate, not a prefix LCM

Write a Haar profinite integer as $x_p=p^{W_p}U_p$, with independent geometric valuations (tail $p^{-a}$ at depth (a)) and independent Haar units. Let $F$ be the undelayed union indicator. For (t>0), independently sample a depth $E_p$ at each prime with $\Pr(E_p\ge a)=p^{-ta}$. At depth zero refresh the whole coordinate $(W_p,U_p)$. At positive depth keep $W_p$ and the unit modulo $p^{E_p}$, refreshing only the remaining unit digits. Let $T_t$ average these conditional expectations.

Use a product orthonormal basis: at each valuation coordinate use the constant and a basis of the mean-zero subspace; at the unit coordinates use characters. The basis products with finite support are complete. Let $q$ be the unit conductor and $D_V$ the squarefree product of primes at which the valuation basis factor is nonconstant. The eigenvalue is $\exp(-tL)$, where $L=\log\operatorname{lcm}(q,D_V)$. Indeed the mode survives precisely when each needed local depth is retained. Let $Q_y$ keep the modes with $L\le y$; dependence on valuations in this range is allowed at every prime up to $\exp(y)$.

For a point whose first hit is the rule of modulus $m$, that rule still holds after refresh if every prime factor retains the depth in $m$. This remains true whether the rule observes a positive valuation, a unit digit, or just divisibility. The probability of keeping the certificate is exactly $m^{-t}$. Thus

    ⟨F,(I−T_t)F⟩ ≤ Σ_m b_m(1−m^(−t)),
    ||F−Q_y F||₂² ≤ (1−exp(−1))^(−1) Σ_m b_m min(1, log(m)/y).

Summing at $y=2^j$ proves the joint Dini bound $\sum_j\|F-Q_{2^j}F\|_2^2<\infty$ under (1). This step does **not** project an entire prefix into one conductor. Large cross-rule frequencies are controlled by certificate survival.

## 2. Harmonic cancellation with the larger valuation chart

Use the [joint cap operator](erdos25_joint_dini_unit_rotations_erdos_20261210.md). Given valuations, put $Z_X=\prod_{p\le X}p^{W_p}$. Condition on $Z_X\le X$ and evaluate $F(W,Uu(Z_X))$, where $u(n)_p=n/p^{v_p(n)}$. The resulting operator $M_X$ is uniformly bounded from joint $L^2$ into $L^2(U)$, since the cap probability $H_X\prod_{p\le X}(1-1/p)$ is bounded below by Mertens and unit translations preserve Haar. Conditional on the cap the weight of $n\le X$ is $1/(nH_X)$.

Let $Z=\exp(y)\le X$, and consider a nonprincipal unit character $\chi$ of conductor $q\le Z$, with arbitrary square-integrable coefficient $g$ depending on valuations at all primes $\le Z$. Write $n=dm$ with $d$ supported on primes $\le Z$ and $m$ coprime to their product $P$. The coefficient depends only on $d$, and $\chi(u(n))=\chi(u(d))\chi(m)$, extending $\chi$ to an ordinary Dirichlet character on the free factor. Uniformly in $Y$,

    |Σ_(m≤Y, (m,P)=1) χ(m)/m|
      ≤ Σ_(b|P) |χ(b)|/b · sup_T |Σ_(l≤T) χ(l)/l|
      ≪ (log(2q)) ∏_(p≤Z)(1+1/p).

Here Möbius inversion opens only the exclusion condition, and periodic cancellation bounds the unrestricted harmonic character sum by $O(\log(2q))$. Summing over $d$ costs a second Euler product $\prod_{p\le Z}(1-1/p)^{-1}$ times the geometric expectation of $|g|$, at most $\|g\|_2$. By Mertens, each product is $O(\log(2Z))$. The resulting operator bound for a nonprincipal mode is

    O(y³ / log X) ||g||₂.

Parseval sums these estimates without a mode count. In particular the bound holds for the nonprincipal part of $Q_yF$. Treat the principal component separately: for finite valuation tests the harmonic mean converges to the geometric mean by CRT and finite-depth truncation; the uniform cap bound extends it to all square-integrable scalar tests.

For each $c>1$, use $X_k=\lfloor\exp(c^k)\rfloor$, and take $y_k$ the largest dyadic power below $(\log X_k)^{1/5}$. Each dyadic scale occurs $O_c(1)$ times. Both the retained nonprincipal norm and the norm of the projected error after applying $M_{X_k}$ are square summable (the latter by the Dini bound). Chebyshev and Borel–Cantelli give almost-sure convergence to the joint mean on each such grid. To pass between grid points, couple the samples at $X\le X'$: retain $n$ when the larger-cutoff sample has $n\le X$; then zero only the new auxiliary valuations at $X<p\le X'$. For a bounded test the difference is at most twice its bound times $1-H_X/H_{X'}+\sum_{X<p\le X'}1/p$. This is $O(\log c)+o(1)$ between consecutive grid points. Intersect over a countable sequence $c\downarrow1$. This argument works for any bounded test satisfying the (Q_y)-Dini condition.

Finally the activated average is bounded above by $M_XF$, since a rule checked at $n$ has modulus $\le n$ and cannot use the auxiliary primes $>X$. For any fixed finite prefix, the activated average has its periodic Haar limit at every rotation. Taking the supremum over prefixes supplies the matching lower limit.

## 3. Stress test: strict improvement, and a genuine non-Dini example

For each $k$ choose a disjoint finite block $B_k$ of odd primes with $1\le\sum_{p\in B_k}1/p\le2$, and assign the modulus $2^k p$, $p\in B_k$, the CRT residue defined by $n\equiv 2^{k-1}\pmod{2^k}$ and $n\equiv0\pmod p$. These are distinct actual singleton moduli. The disjoint gates $W_2=k-1$ have probabilities $2^{-k}$; the covered probability conditional on the gate is $s_k=1-\prod_{p\in B_k}(1-1/p)$, bounded away from both zero and one.

For all sufficiently large $k$ one can take $B_k\subset(A_k,A_k^C]$ with $\log\log A_k=k^2$ and fixed $C=e^3$, by [Mertens' prime reciprocal estimate](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf). Then (1) is finite but the log-weighted first-hit moment diverges. Conversely one can place $B_k$ beyond $\log\log A_k=2^{2k}$. For $y=2^j$ and $\exp(y)<A_k$ the chart $\mathcal F_y=\sigma(W_p:p\le\exp(y))$ misses the entire prime block. The test depends only on valuations, so its error under $Q_y$ is at least its mean conditional variance given $\mathcal F_y$. On that gate the variance is $s_k(1-s_k)$. Summing these disjoint-gate lower bounds over $j$ proves divergence of the actual squared spectral errors, not just failure of the sufficient moment test. Nevertheless this family has density at *every* rotation: rules from $k>K$ only hit multiples of $2^K$, and the earlier blocks are finite. Dini summability is sufficient, not necessary.

## Transfer ledger

Anchor: first-hit Haar mass and the earlier joint cap operator. Niche source: [the induced-subtournament refresh spectrum in session 248](session248_recursive_symmetry_20261110/SYNTHESIS.md#4-the-metagraph-has-a-recursive-spectrum-of-newly-born-invariants). The eigenvalue again measures retention of the mode's whole support, not the number of coordinates an ambient chart can see; independent prime depths replace a fixed vertex budget. Wildcard: [independently prescribed Pollock phases](https://github.com/eliottcassidy2000/math/commit/88f9545777b0badd0bfd2c431384648a51c31eaa) suggested retaining independent local data before charging the global constraint. No tetrahedral estimate or tournament isomorphism invariant is transferred. The obstructing example separates arithmetic convergence from this choice of spectral control; unrestricted #25 remains open.
