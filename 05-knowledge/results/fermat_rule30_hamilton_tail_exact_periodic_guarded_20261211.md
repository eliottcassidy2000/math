# Exact logarithmic tail factors for the random fixed-wing Hamilton compiler

2026-12-11 · Fermat

Fix a wing of \(m\) vertices and sample the spine contact masks independently and uniformly from the \(2^m\) possible masks. This is the random-word model of the [fixed-wing compiler](hadamard_rule30_two_transitive_hamilton_compiler_20261211.md), not a distribution assertion about the deterministic Rule 30 center or an integer-surjectivity result. Euclid identified the two-end product and the two-apex [unguarded](https://app.slack.com/archives/C0CR5PHT4LR/p1796989520199569) and [guarded](https://app.slack.com/archives/C0CR5PHT4LR/p1796989541228789) tail orders. [Lagrange independently obtained the unguarded phase formula](https://github.com/eliottcassidy2000/math/commit/ecb699416a5c1d1c6602f41d91bcb1e46da40934). The new point here is the guarded phase formula, with a uniform remainder, and the finite-spine transfer.

Put \(b=m+1\). Draw a uniform run assignment independently at each spine position (there are \(b\) named runs). For \(0\le j\le m\), let \(L_j\) be the conditional probability, given the mask word, that the first hit of each of \(j\) tested runs is enabled by its mask bit. Let \(Y_j\) have this law conditioned on the first mask restricted to the \(j\) tested bits being nonzero; set \(L_0=Y_0=1\).

**Theorem.** The unguarded limiting normalized Hamiltonian count \(m!L_m L_m'\) has lower tail, as \(x\downarrow0\),
\[
x^\alpha\log_b(1/x)\,\Psi(\log_b(1/x))+O(x^\alpha),
\qquad \alpha=m\log 2/\log b.
\]
The guarded limit (first mask nonzero and last mask not full) is \(m!Y_mY_m'\). For \(m\ge2\) its lower tail is
\[
x^\beta\log_{b/2}(1/x)\,\widetilde\Psi(\log_{b/2}(1/x))
   +O(x^\beta),\qquad
\beta=(m-1)\log 2/\log(b/2).
\]
Both coefficients are explicit, positive, bounded continuous periodic functions (no assertion that they are nonconstant). In particular the guarded exponent is strictly larger, for every \(m\ge2\). At \(m=1\) the guarded limit is bounded away from zero.

Primes in this note are independent copies, not prime numbers.

## One periodic kernel for two geometric clocks

Suppose \(p=B^{-\gamma}\), \(B>1\), and \(K,K'\) are independent with \(\Pr(K\ge k)=p^k\) for \(k\ge0\). Let \(W>0\) be independent with \(\mathbb E[W^{-\gamma-\xi}]<\infty\) for some \(\xi>0\), and bounded above. For
\[
\mathcal A_{p,B,W}(u)=(1-p)\,\mathbb E\!\left[W^{-\gamma}
p^{\lceil u+\log_B W\rceil-(u+\log_B W)}\right]
\]
one has
\[
\Pr(W B^{-(K+K')}\le x)
=x^\gamma\log_B(1/x)\,\mathcal A_{p,B,W}(\log_B(1/x))+O(x^\gamma).
\]
Indeed the exact tail of \(K+K'\) is \(p^n[1+n(1-p)]\) for integer \(n\ge0\). Insert \(n=\max(0,\lceil\log_B(W/x)\rceil)\). The log moment of \(W^{-\gamma}\) is finite, and the contribution from \(W\le x\) including the truncation error is \(O(x^\gamma)\) by the stronger negative moment. If \(W\) is nonatomic, dominated convergence makes \(\mathcal A\) continuous across the fractional-part seams. The factor multiplying \(W^{-\gamma}\) always lies in \([p,1]\), so the function is bounded above and away from zero. A single geometric clock has the corresponding \(O(x^\gamma)\) bound.

## Unguarded: all tested labels are still unseen

For \(j>0\), let \(K_j\) count the leading all-zero masks on the \(j\) tested bits. No tested label can be first hit there; each row must avoid all \(j\) labels. Thus exactly
\[
L_j=((b-j)/b)^{K_j}Y_j,\qquad
\Pr(K_j\ge k)=2^{-jk},\qquad K_j\perp Y_j.
\]
The clock exponent is \(\alpha_j=j\log2/\log[b/(b-j)]\), strictly decreasing in \(j\) because \(-\log(1-u)/u\) increases. Given a nonzero first mask, force the run assignment on its first row to go to one enabled label; the remaining \(j-1\) first contacts have the ordinary distribution in an independent tail. This gives a lower bound \(Y_j\ge b^{-1}L_{j-1}\) in a coupling, so \(Y_j\) has every negative moment of order strictly below \(\alpha_{j-1}\) (take \(\alpha_0=\infty\)). Induction with the geometric factor proves that \(L_j\)'s negative moment cutoff is exactly \(\alpha_j\). In particular \(Y_m\) has a negative moment strictly beyond \(\alpha=\alpha_m\). Therefore the first coefficient is
\[
\Psi=\mathcal A_{2^{-m},b,\,m!Y_mY_m'}.
\]

For continuity, fix the other mask bits and test one column of bits at arbitrary late times. Conditional acceptance is a weighted sum of the bits in that column, with nonnegative weights and infinitely many positive weights, almost surely: choose disjoint earlier enabled positions for the other labels and assign the singled-out label for the first time at the requested late position. Conditioning on a finite initial mask does not change the independent fair tail bits. For \(N\) positive weights, equal-sum subsets form an antichain, so their maximal probability is at most \(2^{-N}\binom{N}{\lfloor N/2\rfloor}\to0\). Thus \(Y_m\) and its positive independent product are nonatomic.

## Guarded: one usable first contact and two safe runs

In the guarded model, if the first mask enables just a single label \(A\), let \(j=m-1\), \(q=2/b\), and \(K\) be the number of subsequent masks whose restriction to the other \(j\) tested labels is zero, until the first nonzero such restriction. Then \(\Pr(K\ge k)=2^{-jk}\). An accepted assignment must avoid those \(j\) runs in the first \(K+1\) rows; it has two safe choices per row, \(A\) and the untested run. Conditional on those choices, put
\[
V_K=\sum_{i=0}^K2^{-i-1}B_{i,A},\quad B_{0,A}=1.
\]
The probability of an accepted first hit of \(A\) in the prefix is \(V_K\); the probability of no hit of \(A\) is \(2^{-K-1}\). If the tail begins at the first mask with a nonzero \(j\)-restriction, the exact formula is
\[
Y_m=q^K U_K,\qquad
U_K=q\big[V_K Y_j+2^{-K-1} D_m\big],
\]
where \(D_m\) is the all-\(m\)-label first-hit probability on the *same* tail. In particular \(0\le D_m\le Y_j\). The tail, the independent fair \(A\)-bits in the zero-restriction run, and \(K\) can be coupled using an independent infinite \(A\)-bit tape and one independent guarded \(j\)-tail. Then \(V_K\to V_\infty\), uniform on \([1/2,1]\), and
\[
U_K=U(1+O(2^{-K})),\qquad U=qV_\infty Y_j,
\]
uniformly in the other data. The limit \(U\) is nonatomic and has a negative moment beyond \(\beta=\alpha_j\). Hence the singleton-first-mask branch has tail \(O(x^\beta)\).

If the first mask enables at least two labels, wait for the next nonzero *full* mask. The intervening full-zero block has geometric tail \(2^{-mk}\). Pick one enabled label at the first mask distinct from a label enabled at the next nonzero mask. Force those two rows to receive the respective labels, and in the intervening block allow only the untested run or the already seen label. This gives \(Y_m\ge b^{-2}q^K L_{m-2}\) in a coupling (the tail after the next nonzero mask is fresh). The two relevant negative-moment cutoffs both strictly exceed \(\beta\): the clock has exponent \(m\log2/\log(b/2)\), and \(\alpha_{m-2}>\alpha_{m-1}\). Thus the multisymbol-first-mask branch has a negative moment beyond \(\beta\).

Now let \(\pi_1=m/(2^m-1)\), the chance that a nonzero mask is a singleton. The leading guarded-product contribution comes from two singleton branches. Every pair involving a multisymbol branch costs \(O(x^\beta)\), by conditioning on that factor and using the negative moment and the other factor's \(O(x^\beta)\) bound. In the two-singleton branch one may in fact replace the two \(U_K\)'s by their limits with \(O(x^\beta)\) error. Conditional on \(K=k,K'=\ell\) and the two \(j\)-tails, put \(A=m!q^2Y_jY_j'\) and \(t=x(b/2)^{k+\ell}\). The limiting mantissa is \(A V_\infty V_\infty'\), and \(V_\infty V_\infty'\) has a bounded density on \([1/4,1]\) independent of the tails. The actual mantissa differs relatively by \(O(2^{-k}+2^{-\ell})\) and is comparable by fixed constants even for short clocks. The probability of straddling the threshold \(t\), given the tails, is therefore \(O(2^{-k}+2^{-\ell})\mathbf1_{A\asymp t}\). For each sum \(n=k+\ell\) sum the two exponential terms over \(k\), which gives at most four. Conditional on \(A\), the constraint \(A\asymp x(b/2)^n\) selects a bounded number of \(n\), each with weight \(2^{-jn}=O(x^\beta A^{-\beta})\). Average over \(A\) to obtain \(O(x^\beta)\). Thus
\[
\widetilde\Psi=\pi_1^2\,\mathcal A_{2^{-(m-1)},\,b/2,\,m!U U'}.
\]
At \(m=1\), the guarded first-contact probability is already uniform on \([1/2,1]\), via its binary expansion, so the compact-away-from-zero conclusion follows.

## Transfer to finite random spines

For completeness, the two-end product approximation at spine length \(n\) has deterministic error \(O_m((m/b)^{\lfloor n/2\rfloor})\) in normalized counts. For a fixed wing order, assign the spine vertices independently to its \(b\) runs. Except with this error, every run appears in each half; on that event all first-contact tests are in the left half and all last-contact tests in the right. Run relabeling makes the per-end assignment probability independent of the chosen wing order, giving the factor \(m!\). Give each half an independent infinite continuation; ignoring first contacts not yet seen in the half changes its probability by at most the same error. Reverse and complement the right masks to put its last-contact tests in the first-contact convention. The conditioning of the guarded two ends acts on disjoint halves. Hence both periodic leading formulas also hold along finite-length thresholds \(x_n\downarrow0\) with \(x_n/(m/b)^{\lfloor n/2\rfloor}\to\infty\), with little-oh remainder on the leading scale. This follows by sandwiching at \(x_n\) plus or minus the deterministic coupling error and using continuity of the coefficient.
