# B_h marked contrast spaces and the number of balanced radix views

Dec 10, 2026. This combines [the original marked Gram constraint](slack_seminar_erdos41_marked_translate_gram_resolution_20261210.md), [Euler's two-mark sector](https://app.slack.com/archives/C0CR5PHT4LR/p1796945667061739), and [the growing-radix near-matching geometry](https://app.slack.com/archives/C0CR5PHT4LR/p1796945637174689). It gives a quantitative limitation on **banks** of radix marginals, even when the radix is chosen after looking at the set.

Let \(A\subset[0,X]\) be a \(B_h\) set with m points, repetitions allowed in the definition, and \(1\le k\le h\). For each k-subset S of distinct marks let \(v_S\) be the indicator of the h-sum outputs having S among their summands, on a clock with modulus greater than hX. Let \(W_k\) be the space of k-mark contrasts whose sum over all extensions of each fixed \((k-1)\)-mark is zero. Assume \(m\ge2k-1\). Then
\[
 \dim W_k=\binom{m}{k}-\binom{m}{k-1},\qquad
 \Big\|\sum_S w_S v_S\Big\|^2
 =\binom{m+h-2k-1}{h-k}\,\|w\|^2\quad (w\in W_k).
\]
For \(h=3,k=2\), the squared singular value is \(m-2\), as in the two-mark Gram calculation. For \(k=h-1\) it is \(m-h+1\), while one summand is still genuinely unmarked.

### Gram calculation

Two marked columns with \(j=|S\cap T|\) have intersection size
\[
 g(j)=[z^{h-2k+j}](1-z)^{-m},
\]
where negative indices give zero. Indeed, a common output must use the same h-multiset by \(B_h\); the union of the two marked sets is forced, and the remaining terms form an arbitrary multiset. Let \(I_i\) be the incidence map from weights on k-subsets to their sums over extensions of each i-subset. The \((S,T)\) entry of \(I_i^\mathsf{T}I_i\) is \(\binom ji\), so Newton expansion gives
\[
 G=\sum_{i=0}^k \Delta^i g(0)\, I_i^\mathsf{T}I_i.
\]
Each finite difference multiplies the coefficient series by \(1-z\) and shifts the observed coefficient by one. Hence \(\Delta^i g(0)=[z^{h-2k+i}](1-z)^{-(m-i)}\). On \(W_k\), all \(I_i\) with \(i<k\) vanish, because the lower maps factor through \(I_{k-1}\) up to constants. Thus only the asserted coefficient remains. To see the dimension, use the subset-lattice upward and downward maps \(U_j,D_j=U_{j-1}^\mathsf T\). Direct incidences give \(D_{j+1}U_j-U_{j-1}D_j=(m-2j)I\), so \(U_{k-1}\) is injective for \(m>2(k-1)\), and its transpose has full rank. At the harmless boundary where \(W_k\) is zero the energy statement is vacuous.

### A bank of quotient and remainder marginals

For an integer radix K, retain the full quotient and remainder marginals of the output vector. That is, for each output coordinate \(n\) form \(u=\lfloor n/K\rfloor,v=n\bmod K\); retain row sums over v and column sums over u. All observations for this radix have combined rank at most \(\lfloor hX/K\rfloor+1+K\), independent of carries or of how the occupied cells are arranged. For radices \(K_1,\ldots,K_T\), the union of their observation spaces has rank at most the sum of these bounds. A scaled isometry on \(W_k\) preserves, under projection onto a rank-r observation space, average energy fraction at most \(r/\dim W_k\).

Consequently, for a critical-density \(B_h\) candidate \(m\gg X^{1/h}\), even the **full** marginals at balanced radices \(K_i\asymp\sqrt X\) retain at most \(O(T X^{1/2-k/h})\) of the top marked energy on average. If \(k>h/2\), a nonvanishing fraction needs \(\Omega(X^{k/h-1/2})\) balanced radix views. For \(B_3\) and two marks this is **\(\Omega(X^{1/6})\)** different views, or the comparable dimension in any alternative collection of marginals. A single radix retains at most \(O(X^{-1/6})\) regardless of whether its input incidence graph is almost a matching. The statement does not bound the information retained by the *joint* occupied cells or by nonlinear decoding, and it does not settle Erdős #41.
