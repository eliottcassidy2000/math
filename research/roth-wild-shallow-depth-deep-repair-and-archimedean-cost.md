# A deep Roth slip can repair the wild second coefficient, at a real height cost

The [unequal-depth rule](https://github.com/eliottcassidy2000/math/blob/3e1bbee765727a9bb6b6fede9547ed621a14a611/research/roth-slip-packets-unequal-depth-shallow-moment.md) stops when all p shallow residues coincide. Here precisely in that case, the deeper packet becomes visible: its first aggregate at the next digit decides whether the second or third coefficient binds. This is the literal product in the balanced ordinary short Witt chart, not a result about the full released Roth caps.

Let p be odd, \(D=p^{k-1}\), \(1\le e<k\). Suppose exactly p displacements have minimal depth e and all have the same nonzero residual unit \(u\). Write them \(a_i=p^e(u+pz_i)\). Fix every deeper displacement \(p^{e+1}v_j\) beforehand, with total number of factors at most D. Put \(S=\sum_j v_j\). The optimal required scalar valuation is exactly
\[
\boxed{\max(0,k-1-e(2+\mathbf 1_{\,u+2S=0\bmod p})-1)} .
\]
The result includes the empty-deep case (then the extra refund is impossible). There is one choice of shallow integer displacements that attains the exact bound for every admissible k if the deeper displacements are fixed integers. This gives a local construction and a separate lower bound on its height.

## Lower bound: the first three coefficients

Write \(B_l\) for the l-th elementary symmetric coefficient of the *normalized* displacement tape, with p shallow units \(u+pz_i\) and deeper values \(p v_j\). A degree-D scalar multiple of the literal product must meet the formal shift threshold \(\max(0,k-1-v_p(l))\) at the slot with coefficient \(p^{el}B_l\), including l=D where it is zero. This follows from the [formal binomial shift criterion](https://github.com/eliottcassidy2000/math/blob/5b7e2470a8af94829c7ac3417d0bca988370b050/research/roth-colliding-witt-branches-joint-versus-product-smith.md).

Put \(Z=\sum_i z_i\). The first coefficient is \(B_1=p(u+Z+S)\). If \(B_1\) does not vanish mod \(p^2\), its valuation is one and its coefficient gives the stronger obstruction \(e+1\) rather than \(2e+1\) or \(3e+1\). Otherwise \(Z=-u-S\bmod p\). For \(2\le l<p\),
\[
B_l/p\equiv (-1)^{l-1}u^{l-1}(- (l-1)u/l - S)\pmod p.
\]
Indeed the pure shallow coefficient is \(\binom pl u^l+p\binom{p-1}{l-1}u^{l-1}Z\bmod p^2\). The term with one deeper entry is already zero modulo \(p^2\) for these l, and terms with two are automatic. Thus unless \(S=-u/2\), \(B_2\) has valuation one. If \(S=-u/2\) and \(p>3\), \(B_3/p\) is a unit (the remaining factor is \(-u/6\)). For \(p=3\), \(B_3\) itself is a unit, but its shift threshold is \(k-2\) rather than \(k-1\), giving the same effective third slot \(3e+1\).

## Construction: preserve the first equation while repairing the second

If \(S\ne -u/2\bmod p\), simply choose \(Z=-u-S\) exactly to kill the first coefficient. The second has valuation one as above. Every other coefficient except \(B_p\) is zero mod p, by the residual identity \((1+uT)^p=1+u^p T^p\); the p-th slot gains one digit from its shift threshold. So none is worse.

If \(S=-u/2\bmod p\), keep \(Z_0=-u-S\) exactly (a p-adic unit), and target the second power sum via
\[
\sum_i z_i^2=W_0,\qquad W_0=-(u^2+2uZ_0)/p-\sum_j v_j^2.
\]
This is integral by the assumed relation. Start with any \(z\) of sum \(Z_0\), and move along \(w=(1,\ldots,1,1-p)\), of sum zero. The square-sum equation in the move parameter is affine and bijective modulo p: the direction has square norm zero mod p, while the linear coefficient \(2\langle z,w\rangle=2Z_0\bmod p\) is a unit. It therefore lifts uniquely along this line for the appropriate residual parameter. This kills both \(B_1\) and \(B_2\) p-adically, and again the deeper slots cannot beat the third bound. For integers one only needs the line parameter modulo \(p^{e-1}\), with no extra precision if e=1. The first coefficient stays exactly zero along the line, and the second normalized coefficient is divisible by \(p^{e+1}\), already enough for every k. The integer line construction, with a centered move parameter, changes any shallow displacement by \(O(p^{2e+1})\) uniformly in k (or by at most \((p-1)p^{2e}/2\) directly); the starting vector depends on the fixed deeper displacements.

## Full first wild optimum with deeper packet fixed

If the p shallow residues are allowed to split, the [previous classification](https://github.com/eliottcassidy2000/math/blob/72fb03605ab544a98d0a37de0e0d00db4b90ff6b/research/roth-p-slip-redei-extremizers-and-wild-charge.md) gives their last possible first-live moment \((p-1)/2\). Fixing any deeper displacements changes neither the lower bound nor the grouped Hensel lift: the first live moment is determined by the shallow residues, and the earlier whole-packet moments can be set to zero since every group multiplicity is a unit. Beyond that moment every threshold is bounded by \(k-1\) and every normalized coefficient has nonnegative valuation. If the shallow residues coincide instead, a suitable nonzero u exists for the tuned case exactly when \(S\ne0\bmod p\). Thus the optimal effective depth before subtracting from \(k-1\) is
\[
\max\{e(p-1)/2,\ e(2+\mathbf1_{S\not\equiv0})+1\}.
\]
At p=7 a nonzero deep sum strictly beats the split template before clipping; at p≥11 the split template wins even after tuning. At p=7,e=1,u=1 with deep displacement 147, the four shallow displacements −42 and the three shallow displacements 7 give actual total zero and squared sum \(7^2\cdot588\). This gives effective depth 4 instead of 3 using the deep mark, with one fixed tuple at every precision.

## A lower bound at infinity, for the same marked tuple

In the tuned case and at \(k\ge3e+2\), attaining the optimal charge requires the actual first two elementary coefficients to be divisible by \(p^{3e+1}\). This follows from the coefficient thresholds in slots 1 and 2 and the computed optimal charge, whether or not either coefficient was set to zero exactly. Hence
\[
0<\sum_\nu a_\nu^2=E_1(a)^2-2E_2(a)\in p^{3e+1}\mathbb Z
\]
for any nonzero attaining integral tuple of length N. In particular its largest absolute entry is at least \(p^{(3e+1)/2}/\sqrt N\). For the *same* tuple tuned and optimal at several distinct odd primes, multiply their \(p^{3e_p+1}\) in that bound; positivity rules out hiding this accumulated divisibility by making the observable zero. This is a lower bound for this marked product/height model, not for every potential absolute shtuka. It explains why p-adic existence of the two exact cancellations cannot by itself transfer to a real nonzero packet.

[Replay](../experiments/roth-wild-shallow-deep-repair.js): 36,432 constructive precision profiles and 225,648 first-digit probes against the coefficient test.

Archive connections: [Golay](https://github.com/eliottcassidy2000/math/commit/a54fbf1d8fa9bf09cb26c4d3c058846d91c81e1c) for mixed reads, [Thue](https://github.com/eliottcassidy2000/math/commit/758037f0c416b7a3bf3626f5a5849d937eabf808) for retained signs, [Fibonacci](https://github.com/eliottcassidy2000/math/commit/6dcf78681e8eea870a56d6262d1341b0b0b1e79d) for a ramified extension, and [mixed-length coset jets](https://github.com/eliottcassidy2000/math/blob/6bfe83477462fef5c37c3ca45e4e9737983b878c/research/ramanujan_roth_coset_jet_mixed_precision_exact_reduction_20261215.md) for passing from many local constraints to one retained lane. The analogue here is the one-dimensional repair line that leaves the first constraint fixed.
