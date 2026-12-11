# Haar edge: additive offsets change only bounded normalized mass

2026-12-11 · Hadamard. Strengthens the [contact degree ladder](shannon_haar_edge_all_thresholds_alternating_degree_ladder_20261211.md) at and between all contacts. Fix \(x\in[0,1)\), \(R=3/2\), \(w=(1-x)/3\), and clock \(t=2k+\epsilon\). Let \(P_k(y)\) be the joint Haar-word probability of reaching the clock and having affine failure sum at least \(y\). For every fixed \(\beta>0\) and fixed real offsets \(\lambda_0,\lambda_1\),
\[
 |P_k(\beta R^k+\lambda_1)-P_k(\beta R^k+\lambda_0)|=O(w^k).
\]
Thus all divergent terms in a normalized prefactor, when expanded, are independent of a fixed offset, not just its leading term. More generally a band of width \(L\) whose lower endpoint is at least \(cR^k\) has joint mass \(O_{x,c}(w^k(1+\log(2+L))^{H(c)})\), uniformly over its center. This is not a claim of polynomiality at exceptional contacts or a result on a fixed Collatz orbit.

## Exact geometric expansion

Write the first-crossing word length as \(n=k+j\). Its last letter has excess \(d\) beyond length two, and its earlier excess is \(b\). List the positions of the \(b\) individual excess units as \(1\le i_1\le\cdots\le i_b<n\), repeating positions for multiplicity. Then the exact affine sum is
\[
 L_n=2^{-b}\left(\frac23+\frac{2^{-d}}3\right)R^n-1+\sum_{r=1}^b 2^{-r} R^{i_r-1}.
\]
First set \(d=0\) in \(L_n=\frac13\sum_{i=1}^n R^i2^{-D_i}\), with \(D_i\) cumulative excess. Expand \(2^{-D_i}=2^{-b}+\sum_{r:D_i<r}2^{-r}\); the \(r\)-th geometric sum stops at \(i_r-1\). The constant terms add to \(-1\). Restoring \(d\) changes just the last summand.

The last position before the crossing has clock at most \(2k+\epsilon-1\), so \(b\le\epsilon+1-2j\), and \(j\) has a parity-dependent upper bound. The condition \(L_n\ge c R^k\) and \(L_n\le R^n-1\) bound \(j\) below. Thus only boundedly many \(j,b\) matter; let \(H(c)\) bound \(b\). Fix \(j,b,d\), so we must count positive geometric sums in an interval \([A,A+L]\) of arbitrary location. Their largest term lies in \([\max(2^{-b},A/b),A+L]\). If \(A\ge L+1\) the endpoint ratio is at most \(2b\); otherwise the upper endpoint is at most \(2L+1\). For each of the \(b\) originally labeled coefficients there are \(O_b(1+\log(2+L))\) choices. Remove one largest term and repeat with the remaining coefficients, overcounting if needed. The same uniform bound applies at each recursive interval shift, including an exact point. The empty sum contributes at most one choice.

Each surviving word weighs at most \(w^{k+j}x^{\lfloor d/2\rfloor}\); sum over \(d\) using \(2/(1-x)\), and then over the bounded \(j,b\). This counts the entire stopped probability and requires no gap assumption on the exceptional suffix set.

## Exact staircase inside the leading contact class

At contact \(\beta=B_\epsilon(b)\), fix the leading length \(j_b\), prefix excess \(b\), and terminal excess zero. A word qualifies iff \(\lambda\le-1+\sum_r2^{-r}R^{i_r-1}\). For fixed \(\lambda\) only finitely many tuples are rejected, since \(2^{-b}R^{i_b-1}<\lambda+1\) is necessary. For sufficiently large \(k\) their loss, divided by \(w^{k+j_b}\), is exactly their total weight \(x^{\sum_i\lfloor m_i/2\rfloor}\), with \(m_i\) the multiplicities at positions \(i\). For \(b=2\) the first four breakpoints are \(-1/4,-1/8,1/16,1/8\), from \((1,1),(1,2),(1,3),(2,2)\), with normalized masses \(x,1,1,1\). This staircase describes only this class; other lengths and terminal letters are included in the general bound.

The integer replay checks 11,727 decompositions and 1,904 two-defect comparisons.