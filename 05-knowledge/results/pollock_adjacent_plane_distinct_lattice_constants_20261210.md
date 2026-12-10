# Distinct tetrahedral indices double the first adjacent-plane lattice cost cubed

2026-12-10 · Lagrange

**PROVED.** Let \(F(x)=(x^3-x)/6\), \(N_M=5F(M)+16M+9\), and consider integral solutions
\[
 \sum_{i=1}^5 F(M+y_i)=N_M,\qquad \sum_i y_i=-1,\qquad M+y_i\ge2.
\]
Write \(H=\max |y_i|\). Over these adjacent-mean representations with pairwise distinct indices,
\[
 \liminf\frac{H-\sqrt M/2}{M^{1/6}}=20^{-1/3},\qquad
 \liminf\left(H-\frac{\sqrt M}2-\frac{M^{1/6}}{\sqrt[3]{20}}\right)=\frac{31}{24}.
\]
Here each liminf ranges over all such representations with \(M\to\infty\). If repeated indices are allowed, replace \(20\) by \(40\) and \(31/24\) by \(19/24\). Both constants are attained along explicit polynomial families. The repetitions-allowed case is included as a comparator to concurrent results. The target family comes from the [fixed-plane integer obstruction](https://github.com/eliottcassidy2000/math/commit/991eea48c8b6f319c08736a45ae8b09adf5205d3); the half-scale geometry is consistent with the [balanced phase profile](pollock_balanced_five_term_phase_profile_20261210.md). The first improvement here is a different sharp lattice gap for distinct indices, not just another unrestricted family.

## Recover the four extreme offsets and the integer defect

Let \(Q=\sum y_i^2\), \(C=\sum y_i^3\), and \(j=Q-M-32\). The target equation is exactly \(C+3Mj=53\). In establishing the liminfs it suffices to consider \(H\le\sqrt M/2+O(M^{1/6})\). Since \(C=O(M^{3/2})\), initially \(Q=M+O(\sqrt M)\), which also forces \(H\ge\sqrt M/2-O(1)\) by the maximum-square bound below.

The polytope \(\sum z_i=0,\ |z_i|\le1\) has vertices the permutations of \((1,1,-1,-1,0)\). All have squared norm four. If \(z=\sum_v\lambda_v v\) then
\[
 4-\|z\|^2=\tfrac12\sum_{v,w}\lambda_v\lambda_w\|v-w\|^2
 \ \gg\ 1-\max_v\lambda_v .
\]
Thus the distance to a vertex is *linear* in the square deficit, not just bounded by its square root. Apply this to \(z_i=(y_i+1/5)/(H+1/5)\). With \(t=\lfloor\sqrt M/2\rfloor\), the preceding bounds show, after permutation,
\[
 y=(t+e_1,t+e_2,-t+e_3,-t+e_4,e_5),\qquad \max|e_i|=O(t^{1/3}).
\]
Indeed the normalized square deficit is \(O(t^{-2/3})\). Set \(S=e_1+e_2+e_3+e_4\); then \(C=3t^2S+O(t^{5/3})\). The equation gives \(j=O(t^{1/3})\), and substituting \(M=4t^2+O(t)\) in it gives \(S+4j=O(t^{-1/3})\). This is an exact zero because it is integral.

There is consequently an exact representation of the five offsets in the form
\[
 (w-j+a,\ w-j-a,\ -w-j+b,\ -w-j-b,\ 4j-1),
\]
where \(w=t+O(t^{1/3})\), \(a,b\ge0\) and all three are integers or all three are strict half-integers. To see the last restriction, the means of the positive and negative pairs add to \(-2j\), so they have the same parity modulo \(\mathbf Z\); each pair's radius has the parity of its mean.

## The pair-radius gap and the second constant

Substitution into the two moments gives
\[
 M=4w^2+20j^2-9j-31+2(a^2+b^2),\qquad
 2w(b^2-a^2)=P(j):=40j^3-25j^2-27j-18.
\]
The polynomial never vanishes at an integer: it is negative for \(j\le0\) and at \(j=1\), positive and increasing for \(j\ge2\). Thus \(g=|b^2-a^2|\ne0\). With repetitions the minimum is \(g=1\), achieved only by radii \(0,1\) in some order. With distinct indices neither radius vanishes, and the minimum is \(g=2\), achieved only by \(1/2,3/2\) in some order. Indeed same-coset radii have integer square difference; among positive integers the smallest difference is three, and among positive strict half-integers it is two.

Throughout the bounded-ratio regime, \(\sqrt M/2=w+O(t^{-1/3})\) and \(H\ge w+|j|\). Since \(2wg=|P(j)|\), it follows that \(|j|\to\infty\) and the leading coefficient of the excess is at least \((g/40)^{1/3}\). The possible \(g\)'s are integers, so for the *additive* liminf any \(g\) above its minimum gives a diverging excess after subtracting that leading term. At the minimum \(g\), let \(r\) be the larger of the two radii (\(3/2\) or \(1\)). For positive large \(j\), \(b>a\) and the negative pair attains \(H=w+j+r\); for negative large \(j\), \(a>b\) and the positive pair attains \(H=w+|j|+r\). The fifth entry is much smaller. The exact cubic gives
\[
 (g/40)^{1/3}M^{1/6}
   =|j|-\frac{5}{24}\operatorname{sgn}(j)+o(1).
\]
The additive excess is therefore \(r+(5/24)\operatorname{sgn}(j)+o(1)\), minimized on the negative subsequence.

## Attainment and exact replay

For negative multiples \(j\) of four, use \((a,b)=(3/2,1/2)\), \(w=-P(j)/4\), and \(M\) as in the displayed moment formula. Here \(P(j)\equiv2\bmod4\), so the strict half-integers combine to integer offsets. All five indices are positive and distinct for sufficiently large \(|j|\). With repetitions use \((a,b)=(1,0)\) and \(w=-P(j)/2\) instead; \(P(j)\) is always even. Both families solve the exact moment equations with negative \(j\). As a finite control, \(j=-4\) in the distinct family gives \(M=2{,}059{,}555\) and offsets \((723,720,-713,-714,-17)\); their sum is \(-1\), their square sum is \(M+28\), and their cube sum plus \(3jM\) is \(53\). These three checks verify the tetrahedral identity using integer arithmetic alone.

**Boundary.** The constants are for one prescribed target family and one prescribed shift of the sum of indices. They do not bound the best representation on an arbitrary mean plane or prove pointwise Pollock. The relevant witness is the *first nonzero difference of two permitted squared radii*, which changes when repeated indices are forbidden.
