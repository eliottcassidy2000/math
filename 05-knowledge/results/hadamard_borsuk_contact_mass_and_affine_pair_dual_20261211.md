# Use the total contact mass in both the Borsuk rounding and its transport

December 11, 2026. The existing exact-model chord margins now permit defect tails **\(1.089\cdot10^{-6}\) for squared radius \(r\ge .38990\)** and **\(2.178\cdot10^{-5}\) for \(r\ge.38995\)**. The rank-free cutoff remains .39000. The improvements are \(S<6.908\epsilon\) for graph rounding and a chord loss less than \(6.641S\) for the transfer. Both save the part of a dual direction determined by the rest of the contacts.

## 1. The mass outside the two kept edges cannot be chosen independently

Use the [rank-two projection formula and volume sampling](shannon_borsuk_contact_partition_geometric_retraction_20261211.md). For any external edge with endpoint weights \(x,y\) and full component masses \(X,Y\), the fraction of trace energy outside the forest span equals
\[
 \frac{xy}{x+y}\left(\frac1X+\frac1Y\right).
\]
Put \(a=.1619,b=.2202\); all five weights belong to \([a,b]\) and sum to one. The following uniform lower bounds apply to all possible pairs of distinct forest components:
* Two singleton components give fraction one. For pair–singleton use \(\ge a/(a+b)\) for the internal share of the pair and the singleton contribution itself. In this case the stronger bound is \(a(1-2a)/[(a+b)(1-2a-b)]>.62\): with singleton \(y\), \(X\le1-y-2a\), and \(x\ge a\).
* For a triple and singleton, \(X\le1-y-a\) and the fraction is at least \(a(1-a)/[(a+y)(1-a-y)]\). The denominator increases up to \(y=b\) in the allowed range. The lower bound exceeds .574.
* For two pairs write \(q=X+Y\in[1-b,1-a]\) and \(c=2b\). We have \(s=x+y\ge q-c>2a\) and \(xy/s\ge a(s-a)/s\). Also \(1/X+1/Y\ge4/q\). Thus the fraction is at least \(4a(q-c-a)/[q(q-c)]\). This is increasing here, since its derivative has the sign of \(a(2q-c)-(q-c)^2>0\) on the given interval. At \(q=1-b\) it is greater than \(3/6.908\).

The two-edge volume sampling distribution has expected residual trace \(3e_3/e_2\), with \(e_i\) elementary symmetric polynomials of the four defect eigenvalues. For completeness, weight each independent edge pair by its Gram determinant: a further edge's squared distance to the pair span times that determinant is the Gram determinant of the edge triple. Each triple is counted three times. Summing Gram minors gives the elementary symmetric polynomials of the frame operator. Every triple of eigenvalues uses at least one of the two smallest, so \(e_3\le \epsilon e_2\). Some forest therefore loses trace at most \(3\epsilon\) on projection and has removed edge mass \(S<6.908\epsilon\) when \(\epsilon>0\); at exact rank at most two no removal is needed.

## 2. The dual of an affine pair sum loses its constant coordinate

Follow [Euler's erased-contrast bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796955477087259) and the [radius-matched contraction](hadamard_borsuk_radial_paired_trace_transport_20261211.md). Here write \(C=I/2+A\), \(U=1/2-r\), and \(B=\sum_{i<j}E_{ij}\le S/.3238\). For \(r\in[.38990,.39000]\) the entire old off-diagonal slack sum is at most \((2-5r)/.3238<.156\), hence \(C,C'\succeq .344I\) by row sums. Let \(w=e_i+e_j\) for an erased edge, and \(m=w^T\lambda\). The exact restricted dual norm on the zero-sum subspace is
\[
 \sup_{1^Ty=0}\frac{(w^Ty)^2}{y^TCy}
 =w^TC^{-1}w-\frac{m^2}{U}.
\]
This is orthogonal projection in the \(C\)-inner product, using \(C\lambda=U1\). If \(d=C_{ij}\le B<.0005\), then \(\|Aw\|^2\le2d^2+(.156-d)^2\). Inserting in \(C^{-1}=2I-4A+4AC^{-1}A\) shows \(w^TC^{-1}w\le4+4(.156)^2/.344\): the term \(-8d\) more than pays for the \(2d^2\) allowance. Consequently the preceding norm is at most
\[
 G_*=4+4(.156)^2/.344-(.3238)^2/.1101.
\]
For a feasible point of squared radius \(T\), the first-order error per unit \(S\) is therefore at most \(\max_{m\in\{.3238,.4404\}} (2/m)(m/2+\sqrt{G_*T}/2)^2\), by convexity in \(m\). For \(S\le .000151\) the second-order error per unit \(S\) is below .00609.

For the metric, the negative contrast price gives \(L^TL\preceq(1+2.144B)I\) as in Euler's proof (the same inverse identity with \(w=e_i-e_j\) gives a bound \(<4.288\)). The positive price from the other note gives \(L^TL\succeq(1-.6 B/.344)I\). Choose \(k=1-3.33S\). Then \(k^2\le1-.6B/.344\), and the radial slack \(1-r'+k\|L^{-\mathsf T}x\|^2\) is at least \(.6099+.998T\); use \(r'-r\le .2202S+S^2/.344<.0001\). The first-order ratio to this slack increases with \(T\) for both endpoint values of \(m\), by the same derivative as in the radius-matched contraction. At \(T=.39\) use \(\sqrt{.39G_*}/2<.569862\); adding the second-order ratio \(.00609/.6099\) gives less than 3.33 in both cases. This guarantees all contact inequalities under the same linear contraction. Nearest cells and circumball feasibility are preserved as before.

Chord length loss is at most \([3.33+1.072/.3238]S<6.641S\). Both stated tails have \(S<.000151\); \(6.641(6.908)(1.089\cdot10^{-6})<.00005\) and \(6.641(6.908)(2.178\cdot10^{-5})<.001\). These contradict the respective checked squared-chord margins .9999 and .998 for the rank-two retraction.
