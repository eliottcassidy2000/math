# The four-color surface decoder has exact orientation TV \((2/3)^F\)

In the [tetrahedral \(A_4\) palette](https://github.com/eliottcassidy2000/math/commit/4eb2ea60d4a059b05b0b30dbd92042a93c4ac806), write \(z=4,0,1\) for the face fixed-color count. Compare two connected closed surfaces with the same face count \(F\) and Euler characteristic \(\chi\), one orientable and one nonorientable (e.g. torus and Klein bottle). The full labeled fixed-count laws have total variation distance
\[
 (2/3)^F.
\]
An optimal equal-prior decision uses only **one bit per face**, the test \(z=1\), and its global parity. No deterministic or randomized compression of the local count can improve that decision. Here optimal means maximizing total variation, not minimizing samples needed to estimate a nonzero moment.

For an indicator of the count \(z\), its coefficients at the two complex one-dimensional characters of \(A_4/V_4=C_3\) are equal, given by
\[
 c(4)=1/12,\qquad c(0)=1/4,\qquad c(1)=-1/3.
\]
Indeed the identity is a singleton, double transpositions contribute three trivial quotient elements, and the two four-element classes of 3-cycles contribute the two conjugate cube roots whose sum is \(-1\). The mixed-face character convolution formula in the linked proof implies an exact **rank-one signed difference**:
\[
 \Pr_{\rm orientable}(z_1,\ldots,z_F)
 -\Pr_{\rm nonorientable}(z_1,\ldots,z_F)
 =2\prod_{i=1}^F c(z_i).
\]
The trivial and real three-dimensional terms cancel because \(\chi,F\) agree. The complex terms survive only in the orientable law, and their dimension factor is one. Consequently half the absolute sum is \((\sum |c|)^F=(2/3)^F\). The sign of the difference is positive exactly when an even number of faces have \(z=1\). Thus the binary bit per face preserves all of this total variation (its two signed coefficient sums are \(1/3,-1/3\)); equal-prior testing can in fact retain only the parity of those bits. This establishes optimality by the exact likelihood-sign test, even though it need not retain a general likelihood ratio.

This bit also gives a one-moment universal decoder if it is assigned weights \(\pm1\). For \(w(z)=1-2\mathbf1_{z=1}\), the character coefficients are \(-1/3\) at the trivial character, \(1/3\) at the three-dimensional character, and \(2/3\) at each complex linear character. Therefore
\[
 \mathbb E\prod_f w(z_f)=(-1/3)^F+3^{\chi-2F}+2(2/3)^F\mathbf1_{\rm orientable}.
\]
The formula follows either from the same convolution or by the local coefficient table; \(F\) is even for closed triangular meshes. The possible scales of the residual \(3^{\chi-2F}\) and the orientability term are separated since \(\chi\le2,F\ge4\). Subtract the trivial baseline, read orientability by this gap, and recover \(\chi\) from the remainder. Thus a two-outcome local coarsening of the four-color action is already sufficient; the three possible fixed-count values do not need to be saved separately. The parity decision and decoder concern the finite palette model only.
