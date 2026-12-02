# Berggren's A-ray, Moore frames, and a geometric 63

This extends [the umbral calculation](../moore_umbral_sieve_and_fourier_gap_20261202/README.md) and [the branch transport proof](../moore_triple_obstructions_and_primitive_transport_20261202/README.md).

## Two clocks, not one

Use the Berggren convention
\[
A=\begin{pmatrix}1&-2&2\\2&-1&2\\2&-2&3\end{pmatrix}.
\]
For \((a,b,c)\) on \(c-b=1\), its image is \((a+2,b+2a+2,c+2a+2)\), so it visits all odd first legs starting at 3 and takes \((15,112,113)\) to \((17,144,145)\). The matrix preserves the Lorentz form \(a^2+b^2-c^2\), and \(N=A-I\) has \(N^3=0\). Thus discrete powers are \(A^j=I+jN+\binom j2N^2\), or continuous time-one flow \(A^j=e^{j(N-N^2/2)}\). This is polynomial growth along the light cone. The degree-two cycle clock has the same step size on the length but a different meaning: \(C_\ell\) for odd \(\ell\ge3\) is Moore of degree two and diameter \((\ell-1)/2\). That leaves only \(C_5\) when the diameter is fixed at two.

The sparse clock \(x\mapsto2x+1\) is conjugate to doubling by \(x\mapsto x+1\): from 0 it visits \(1,3,7,15,31,63,\ldots\). On this clock the divisibility condition \(t\mid15\) becomes \(2^j-1\mid 2^4-1\), equivalently \(j\mid4\). So only 1, 3, 15 pass on that orbit, and 5 is missed by the orbit despite yielding a graph. The first-leg row 63 would prescribe degree 993, not 57. In the degree-57 branch chart, 63 may instead be a cycle length: a closed itinerary of 21 distinct branches lifts to a 63-cycle exactly when its return permutation has a 3-cycle. For a fixed itinerary, \(N_{21}+3N_{63}\le56\), counting one lift per corresponding return-permutation orbit. Longer orbits use up the remaining slots. This is a different counting setup from sums over families of itineraries.

## A geometric obstruction: complementary packings of subspaces

For diameter two let \(n=d^2+1\), \(t=\sqrt{4d-3}\), \(r=(t-1)/2,\ s=(t+1)/2\). Root a hypothetical graph and consider its leaf graph \(B\), a cover of \(K_d\) on \(d-1\) sites per branch. The unweighted Moore equation yields \(B^2+B=(d-1)I+J-D\), with \(D\) the block-diagonal matrix of all-ones blocks. On the direct sum \(W\) of the branch zero-sum spaces \(U_i\) of dimension \(k=d-2\), the two orthogonal projections are \(\Pi_+=(B+sI)/t,\ \Pi_-=(rI-B)/t\), using \(B|_W\).

Project each branch into the positive space and rescale by \(\sqrt{t/s}\); this defines an isometry \(\Phi_i\) because its diagonal Gram block is \(I\). For distinct branches
\[
\Phi_i^*\Phi_j=\frac1s P_{ij}|_{U_j},
\]
where \(P_{ij}\) is the matching transport. Thus **every principal angle** between the two subspaces is \(\arccos(1/s)\), not merely an averaged angle. Also \(\sum_i \Phi_i\Phi_i^*=(t/s)I\); this is an equi-isoclinic tight fusion frame, in the terminology of [Fickus et al.](https://arxiv.org/abs/2212.12617). The complementary construction uses \(-P_{ij}/r\) and tightness \(t/r\). This particular frame formulation is an exact rewriting of the Moore block equation, not a claim that arbitrary frames construct graphs.

Taking traces in the geometric tightness identity forces the ambient positive-space dimension \(dks/t\). The rejected rows \(t=7,9,11,13,17\) would require dimensions \(572/7,665/3,5394/11,12341/13,46647/17\), respectively. This is the root-local dimension version of the [Hoffman–Singleton obstruction](https://people.orie.cornell.edu/dpw.orie6334/HoffmanS60.pdf): \(t\mid d(d-2)\), hence \(t\mid15\). It rejects all later rows without a finite stopping cutoff. This is not independent of the original spectrum, but the geometry says precisely *what* cannot be packed and extends to principal-angle tests.

The small cases have actual compatible attachments. \(C_5\) is the special degree-two case, with no nonzero branch spaces. At Petersen, \(d=3,k=1\); the positive packing is three lines at \(60^\circ\) in the plane. Gauging two matching edges to the identity, the third must swap its two slots: otherwise the three positive Gram off-diagonals are \(+1/2\) and the Gram matrix has rank 3 instead of 2. With that swap the leaf graph is a 6-cycle; adding the three heads and root gives the Petersen graph. At Hoffman–Singleton the ambient ranks are 21 and 14. The actual construction is the family of five pentagons and five pentagrams on \(\mathbb F_5\), using cross-matchings \(y=x+ij\); the field prevents a two-by-two rectangle from closing since \((i-i')(j-j')\ne0\). See [Elkies's construction](https://people.math.harvard.edu/~elkies/Misc/hsgraph.pdf). A Berggren row with formal first leg 1 is instead \((1,0,1)\), encoding \(d=1\), not \(C_5\).

## At degree 57 remove one branch: the denominator 63 is exact

The positive packing would have 57 subspaces of dimension 55 in dimension 1672, every pair with angle cosine \(1/8\). Gauge the selected branch 0 to have identity transports. Orthogonally project the other 56 subspaces away from \(\Phi_0\)'s image and renormalize:
\[
Q=I-\Phi_0\Phi_0^*,\qquad
\Psi_i=(1-1/64)^{-1/2}Q\Phi_i\quad (i\ne0).
\]
Then each \(\Psi_i\) is an isometry, and for \(i\ne j\), neither zero,
\[
\Psi_i^*\Psi_j=\frac{8P_{ij}-I}{63},\qquad
\sum_{i\ne0}\Psi_i\Psi_i^*=\frac{40}{21}I
\]
on the remaining \(1672-55=1617\) dimensions. Here \(63=8^2-1\) is exactly the Gram normalization loss, not an analogy with a cycle length. The sum identity follows by compressing \(\sum\Phi_i\Phi_i^*=(15/8)I\) with \(Q\). Cross-Gram singular values are \(|8e^{i\theta}-1|/63\) from the nonconstant permutation eigenphases, hence lie in \([1/9,1/7]\). The lower endpoint occurs precisely when the normalized permutation has at least two cycles (a nonconstant fixed direction); the upper endpoint occurs precisely when it has an even cycle. The permutation in this gauge is the return transport around the triangle of branches \(0,j,i\), so this data measures actual cycle structure of the contacts, not merely their number.

A possible 57 proof now has a specific inverse problem: realize the complementary tight frames with cross-Gram maps that all permute the same 56 simplex vertices in each fibre, or rule that out. The numerical dimensions and the one-branch deletion normalizations are consistent; they cannot by themselves settle that problem. The degree-57 case remains open; see [Less is Moore](https://arxiv.org/abs/2610.04815).
