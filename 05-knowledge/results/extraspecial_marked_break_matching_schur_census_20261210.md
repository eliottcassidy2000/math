# Bottleneck matchings and a Schur census for marked wild breaks

2026-12-10. Fix the marked monomial Artin–Schreier quotient with distinct positive pole orders \(m_1<\cdots<m_{2r}\), prime to odd \(p\). The [marked commutator calculation](https://github.com/eliottcassidy2000/math/commit/06649bce2a28863bc85e0faf44e5774ad2abbdad) computes the top break from pair contributions when the maximum is unique and identifies a cancellation test at ties. Here the form varies among all nondegenerate alternating forms on the fixed, labeled quotient. In the **resonance-free, tie-free** regime there is an exact distribution: the smallest possible break is given by reversed pairing, and all lower-tail counts are products from nested column spaces. These are counts of bilinear forms, not of isomorphism classes or of field lifts.

## From Pfaffians to pairings

Let \(b_{ij}\) be the pair's optimal break: \(m_i+m_j\) when \(p\mid m_i+m_j\), and \(m_j+m_i/p\) otherwise, for \(i<j\). For any real \(T\), put an edge \(ij\) in the threshold graph if \(b_{ij}\le T\). A nondegenerate alternating form supported on that graph exists if and only if the graph has a perfect matching. The necessity follows by expanding the nonzero Pfaffian; sufficiency is the direct sum of standard \(2\times2\) alternating blocks on the matching. Every such form has a lift of break \(\le T\). Conversely, if **all pair weights are distinct**, the maximum nonzero pair is unique and is the actual least break; consequently the minimum over forms equals the bottleneck perfect matching value. This argument also works if tame compatibility restricts the allowed pair entries, by first deleting the incompatible edges. If weights tie, the matching value remains an upper bound on the minimum; it need not account for a canceled high layer.

Without requiring distinct weights, the **largest** possible least break over forms equals \(\max_{i<j} b_{ij}\) in the unrestricted problem. Choose a perfect matching containing one globally maximal edge and give each edge a nonzero coefficient. At its top layer the chosen edge supplies a nonzero functional by the pair result. Holding the other coefficients fixed, at most one value of the chosen coefficient can make the total top readout zero. There are \(p-1\ge2\) possible nonzero values. Thus even ties cannot prevent attaining the largest pair break. This uses the top-layer linear criterion; it does not determine the possible cancellations at lower breaks.

## Resonance-free threshold graphs

Suppose \(p\nmid m_i+m_j\) for every pair. The cost \(m_j+m_i/p\) is monotone in the larger and smaller indices. In an arbitrary matching, if the largest pole \(m_{2r}\) is paired with \(m_i\) and the smallest \(m_1\) is paired with \(m_k\), swap to \((1,2r)\) and \((i,k)\). Neither new edge costs more than \((i,2r)\): the two ordered coordinates are individually bounded by \(i,2r\). Repeat on the smaller indices. Thus a bottleneck-optimal matching is the reversed pairing \((i,2r+1-i)\), giving the value
\[
 T_{\rm match}=\max_{1\le i\le r}\big(m_{2r+1-i}+m_i/p\big).
\]
When pair breaks are distinct, this is the exact smallest marked break. For instance \(m_{2r}<p/2\) automatically gives both hypotheses: all sums avoid \(p\) and equality of nonresonant weights would force two smaller exponents to differ by a multiple of \(p\).

More generally the threshold graph in this regime has a clique on the first \(c\) vertices and an independent set on the remaining \(d=2r-c\), for a suitable boundary \(c\). One can take the largest \(c\ge2\) with edge \((c-1,c)\), or \(c=1\) if no such edge exists. Every vertex in the independent set has a prefix neighborhood in the clique. Order these \(d\) columns from smallest prefix to largest, and denote the prefix sizes \(a_1\le\cdots\le a_d\).

## Exact lower-tail count

A supported alternating form has matrix
\[
 \begin{pmatrix}A&C\\-C^t&0\end{pmatrix}
\]
with arbitrary alternating \(A\) on the clique and with column \(j\) of \(C\) supported on its \(a_j\)-prefix. If \(d>c\) or \(a_j<j\) for some \(j\), no such form is nondegenerate. Otherwise the number is
\[
 \boxed{\quad
 \left[\prod_{j=1}^d (p^{a_j}-p^{j-1})\right]\,
 p^{\binom c2-\binom{c-d}{2}}\,
 p^{s(s-1)}\prod_{i=1}^s(p^{2i-1}-1),\qquad s=(c-d)/2 .
 \quad}
\]
Here empty products are 1. With distinct pair weights this is precisely the cumulative count of forms with least break \(\le T\); with ties it still counts the below-threshold support forms.

Indeed \(C\) must have full column rank: otherwise a nonzero vector entirely in the independent set lies in the radical. For independent earlier columns their span is contained in the next prefix, so column \(j\) has exactly \(p^{a_j}-p^{j-1}\) choices. For each full-rank \(C\), nondegeneracy of the block matrix is equivalent to nondegeneracy of \(A\) restricted to \(\ker C^t\) in the clique space. A radical vector's clique component lies in this kernel, and the equation in the clique rows is solvable by adjusting the other component precisely when the clique component pairs trivially with the kernel. With full column rank an entirely independent-set radical is impossible, proving the equivalence. Restriction of alternating forms onto the kernel is surjective with fiber size \(p^{\binom c2-\binom{c-d}{2}}\). The number of nondegenerate alternating forms in dimension \(2s\) is \(|\mathrm{GL}_{2s}(p)|/|\mathrm{Sp}_{2s}(p)|=p^{s(s-1)}\prod_{i=1}^s(p^{2i-1}-1)\), by changing from a fixed symplectic basis. This factorization also gives an exact law for a uniformly chosen nondegenerate form after division by the same dimension-\(2r\) total.

For \(p=11\) and marks \(1,2,3,4\), the only possible least breaks are \(45/11,46/11,47/11\), with cumulative counts \(12100,145200,1609300\). The first value pairs 1 with 4 and 2 with 3. The finite replay traverses all \(11^6\) alternating matrices and checks these counts directly from the size-four Pfaffian.

~~~js
const p=11,weights=[23,34,45,35,46,47],cnt=[0,0,0];
for(let w=0;w<p**6;w++){
 const x=weights.map((_,i)=>Math.floor(w/p**i)%p);
 if((x[0]*x[5]-x[1]*x[4]+x[2]*x[3])%p===0)continue;
 const B=Math.max(...weights.filter((_,i)=>x[i]));
 if(B<45)throw Error("matching lower bound");
 for(let i=B-45;i<3;i++)cnt[i]++;
}
if(cnt.join()!=="12100,145200,1609300")throw Error(cnt);
~~~
