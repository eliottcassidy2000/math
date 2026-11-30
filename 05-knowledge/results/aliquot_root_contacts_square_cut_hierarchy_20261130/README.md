# The 20 and 650 root contacts, and how frequent divisor contacts are

This is a follow-up to the [dyadic near-perfect chart](../near_perfect_dyadic_scaling_20261130/README.md) and the [edge-count coincidence](../aliquot_square_sum_birth_coincidences_20261130/README.md). Distinguish total edge count from an actual edge to a proper divisor.

A pronic \(n=k(k-1)\) with \(k\ge3\) has the root contact \(n+k=k^2\). Thus \(20=4\cdot5\) and \(650=25\cdot26\) give actual contacts \(20\)–\(5\) and \(650\)–\(26\). In the latter case the endpoint 26 is *not* the odd core 325. Neither theorem below claims a full classification of pronic excess-two numbers.

**Prime odd part.** On the branch \(n=hq\) with \(h=2^a\) and \(q=2h-3\) prime, the coprime consecutive factors must be \(h,q\) if both exceed one. Requiring \(|h-q|=1\) leaves only \(h=4,q=5\): \(h=2\) would give \(q=1\). This proves uniqueness of 20 on its prime branch.

**Odd-square factor and even factor with prime odd part.** Suppose the consecutive factors are \(m=r^2>1\), odd, and \(hq\), \(h=2^a\), \(q\) odd prime. If \(m=hq-1\), then \(m+1\equiv2\bmod8\) and \(h=2\). Multiplicativity and the target equation \(\sigma(n)=2n+2\) now give
\[
  3(m+3)\sigma(m)=4(m^2+m+1),
\]
so \(m+3\mid28\). The only odd square \(m>1\) in this test is 25, yielding \(q=13\) and \(n=650\), which works. If \(m=hq+1\), then \(hq=(r-1)(r+1)\). The case \(r=3\) gives 8, excluded. For \(r\ge5\) both factors exceed two. The one of valuation one at 2 must carry \(q\), since otherwise it equals 2. Hence the other factor is \(2^{a-1}\) and \(q=h/4\pm1<2h-1\). The proper divisor \(hq\) is nondeficient: for this prime branch its excess is \(2h-1-q\). But [Li, Ma and Zhang, Proposition 2.1](https://publi.math.unideb.hu/paper/1759/download/) shows a near-perfect number with a redundant proper divisor is primitive abundant, so every proper divisor is deficient. This excludes the second ordering. The same paper proves at least six distinct prime factors for any **odd** solution of \(\sigma(n)=2n+2\), a separate open problem from asking for infinitely many prime-core examples.

## All divisor contacts, not just the root ones

Let \(C(N)\) count edges \(d<n\le N\) with \(d\mid n\) and \(d+n\) square. Then
\[
 C(N)=\frac{3}{4\pi^2}\sqrt N\,(\log N)^2+O(\sqrt N\log N).
\]
Indeed for \(k^2\le N\), choose \(d\mid k^2\) with \(d<k^2/2\) and set \(n=k^2-d\); there are \(\tau(k^2)-1-\mathbf 1_{2\mid k}\) choices. For \(\sqrt N<k<\sqrt{2N}\), also require \(d\ge k^2-N\). The first such root contributes \(O(\sqrt N)\) by the elementary divisor bound \(\tau(k^2)\le2k\). For each subsequent root the integer cofactor \(k^2/d\) is at most \(k^2/(k^2-N)\ll\sqrt N/(k-\sqrt N)\). Summing gives \(O(\sqrt N\log N)\).

For the main term, \(\tau(k^2)=\sum_{d^2\mid k}\mu(d)\tau_3(k/d^2)\) by the local generating series \(\sum_{e\ge0}(2e+1)t^e=(1-t^2)/(1-t)^3\). Counting triples of product at most \(X\) by the first two coordinates gives
\[
 \sum_{k\le X}\tau_3(k)
 =X\sum_{ij\le X}\frac1{ij}+O(X\log(2X))
 =\tfrac12 X(\log X)^2+O(X\log(2X)),
\]
using the harmonic-sum estimate and integral comparison. Substituting \(X/d^2\), the errors are \(O(X\log(2X))\) since \(\sum(1+\log^2 d)/d^2\) converges, and extending the leading coefficient to all \(d\) costs no more. The coefficient is \(\frac12\sum\mu(d)/d^2=1/(2\zeta(2))=3/\pi^2\). Take \(X=\sqrt N\).

The verifier counts 21,327 contacts through one million by two exact routes. The raw graph has order \(N^{3/2}\) edges (the lower bound follows from complete square rails below \(N\); the upper bound follows from at most \(O(\sqrt N)\) new contacts per vertex). Thus the factor condition is a sparse, structurally meaningful restriction.

For a separate extension of the binary square-sum analysis, see the [64- and 128-state cut hierarchy](CUT_HIERARCHY.md); the two proofs share the replay script.
