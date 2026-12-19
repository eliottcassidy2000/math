# Uniform rare-square crossover, keeping all escape primes

This combines the [critical-width cofactor law](https://github.com/eliottcassidy2000/math/blob/51fb7edeb5ef0ad2924d374fdef6a69dcdb011f2/research/erdos935-square-root-window-escape-law.md) with the [wide-width quadratic strip sieve](https://github.com/eliottcassidy2000/math/blob/0d4997fb49c8ab9f035565a7a377909c5a911e97/research/erdos935-rare-square-escape-wide-block-quadratic-strip-sieve.md). For any fixed \(\epsilon>0\) with nonempty range,
\[
 N^{3/7+\epsilon}\le k\le\sqrt{2N},\qquad c=k/\sqrt N,
\]
the probability of a unique escaping prime with \(p>tk\) and marked site \(j/k\in[a,b)\) is
\[
 \frac{(b-a)F(c,t)}{\log k}+O_\epsilon(1/\log^2 k),\qquad
 F(c,t)=c\sum_{u\ge1}\left(\sqrt{2/u}-\max(tc,\sqrt{1/u})\right)_+ .
\]
The error is uniform for \(t\ge1\) and \(0\le a\le b\le1\), without truncating at a fixed multiple of \(k\). Two or more escapes have probability \(O_\epsilon(1/\log^2 k)\). This includes slowly shrinking \(c\) and the fixed critical width, but does not cover the intermediate width gap below \(N^{3/7+\epsilon}\). It is a typical-start estimate, not pointwise Erdős #935.

## Strip size with unequal cofactors

Let \(U=\lceil3N/k^2\rceil\). In a joint occurrence we know that \(up^2,vq^2\in[N,2N+k]\) and differ by less than \(k\). Order the labels so \(u\ge v\), set \(\alpha=\sqrt{u/v}\), and retain the natural p-interval, of length \(O(\sqrt{N/u})\). The strip around \(\alpha p\) has half-width \(O(k/\sqrt{Nv})\), since both \(q\) and \(\alpha p\) are \(\gg\sqrt{N/v}\). Hence its unsieved area is \(O(k/\sqrt{uv})\), not a bound using the largest cofactor for every prime size.

A rational slope contributes no actual pairs. Write \(u=g h^2,v=g l^2\) with \(h,l\) coprime. A nonzero difference has absolute value at least \(g(hp+lq)\ge2\sqrt{gN}>k\), and equality of the two multiples would require distinct primes \(p,q>k\) to divide one of the bounded integers \(h,l\).

For irrational \(\alpha\), rationalization of \(u h^2-vz^2\) at the nearest integer \(z\) to \(h\alpha\) gives \(\|h\alpha\|\gg(\sqrt{uv}\,h)^{-1}\); here \(u\ge v\), which is essential in keeping this constant. In a pair of classes modulo \(d\), the strip width is divided by \(d\) and the consecutive p-parameter interval has length \(O(\sqrt{N/u}/d+1)\). The [same discrepancy and Selberg argument as the truncated strip proof](https://github.com/eliottcassidy2000/math/blob/0d4997fb49c8ab9f035565a7a377909c5a911e97/research/erdos935-rare-square-escape-wide-block-quadratic-strip-sieve.md#move-from-start-classes-to-the-two-square-multiples) gives a class count equal to the area of the enlarged rectangular strip divided by \(d^2\), up to
\[
 O\big(\sqrt{\sqrt{uv}\,\sqrt{N/u}}+\sqrt{uv}+1\big)
 =O(N^{1/4}v^{1/4}+\sqrt{uv}+1).
\]
For clarity, the Erdős–Turán cutoff balances interval-size/cutoff with the bound \(O(\sqrt{uv}\,H)\) on the harmonic sum through frequency \(H\). The additive \(O(\sqrt{uv}+1)\) covers short parameter intervals and endpoints. Use one constant half-width throughout the p-interval: only an upper bound on actual pairs is needed. Inserting this error in the existing two-prime upper sieve at length \(R=N^\eta\), with sufficiently small \(\eta(\epsilon)>0\), gives the main term \(O(k/(\sqrt{uv}\log^2 R))\) and the above error times \(R^{8+o(1)}\).

Sum over all \(u,v\le U\), and multiply by \(k/N\) for the number of start windows containing a given pair. The main term is \(O(k^2 U/(N\log^2 R))=O_\epsilon(1/\log^2 k)\). The total error is
\[
 \ll R^{8+o(1)}
 \big(N^{-1/4}U^{7/4}+N^{-1/2}U^{5/2}+N^{-1/2}U^{3/2}\big),
\]
which is a power saving since \(U\ll N^{1/7-2\epsilon}\). Thus there is no need to discard the \(p>Ak\) tail to prove the pair estimate.

## Single-witness term and crossover

For each \(u\), count primes in
\[
 \left(\max(tk,\sqrt{N/u}),\ \sqrt{2N/u}\right]
\]
and multiply by \(((b-a)k+O(1))/N\). The difference between this interior count and the actual start window occurs only within \(k\) of the two integer endpoints \(N,2N\). Even with trivial integer counts in each affected prime interval, the resulting total probability error is
\[
 O\left(\frac{k}{N}\sum_{u\le U}\left(1+\frac{k}{\sqrt{Nu}}\right)\right)
 =O(1/k+k/N).
\]
The [prime number theorem with its classical error](https://assets.cambridge.org/97805218/49036/excerpt/9780521849036_excerpt.pdf) replaces each prime count by its logarithmic integral. The endpoint heights sum to \(O(\sqrt{NU})\), and each endpoint is at least \(k\), so the total PNT error after multiplying by \(k/N\) is smaller than any inverse power of \(\log k\).

Do not approximate the logarithm uniformly up to the largest prime. In the variable \(y=p/k\), the multiplicity of intervals is \(\#\{u:1\le u c^2 y^2\le2\}\), bounded by \(O(1/(c^2 y^2))\) on its support. Hence
\[
 c^2\int_1^\infty \#\{u:1\le u c^2 y^2\le2\}\log y\,dy=O(1).
\]
Since \(0\le1/\log k-1/\log p\le\log y/(\log k)^2\), the first-moment main term is exactly the stated \(F(c,t)/\log k\) up to the uniform squared-log error. The full pair estimate transfers that calculation to unique escapes. Here \(p^3>3N\) for large \(N\), so the valuation is exactly two.

There is also a small-\(c\) expansion, sharper than the old \(O(c)\) estimate. Let \(x=(tc)^{-2}\) and \(S(z)=\sum_{1\le u\le z} u^{-1/2}\). Then
\[
 F(c,t)=c\big(\sqrt2 S(2x)-S(x)-tc(\lfloor2x\rfloor-\lfloor x\rfloor)\big).
\]
Euler–Maclaurin gives \(S(z)=2\sqrt z+\zeta(1/2)+(1/2-\{z\})/\sqrt z+O(z^{-3/2})\). The two fractional-endpoint terms cancel the floor correction. For fixed \(t\) this yields
\[
 F(c,t)=1/t+(\sqrt2-1)\zeta(1/2)c+O_t(c^4).
\]
Thus the first bandwidth correction is linear with a negative, threshold-independent coefficient. It is visible in the probability estimate when \(c\) shrinks more slowly than \(1/\log k\); it is not a pointwise statement about the powerful fraction.
