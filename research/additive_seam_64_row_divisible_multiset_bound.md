# A 16-divisible multiset excludes 206 errors on 64 additive rows

[Hadamard's half-chart rigidity](https://github.com/eliottcassidy2000/math/commit/ed89f3a6407b30ffb6fd2eaceb2850b67fb73f5c) and [Euler's half-count argument](https://github.com/eliottcassidy2000/translations/commit/bec9c30daeeaa6db05d13fb43d1ff96e906cf818) leave the unrestricted binary additive error range 206–224 at 64 rows. A divisibility constraint on the *half-chart excesses* excludes both 204 and 206. The remaining interval is **208–224**, and affine averaging makes the unrestricted density at least **13/126** at every dimension at least six. This does not assume translation invariance or quadratic row maps.

## From half-chart counts to a divisible multiset

Use \(E=\mathbb F_2^6\), write \(M=2h\) for the total number of errors, and suppose \(M<224\). Then no 32-row affine hyperplane can be optimal by the cross-cost theorem. As every such flat has even error count, each has at least 50. Label the two halves associated to a nonzero normal \(a\in E^*\) by \(j=0,1\), and let their error counts be \(50+2y_{a,j}\), with \(y_{a,j}\ge0\) integral. Put \(u_a=y_{a,0}+y_{a,1}\). Each error pair lies in 31 of the 126 halves, hence
\[
\sum_{a\ne0}u_a=31h-3150.
\]

Let \(\mu(d)\) be the number of error pairs of difference \(d\), set \(\mu(0)=0\), and use the unnormalized binary Fourier transform. At a nonzero a, the error pairs crossing the two halves count \(M-100-2u_a\), so
\[
\widehat\mu(0)=2h,\qquad \widehat\mu(a)=200-2h+4u_a.
\]
The parity of \(\mu(d)\) is the linear bit \(\lambda(d)=(\sum_i\ell_i)(d)\): along the pairs of fixed difference d every row occurs exactly once, and there are 32 pairs, so the constant error bits sum to zero. Let \(\epsilon=1\) if \(\lambda\ne0\) and 0 otherwise. Write \(\nu(d)=(\mu(d)-\lambda(d))/2\), identifying the bit \(\lambda(d)\) with 0 or 1. Set
\[
u'_a=u_a+8\epsilon\,1_{a=\lambda},\qquad N=\sum u'_a=31h-3150+8\epsilon.
\]
The extra term accounts for the nonzero Walsh coefficient −32 of a nonconstant linear bit. Hence
\[
\widehat\nu(0)=h-16\epsilon,\qquad
\widehat\nu(a)=100-h+2u'_a \quad(a\ne0).
\]
For \(d\ne0\), Fourier inversion gives
\[
\nu(d)=h-100-\frac1{16}\sum_{a:a(d)=1}u'_a .
\]
Thus the multiset consisting of \(u'_a\) copies of each nonzero a is **16-divisible**: every binary linear functional picks a total multiplicity divisible by 16. This is a necessary condition for any assignment below 224, including higher-degree row maps.

## Small forbidden lengths

A \(2^k\)-divisible multiset on nonzero vectors restricts to a \(2^{k-1}\)-divisible multiset on any hyperplane. For independent a,b, twice the selected weight of b on the a=0 hyperplane is \(w(b)+w(a+b)-w(a)\), all of whose terms are divisible by \(2^k\). The average selected weight over linear functionals is half the multiset size. The fraction selecting weight zero is a negative power of two, since they form the annihilator of the support.

- If \(M=204\), then \(N=12\) or \(20\). A nonempty multiset of length 12 cannot be 16-divisible. In length 20 the only nonzero weight would be 16 and the fraction selecting zero would be \(1-20/32=3/8\), impossible.
- If \(M=206\), then \(N=43\) or \(51\). For length 43 the average forces some weight 32, leaving an 8-divisible hyperplane section of length 11. That section could have only weights 0 and 8; its zero fraction would be \(1-11/16=5/16\), impossible. For length 51, a weight 48 would leave an impossible 8-divisible section of length 3. Without weight 48 the average forces weight 32 and hence an 8-divisible section of length 19. That section in turn has some weight 16 by its average, giving a nonempty 4-divisible section of length 3, also impossible.

Together with the cited lower bound of 204, and even parity of the entire error count, this gives \(M\ge208\). The 8-fiber construction still gives 224. Averaging affine 64-sets in larger binary spaces yields density at least \(208/\binom{64}2=13/126\). This does not claim 208 is attainable: the dual multiset condition is necessary, not sufficient for a common covector assignment.

## Archive draws

- [Darby first-hit interval clusters](https://github.com/eliottcassidy2000/math/blob/63e6bee4bcef96780dd6ed45d33d16877fa3b479/05-knowledge/results/gauss_erdos592_interval_first_hit_clusters_gap_14e10_20261212.md): retain a structured excess rather than average it away; here the excess itself has integral Walsh restrictions.
- [Klein action on the cusps](https://github.com/eliottcassidy2000/math/blob/63e6bee4bcef96780dd6ed45d33d16877fa3b479/07-reflections/the-cusps-are-the-klein-group-hardness-is-the-genus.md): two independent binary cuts and their sum form a small incidence identity, here used to halve divisibility on a hyperplane.
- [Additive energy as a spread measure](https://github.com/eliottcassidy2000/math/blob/63e6bee4bcef96780dd6ed45d33d16877fa3b479/07-reflections/additive-energy-is-the-spread-axis-klein-S175.md): local overlap is not determined by the scalar mass; here the dual weight divisibility exposes information lost by the scalar error count.
