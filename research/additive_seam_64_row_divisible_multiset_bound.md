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

## The current 216 endpoint: both directional sides are individually divisible

[Euclid's 52-error gap and the combined code argument](https://github.com/eliottcassidy2000/math/commit/cb03167a720000afbd8204cd76759b7b28aa6fe2) raise the actual lower endpoint to **216**; the conclusion 208 of the previous section has been superseded. Assume M=216 for the following necessary conditions. Every 32-row half has ≥52 errors, so now write its count as \(52+2y_{a,j}\). The two-half sums \(u_a=y_{a,0}+y_{a,1}\) have total 72. Put \(\delta_a=y_{a,0}-y_{a,1}\), and denote the degree in the bad-comparison graph by \(D(x)\).

Let \(\lambda(x)=(\sum_i\ell_i)(x)\) be the directional parity bit as before. Vertex degree parity is \(D(x)\equiv c+\lambda(x)\pmod2\) for some fixed c, by summing the edge equation at x; the sum of the directions at each x is zero. On the other hand \(\widehat D(a)=4\delta_a\) for nonzero a (each edge inside a half contributes two degrees, and cross-edges cancel), and \(\widehat D(0)=432\). Thus
\[
\sum_{a\ne0}\delta_a(-1)^{a(x)}=16D(x)-108.
\]
When \(\lambda\ne0\), add \(8(1-2c)\) to \(\delta_\lambda\), calling the result \(\delta'\); if \(\lambda=0\) use \(\delta'=\delta\). The displayed Walsh sum of \(\delta'\) is constant modulo 32, since the added term cancels the change of the affine parity bit. Therefore all \(\sum_{a:a(x)=1}\delta'_a\) are divisible by 16. As before \(u'=u+8\,1_\lambda\) (or u when \(\lambda=0\)) is 16-divisible. The two multisets \((u'\pm\delta')/2\) are then 8-divisible. The correction only added eight repetitions of one column to one of the two sides. Removing them preserves 8-divisibility. Consequently **each uncorrected half-excess multiset \((y_{a,0})_a\), \((y_{a,1})_a\) is 8-divisible on its own**, with the two halves labeled relative to any fixed vertex x. Their lengths are
\[
8D(x)-18,\qquad90-8D(x).
\]
In particular \(4\le D(x)\le8\): the Walsh bound from \(\sum u=72\) initially gives \(3\le D\le11\), and the tails require lengths 6,18,10,2, all impossible for nonempty 8-divisible multisets. Length 18 would force a codeword of weight 16 by the mean, leaving a forbidden 4-divisible length-two section. Length 10 could have only weights 0 and 8, whose mean would require zero weight with fraction \(3/8\).

## A 216-error assignment needs a half with at least 60 errors

This is stricter than the earlier [56-error variance condition](https://github.com/eliottcassidy2000/translations/commit/d99ef18978c41506a37a2406b10864dfeb8c4806). Suppose every half had at most 58 errors, so every multiplicity \(y_{a,j}\le3\).

We need two short multiset exclusions. For an 8-divisible multiset of length \(N=22\) or 26, a uniform binary linear functional has weight W with mean \(N/2\), takes values divisible by 8, and has \(\Pr(W=0)\ge1/64\). Since \((W-8)(W-16)\ge0\) on all these possible weights and equals 128 at zero, its variance is at least \( (N/2-8)(16-N/2)+2=17\) in both cases. The variance is \(\frac14\sum_a y_a^2\), since distinct nonzero binary columns give pairwise independent bits and equal columns contribute together. Thus \(\sum_a y_a^2\ge68\). In length 22 this already contradicts \(y_a\le3\), which gives \(\sum_a y_a^2\le66\).

In length 26, an additional parity test rules out cap three. The odd-multiplicity support of an 8-divisible multiset of even total size in \(\mathbb F_2^6\) is orthogonal to every Boolean polynomial of degree at most three. Indeed the count in the intersection of up to three linear halfspaces is even by expanding products by inclusion–exclusion of XOR weights and dividing by \(2^{t-1}\); the constant count is also even. The dual of RM(3,6) is RM(2,6) (monomials of total product degree below six have even point sum, and dimensions add to 64), whose nonzero weight is at least 16 by the elementary Reed–Muller minimum-weight argument. If there are at least 16 odd columns, the ten remaining copies can increase \(\sum_a\binom{y_a}{2}\) by at most \(3/2\) per copy, under cap three. This is at most 15, contradicting \((68-26)/2=21\). If there are no odd columns, cap three implies all nonzero multiplicities equal two, which instead gives 13. Therefore the length-26 case is impossible as well.

By the two-side length formula, degrees 5 and 8 would force lengths 22 and 26 respectively. Under the cap on half errors the only allowed degrees are now \(4,6,7\). If parity is constant even their mean is at most 6; if constant odd the mean is 7; if nonconstant at most \((6+7)/2=6.5\). All contradict the required mean \(432/64=6.75\). Thus at least one half must have ≥60 errors. The unrestricted total bracket **216–224 stays open**.
