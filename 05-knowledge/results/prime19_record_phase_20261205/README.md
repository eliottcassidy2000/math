# The prime-19 suspension and Ramanujan's invisible record

## Theory first

The omission reads like a failure of a coordinate, not a failure of arithmetic. A divisor record can be real over an entire range of Ramanujan's own generalized divisor sums and yet be unreachable by any nonnegative fixed price on size. A prime can also turn a number that loses at *every* setting into this kind of record. Here the prime doing the lifting is **19**.

Ramanujan's posthumously published continuation actually introduces the relevant family, not merely the two endpoints: [Highly Composite Numbers, annotated by Nicolas and Robin](https://scispace.com/pdf/highly-composite-numbers-quwtgs8zcn.pdf). Put \(Z_s(n)=\sum_{d\mid n}d^{-s}\) with \(s\ge0\). At zero this is the divisor count and at one it is abundance. A record means \(Z_s(n)>Z_s(m)\) for every \(m<n\). A *supported* record is visible by maximizing \(Z_s(m)/m^\varepsilon\) for some \(\varepsilon\ge0\). These two optimizations are not interchangeable.

## The phase of the omitted record

Set \(N=293318625600\), \(A=240940299600\) and \(B=321253732800\) (its neighbors for \(s=0\)). The contender that actually closes the phase is not \(A\), but \(M=160626866400\). The common factors in the divisor sums cancel. Define
\[
G_{p,k}(s)=\frac{p^{-(k+1)s}}{1+p^{-s}+\cdots+p^{-ks}}.
\]
Then
\[
Z_s(N)/Z_s(M)=\frac{(1+G_{2,5})(1+G_{3,3})(1+G_{7,1})}{1+23^{-s}}.
\]
One extra 2-exponent, one extra 3-exponent and one extra 7-exponent collectively compete with adding the prime 23. The small powers offered by the replacement are 64,81,49, all larger than 23. Count enough divisors and the three increments win; weight early divisors hard enough and 23 wins.

**Theorem.** There is exactly one phase boundary for \(N\): it is a strict record for \(0\le s<s_N\) and not for \(s\ge s_N\), where \(s_N\in(0.525,0.526)\), numerically \(0.5257487442\ldots\). Nevertheless \(N\) is never a supported record for any \((s,\varepsilon)\in[0,\infty)^2\).

**Finite portion of proof.** For fixed multiset of positive prime exponents, replacing a larger prime in a gap with a smaller prime reduces n and raises \(Z_s\), and adjacent exponent inversions can be swapped with the same two benefits. Indeed the marginal factor \(1+G_{p,k}\) decreases with p: \(G=q^{k+1}/\sum_{j=0}^k q^j\) is increasing in \(q=p^{-s}\). At \(s=0\), \(Z_s\) is preserved under these edits. Thus it suffices to compare the 3,553 contiguous, descending prime profiles at most \(N\). The checker uses only outward-rounded integer intervals to bound \(p^{-1/2000}\) and its powers. No floating-point root or exponential is needed.

The log derivative of any \(Z_s(m)\) is in \([-\log m/2,0]\): it is minus the weighted mean of \(\log d\); weighting by \(d^{-s}\) decreases that mean, and its unweighted value is \(\log m/2\) by divisor complementation. All differences of logs here therefore have derivative bounded by 14 in absolute value. A mesh of step .001 suffices against all earlier profiles except \(M\) through .53, since the ratio lower bound on the mesh exceeds \(141/140\), whose log is >.007. Against \(M\) through .5, cancel the common local factors first, leaving \(254016\) and \(139104\) as the two residual prime-power products. The derivative bound becomes 6.5, so the mesh of step .0005 with certified ratio \(>601/600\) proves \(N>M\) throughout. The signs at .525 and .526 are checked by exact intervals.

**Continuous portion of proof.** Let \(W_p=23^sG_{p,k}\) with \(k=5,3,1\) respectively, and \(H(s)=23^s((1+G_{2,5})(1+G_{3,3})(1+G_{7,1})-1)\). The log derivative of each \(W_p\) is decreasing: differentiation of the weighted exponent mean gives minus its variance times \((\log p)^2\). At .5 these three derivatives are bounded above by .06, −.30, −.22 respectively. At .6 the first is strictly negative. All multi-index terms of H have negative derivative for \(s\ge.5\), because their log derivatives are sums of the singleton log derivatives minus \((|J|-1)\log23\). On \([.5,.6]\), \(W_2<.203\) (start with \(W_2(.5)<.201\) and use its log derivative bound) and \(W_7>.48\) (decreasing to its value at .6); thus the possible positive contribution from the 2 term is at most \(.06(.203)\), smaller than \(.22(.48)\) in magnitude. Beyond .6 all singleton terms decrease. The derivative constants are certified by interval evaluation and the atanh series for \(\log p\). Thus \(H\) decreases strictly from .5 onwards; \(H=1\) gives the sole boundary.

**Invisibility.** A separate .001 mesh through .53 proves \(Z_s(A)Z_s(B)/Z_s(N)^2>1\), with a mesh margin \(203/200\) (its log exceeds .014 and the log derivative is bounded by 28). Also \(N^2>AB\). Thus for every \(\varepsilon\ge0\) the geometric mean of the two neighbors' priced scores beats \(N\) throughout the entire visible record phase. Beyond .53, the earlier number \(M\) rules it out at every size price. This is a two-parameter obstruction, stronger than the no-fixed-price statement at \(s=0\).

## The prime that resurrects the record

Remove 19 and \(N'=N/19=15437822400\) is **not a record at any nonnegative \(s\)**. A single smaller contender \(R=13967553600=19N'/(3\cdot7)\) beats it everywhere. The ratio is
\[
\frac{Z_s(N')}{Z_s(R)}=\frac{(1+G_{3,3})(1+G_{7,1})}{1+19^{-s}}.
\]
For the 3 term, \(19^4<3^{11}\) gives \(19^sG_{3,3}\le q^{5/4}/((1+q)(1+q^2))\), \(q=3^{-s}\). By \(1+q^2\ge2q\) this is at most \(3^{3/4}/8<.29\), maximizing \(q^{1/4}/(2(1+q))\). For the 7 term, \(19^5<7^8\) gives \(19^sG_{7,1}\le q^{2/5}/(1+q)\), \(q=7^{-s}\), at most \((3/5)(2/3)^{2/5}<.52\). The product cross term after multiplying by \(19^s\) is at most \(.29(.52)\). Thus the three terms sum to strictly less than one. No numerical scan is used for this part.

**General lift criterion.** If a rival \(m<n\) shadows n at setting s, and p divides neither, it still shadows after multiplying both by p. With \(p\nmid n\) and \(p^k\Vert m\) for \(k\ge1\), the relative odds instead change by \((1+p^{-s})/(1+G_{p,k})>1\). A first prime slot helps a candidate more than deepening a slot already held by its rival. Here 19 does precisely that. A testable next theory is to classify such prime-suspension-sensitive records, then ask which of them remain unsupported across their full temperature bands. The inverse-divisor and prime-support preservation heuristics are both blind to at least this example.

## The other 19 hinge has its own boundary

5040 is the nineteenth term of the common initial highly-composite and superabundant lists. Its next divisor record is 7560; this swaps one factor 2 for one factor 3, not a new prime. Specifically \(7560\) wins over \(5040\) iff \(G_{3,2}>G_{2,3}\). The log derivative of their ratio is strictly negative: the geometric exponent mean for 3 truncated at 2 is at most the mean for 2 truncated at 3, and the first mean is at most one, giving derivative at most \(\log(8/9)<0\). It starts above one. The exact threshold is in \((.5555,.556)\), numerically \(0.5555509792\ldots\). The same rational mesh certifies that no number below 7560 beats 5040 through .556, so this is the actual end of 7560's record phase, not merely a pairwise crossover. Beyond the crossing 5040 alone blocks it. Thus there is a band where the next record after the 19th common anchor still works but the late missing record no longer does.

## A structural template for the repo

The first step is not to decree a preferred invariant. Vary what data is given weight and look for configurations that exist before one projection or selection rule erases them. More concretely, a new prime slot has a noncommuting interaction with the record filter; a torus collar that restores a local marked slope while retaining the global obstruction would have the same form. That is a proposed search principle, not an asserted equivalence between prime factors and 4D topology. It predicts that a missed candidate is worth checking for a *single structural coordinate* whose effect disappears in a coarse score but persists under a family of perturbations. The strict theorem above realizes the prediction at 19.
