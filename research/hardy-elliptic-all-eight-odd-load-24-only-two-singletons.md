# All-eight 26-lane banks: only one odd-load-24 histogram survives

Work in [the remaining all-eight profile](https://github.com/eliottcassidy2000/math/blob/68cdeac5541107e97ff8d266d5a46ad871a2598a/research/gauss-elliptic-five-erasure-only-all-eight-at-26.md): nine independent named rows of weight eight, 26 distinct nonzero columns, outside distance at least six for each named row. Use [Cauchy’s load-four cap](https://github.com/eliottcassidy2000/math/blob/f54cdeb36bfc61fdb718968a548c58c246e6077a/research/cauchy-elliptic-five-erasure-26-all-eight-no-five-load.md). A lane of load \(j\) belongs to exactly \(j\) named rows.

**Claim.** If the XOR of all nine rows has weight 24, then the only histogram still possible is **two singleton lanes, two pair lanes, and 22 triple lanes**. In particular, a bank with at least three singleton lanes has all-row XOR weight at most 22, using [Erdős’s all-odd exclusion](https://github.com/eliottcassidy2000/math/blob/94782832cef4728345b9690cb95bf61a9ce531c7/research/erdos-elliptic-five-erasure-all-eight-odd-load-split-triple.md).

## Reduce the load histograms

Write \(n_j\) for the number of load-\(j\) columns. Then \(n_1+n_3=24\), \(n_2+n_4=2\), and the incidence total is 72. These give exactly
\[
(n_1,n_2,n_3,n_4)=(2,2,22,0),\ (3,1,21,1),\ (4,0,20,2).
\]
For name \(i\), let \(\delta_i=\sum_{j\ne i}(2-|R_i\cap R_j|)\). All deficits are nonnegative, and on an eight-row
\[
\delta_i=2s_i+p_i-q_i,
\]
where \(s_i,p_i,q_i\) are the numbers of singleton, pair and quadruple lanes in the row. This is the difference between 16 and the total shared incidences of the row. In the last histogram all pairs are saturated (sum of deficits zero), so each of the four singleton owners must belong to both quadruple lanes. The two quadruple lanes would be identical, impossible.

## Exclude the middle histogram by a named XOR

Let \(A\) be the three singleton owners, \(Q\) the quadruple lane, \(P\) the pair lane, and put \(q=|Q\cap A|,p=|P\cap A|\). Here the total deficit is four; the sum over \(A\) is \(6+p-q\), hence \(q\ge2\) and \(p\le q-2\). Write \(v\) for the XOR of the six rows outside \(A\). This is a nonzero codeword distinct from every named row. The full code is even and has minimum weight at least eight: every nonzero combination is tested outside some named row, and a weight-six word would have to be disjoint from every named row other than perhaps itself, forcing zero or duplicate columns. When \(v\) weighs eight, its intersection with every named row is at most two.

- **\(q=2,p=0\).** The deficits on \(A\) are \(1,1,2\), with all other deficits zero. Therefore the two \(A\)-owners in \(Q\) overlap twice, and the other two pairs of \(A\) overlap once each. Removing \(Q\) leaves three pair incidences among \(A\) in the triple columns. Let \(z\) be the number of triples wholly in \(A\); then \(z\in\{0,1\}\). The incidence of \(A\) with the triple columns is 19, so the number of triples of odd \(A\)-load is \(13+4z\). Neither \(P\) nor \(Q\) contributes to \(v\), so \(\mathrm{wt}(v)=8-4z\). This forces \(z=0\) and three triples with exactly two owners. For any row outside \(A\), let \(q_i,p_i\) mark its membership in \(Q,P\), and \(x_i\) count its triples containing two owners. This row meets the owners six times, so \(|v\cap R_i|=2+q_i-p_i+2x_i\). Some \(x_i>0\), making this intersection at least three, a contradiction.
- **\(q=3,p=1\).** The defects on \(A\) are \(2,1,1\), with all other deficits zero. After removing \(Q\), exactly one owner-pair incidence remains in the triples. Triple incidence of \(A\) is 17, so 15 triples have odd \(A\)-load. Both \(P,Q\) contribute one to \(v\), making its weight \(21-15+2=8\). The one nonowner in \(Q\) meets the owners six times of which three are on \(Q\); writing \(p_i\) for its pair-lane membership, its overlap with \(v\) is at least \(5+p_i\), impossible.
- **\(q=3,p=0\).** The deficits on \(A\) are \(1,1,1\) and one other name has deficit one. The unit-deficit edges are a matching on those four names (an overlap-zero edge would give endpoint deficit at least two). Thus exactly one pair inside \(A\) is deficient. After subtracting \(Q\), the triples supply two owner-pair incidences, so no triple contains all three owners. There are 18 owner/triple incidences and 14 odd-owner triples. Only \(Q\) contributes among even-load columns, hence \(\mathrm{wt}(v)=21-14+1=8\). The nonowner in \(Q\) has at most six owner incidences, three on \(Q\), so it lies in at least \(4-p_i\) triples of even owner-load, in addition to \(Q\) itself. This again exceeds two.

This short derivation rules out the two histograms, not the remaining odd-load-24 profile by itself. The separate [complete residual census](https://github.com/eliottcassidy2000/math/blob/134a1d99fad558d0c9670a22b6f23b9744a8b8fc/research/gauss-elliptic-five-erasures-exact-twenty-seven-lanes.md) rules out 26 without needing this filter. The calculation keeps the shallow named incidence pattern and the weight of one joint XOR, rather than only the overall incidence count. It is a finite trace-bank obstruction, not a rank or BSD result.
