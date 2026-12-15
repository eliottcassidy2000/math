# Named matching relaxation: what a first- or second-order register forgets

In the [F=U+S two-shore matching model](https://github.com/eliottcassidy2000/math/blob/761dcd18071dcf0cdeb1c4809dc62b4a56c10f93/research/fus-two-shore-matching-nine-clock-joint-law.md), the [shore clock](https://github.com/eliottcassidy2000/abstract-structures/blob/a4abfaf19012d7bbdc33000bb6541bc3ff64d243/marked-matching-walk/two-shore-exact-relaxation-spectrum.md) preserves the first relaxation rate. It also preserves the slowest new mode at each accessible order, but already at order two there is a distinct *partner* mode that it does not see. This follows directly from switch counting, independently of the known complete matching-graph spectrum in [Diaconis–Holmes](https://www.maths.tcd.ie/EMIS/journals/EJP-ECP/article/view/105/0.html).

## A filtration by named pairs

On perfect matchings of 2m symbols write I_A for the indicator that all r pairs of a prescribed partial matching A occur. Let V_r be their span. V_(r−1) is contained in V_r: choose one unpaired label and sum all its possible completions to an r-pair partial matching. Use the unnormalized graph Laplacian L for the single re-pairing switch.

A direct count gives
```
L I_A = r(2m−r) I_A − sum_{e in A} I_(A−e)
        − sum_{two pairs in A, two alternatives} I_(A with those pairs switched).
```
Indeed, when all required pairs occur, 2r(m−r)+2 binom(r,2) neighbors destroy the event. If just one required pair is missing, exactly one switch creates it while retaining the others. If two are missing, a single switch can create both precisely if the current matching carries the other pairing of their four endpoints. More missing pairs cannot be repaired by one switch. These cases prove the identity on every matching.

Consequently, on V_r/V_(r−1) the operator is a quotient of a direct sum, one block per marked 2r-set of endpoints, of
```
r(2m−r) I − Adj(flip graph on the marked 2r endpoints).
```
The spectrum of a quotient of an intertwining self-adjoint operator is contained in its spectrum (the kernel has an invariant orthogonal complement). Since the local graph degree is r(r−1), every genuinely new eigenvalue at order r is at least r(2m+1−2r).

This minimum is attained for r≤floor(m/2). Sum the markers over all pairings of one fixed 2r-set W. The result is the indicator that W is fully matched inside (the internal pair count k in W equals r), and the local block's constant direction gives exactly the proposed eigenvalue modulo V_(r−1). To see it survives, average all lower-order signals over permutations within W and its complement. The orbit sum of a partial marker with a internal W-pairs, b internal complement-pairs and c cross-pairs is, up to a fixed factor, binom(k,a) binom(m−2r+k,b) binom(2r−2k,c): this just chooses appropriate existing pairs from the full matching. Thus the average is polynomial of degree at most a+b+c≤r−1. All k=0,…,r are attainable when the complement has ≥2r labels, and the fully-inside indicator on this full set is not a polynomial of degree ≤r−1. In particular at every degree visible to the balanced shore clock it achieves the slowest possible new rate. The matching retains other modes even though the quotient preserves those thresholds.

## The exact order-two partner mode

On a marked four-label set write J for the sum of the three possible pairings' indicators. Let E be the sum of its six individual pair indicators, μ=2m−1, and write bars for expectations. The cylinder identity yields
```
L J = (4m−6) J − E.
```
Thus J−bar(J)−(E−bar(E))/(2m−5) is a pure eigenfunction of rate 4m−6, nonzero for m≥4. It sees a closed four-label block, not its pairing.

For two different pairings A,B on those four labels let D=I_A−I_B and P be the difference of the two corresponding sums of individual pair indicators. Then
```
L D = (4m−3) D − P.
```
The pure signal D−P/(2m−2) is a full-graph eigenfunction of rate **4m−3**, orthogonal to all one-pair signals. It is nonzero already at m=3: choose a matching carrying exactly one of A's pairs and neither of B's, so D=0 but P=1. For m=3 the symmetric new signal vanishes because the four-set can contain only one or two pairs, and J is affine in E. Thus at nine-clock size the discrete-time partner factor is 1−9/6=−1/2, while the shore factor is +1/6. In a lazy half-step walk the factors are 1/4 and 7/12. These are two mathematically different notions of relaxation: the discrete-time sign makes the omitted partner mode alternate and decay more slowly in absolute value than the observed shore mode at m=3. This is not a claim about an unmarked sphere or about arithmetic equidistribution.

Archive contrasts: [minimum invisible hexagon](https://github.com/eliottcassidy2000/math/blob/17b076fe9af6d3671fd7ce07fd166a0f82ad17a1/research/paley-nine-degree-and-all-seam-overlap-minimal-trade.md) shows that listed pair footprints need not determine partners; [same-overlap different-gluing](https://github.com/eliottcassidy2000/math/blob/53c7f61e1c7c1abadbe5c55fdb1996cb8ad42b00/research/paley-nine-conditioned-petersen-seam-divisor-box.md) distinguishes a band's common trees from its edge count; [Golay versus integral repair](https://github.com/eliottcassidy2000/math/blob/31626563a33f491ffa4c383217fd98d5efa28eab/research/petersen-two-golay-marks-nine-integral-orthogonality.md) likewise separates preserving a chosen report from preserving the higher comparison.
