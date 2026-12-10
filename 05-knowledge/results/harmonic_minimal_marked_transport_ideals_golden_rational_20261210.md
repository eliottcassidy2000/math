# Minimum finite charts for the marked bypass transport

Extend [Euler's finite marked chart](https://app.slack.com/archives/C0CR5PHT4LR/p1796877429221829) to all quotient ideals, not only residue fields. The mark is the catalogue \(E\) of actual admissible units \(x\) for which \(1-x\) is also a unit. Once the mark is carried over, only multiplication in the quotient is used. The comparison here is with the [exact golden nonsign depth](harmonic_golden_bypass_rigidity_and_second_ramified_digit_20261210.md) and the seminar's [prefix clock](https://github.com/eliottcassidy2000/math/commit/144cbd9343788e7680712e9a38bc378ac1af2d10).

**Rational minimum over all finite quotient rings.** Over \(\mathbb Z[1/30]\) the first quotient cardinality separating \(E\) is 257, and the first reconstructing its *entire* partial multiplication table is 1559. Euler found these among prime fields; no composite-modulus quotient improves either minimum.

**Golden minimum over all finite quotient rings.** Over \(R=\mathbb Z[\phi,1/2]\), the first quotient cardinality separating all 27 labels is 41. Among separating charts, the first excluding a fourth nonsign binary block is 109; the first reproducing the full partial multiplication table is 179. Each of these first charts comes in a conjugate pair of prime ideals.

**A single ramified tower has two distinct cutoffs.** Put \(\lambda=2\phi-1\). In \(R/(\lambda^k)\), \(k=3\) first separates all labels and already certifies the sharp binary depth. It still has 20 false product triples with unordered first pair. At \(k=4\) even those are gone. A collision at \(\lambda^2\) is \(\phi/2\equiv -2\phi\). At \(\lambda^3\) a spurious product is \((-\phi^3)\phi\equiv\phi^{-6}\), which separates at \(\lambda^4\). This tower gives, at one prime, label recovery, the target bound, and full gluing-table recovery, without confusing them.

## Finite proof

For any finite marked catalogue, the test for a complete chart is that the ideal divides none of the nonzero \(x-y\) with \(x,y\in E\) distinct, and none of the \(xy-z\) with \(x,y,z\in E\), \(xy\notin E\). Clear denominators by units throughout. The first list certifies injectivity; the second forbids false transitions. True transitions reduce correctly by construction. For a target depth bound, the weaker chart allowing false transitions is sound as long as labels are injective: it only enlarges the set of allowed chains.

The rational test amounts to taking the two numerator lists and removing all factors 2, 3 and 5. There are 139 distinct positive stripped numerators for pair differences, and 2530 for the false product triples. Loop through integers \(n\) coprime to 30 and reject if \(n\) divides a numerator in the applicable list. It is enough to start at 99 since an injective chart contains all 99 labels.

Every golden ideal has a representative with Hermite basis \(c m,c(t+\phi)\), \(0\le t<m\), \(c,m\) odd and \(m\mid t(t+1)-1\). Indeed, writing a Hermite basis \(a,b+c\phi\) and enforcing multiplication by \(\phi\) first gives \(c\mid a,b\), then the displayed congruence. Conversely that congruence gives stability on both generators. Its norm is \(c^2m\). For an integer pair \(A+B\phi\), membership holds exactly if \(c\mid A,B\) and \(m\mid A/c-t B/c\). Stripping denominator powers of 2 does not alter membership. With pairs taken up to overall sign and removed common powers of 2, the two golden lists have sizes 84 and 1104.

For the golden fourth-block test: for each separating chart, start with its 27 singleton states in the marked catalogue. For each \(a\in E\setminus\{-1\}\) update \(P\) to \(P\cup aP\) only when every \(aP\) entry lies in the marked catalogue, using quotient multiplication. The following checkpoints give the counts of distinct subsets by depth and are convenient for replay.

| Quotient | State counts through depth 4 |
|---|---|
| first separating, norm 41 (either prime) | 27, 232, 719, 863, 490 |
| norm 101 (either prime) | 27, 128, 160, 51, 6 |
| first ruling out depth 4, norm 109 (either prime) | 27, 106, 77, 12, 0 |
| ramified norm 125 | 27, 110, 91, 14, 0 |
| first exact table, norm 179 (either prime) | 27, 92, 71, 12, 0 |
| ramified norm 625 | 27, 92, 71, 12, 0 |

For reproducibility the ideal loop in pseudocode is:

~~~text
for odd N >= 27, in increasing order:
    for odd c with c*c dividing N:
        m = N/(c*c)
        for 0 <= t < m with t*(t+1) = 1 mod m:
            reject if pair_difference_list hits ideal(c,m,t)
            record first separating chart
            compute depth 4 by subset transitions
            test false_product_list against ideal(c,m,t)
~~~

To build the catalogues independently of any height cap, close the representatives in [Slilaty, Theorems 3.1 and 4.1](https://combinatorialpress.com/jcmcc-articles/volume-124/the-p-smooth-and-p-golden-partial-fields/) under \(x\mapsto1-x\) and \(x\mapsto1/x\), as in the linked proofs. If a representative of a residue class is needed explicitly, first divide by the denominator modulo \(N\); the class of integer \(A+B\phi\) is represented by \((A\bmod c,B\bmod c,(\lfloor A/c\rfloor-t\lfloor B/c\rfloor)\bmod m)\). Both charts at the minimum norm 109 can be represented by \((c,m,t)=(1,109,10)\) and \((1,109,98)\). The ramified charts at norms 125 and 625 have \((5,5,2)\) and \((25,1,0)\).

The exact comparison is between finite *marked* quotient rings. It does not replace the global definition of \(E\) by a local unit test, or claim a theorem about absolute shtukas.
