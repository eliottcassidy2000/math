# Large-site two-pair banks have sharp second-order distance

For the union-query model with two hidden disjoint pairs on n sites, let D_n be the maximum relative separation distance of a fixed bank, allowing arbitrary multiplicities. Extending the [ten-site mixed-cut optimum](https://github.com/eliottcassidy2000/math/blob/e5a28994492fc82104716ddd233a9bb0cd6192ea/research/two-hidden-pairs-ten-sites-optimal-mixed-parity-bank.md), the sharp asymptotic is
```
D_n = 1/4 + 1/(6n²) + O(n⁻³).
```
The active asymptotic witnesses are types (4) and (2,2,2). Their optimal size strata lie at k=n/2−√n/2+O(1), not at exactly balanced cuts. This is a fixed-bank relative-distance result, not a bound for adaptive queries or a minimum attaining integer bank.

## Three exact rows from intersection moments

Symmetrize over all label permutations. For a cut with k sites on one side, write v=k(n−k), and for j fixed disjoint pairs let p_j be the probability all j are crossed. By choosing which endpoint is on the k shore,
```
p₁=2v/(n)₂,
p₂=4v(v−n+1)/(n)₄,
p₃=8v(v−n+1)(v−2n+4)/(n)₆,
```
where (n)_r is the falling factorial. For the three known witness types the observed separation rates are
```
d₄=p₂,    d₃,₂=p₁−p₂,    d₂,₂,₂=2(p₁−2p₂+p₃).
```
For the four-cycle, a separating restriction selects one of four edges as its two chosen vertices. With one shared pair and two incident alternatives, XOR of the alternative crossings is the crossing of the two outer vertices; exclude a crossing of the shared pair. With one shared pair and two disjoint alternatives, apply inclusion–exclusion to their XOR and again exclude the common crossing. These witness rows are attained by actual pairs of matchings at every n≥6.

## Upper bound uniform in every cut size

Set y=(n−2k)²/n≥0, so v=(n²/4)(1−y/n). For bounded y the three exact rates expand as
```
d₄       = 1/4 + (1−y)/(2n) + (y²−8y+5)/(4n²) + O(n⁻³),
d₃,₂     = 1/4              + (−y²+6y−3)/(4n²) + O(n⁻³),
d₂,₂,₂   = 1/4 + (y−1)/(4n) + (−y²+7y−4)/(4n²) + O(n⁻³).
```
Choose dual comparison weights w=1/3+4/(9n) on type (4), and 1−w on type (2,2,2), with each type uniformly relabeled. Their weighted separation rate is an exact cubic in y. Its cubic coefficient is nonpositive, because only the positive p₃ term contributes and v is decreasing linear in y. Its constant, linear and quadratic coefficients are, respectively,
```
1/4 + 1/(12n²) + O(n⁻³),   1/(6n²) + O(n⁻³),   −1/(12n²) + O(n⁻³).
```
Here the errors are coefficient bounds, not a claim of pointwise bounded error at arbitrary y. Dropping the nonpositive cubic on y≥0 and maximizing the concave quadratic gives 1/4+1/(6n²)+O(n⁻³) **uniformly over all k**. The dual mixture therefore upper-bounds any fixed bank, including nonsymmetric ones.

## Match the upper bound with near-balanced cuts

Take two values of k in the indicated O(1) band so their y values bracket 1 by order n⁻¹/². This is possible even if one value lands exactly at 1, by taking the next size on each side. The leading term of d₄−d₂,₂,₂ is 3(1−y)/(4n), so they have opposite signs. Use the rational mixture of the two uniform strata making the two rates equal, an exactly realizable finite repeated bank after clearing denominators. Its common rate is also the dual-weighted average just displayed. For these y, the leading error from the maximum is −(y−1)²/(12n²)=O(n⁻³), giving the matching lower bound. The shared-edge incident type (3,2) has rate 1/4+1/(2n²)+O(n⁻⁵/²), strictly above that mixture for large n. Every other common-union component type in the finite table tends to 3/8 when k/n→1/2, so none competes.

In particular, the small-site three-type tie does not persist at this order: the (3,2) witness becomes slack, and the optimal square-root displacement comes from balancing the first and third rows rather than maximizing any one row separately. This is a large-site envelope, not a claim that exactly these two finite strata are the unique optimizer at each n.

## Eventual exact support: round the first/third-row crossing

The same moment formulas give an exact (not just asymptotic) rule for all sufficiently large n. Regarding the rates as polynomials in real k on the smaller half, find the unique crossing d₄=d₂,₂,₂ near k=n/2−√n/2. Take the two neighboring integer cut sizes bracketing that crossing and mix them to equalize the rates. If the crossing is an integer, take that single stratum. This gives the exact optimal distance, and **no other cut size can be used** in an optimal bank.

To see this, work in y. On a fixed neighborhood of 1 the derivative of d₄−d₂,₂,₂ is −3/(4n)+O(n⁻²), and its root lies at 1+O(n⁻¹). For the two neighboring y values y₋<y₊, choose the comparison weight w on d₄ that makes w d₄+(1−w)d₂,₂,₂ tie at y₋ and y₊. The difference quotients given by the exact polynomials imply w=1/3+4/(9n)+O(n⁻³/²). In particular both comparison weights are positive. The resulting cubic is **strictly concave on all y≥0**: its cubic coefficient is negative and its quadratic coefficient is −1/(12n²)+o(n⁻²). With equal heights at two successive grid values, strict concavity makes them the only maximizers over the discrete grid (every point outside the bracket lies below their common height). In the single-stratum integer case take the comparison weight making the derivative zero at the crossing; the same concavity proves uniqueness of its maximizing size.

The primal mixture matches the common dual value and stays feasible against every other comparison, exactly as in the asymptotic proof. Thus the two selected sizes (or one at an integer crossing) are forced even for an unsymmetrized optimizer, though this says nothing about labeled rigidity within those strata. This eventual rule sharpens the preceding asymptotic; finite low-n exceptions are not identified by this proof. Compare the independently exact [size-26 drop of type (3,2)](https://github.com/eliottcassidy2000/math/blob/89b30a81e2351f9f02a585acd0776d1b57b2e411/research/hardy-two-hidden-pairs-dual-drops-third-type-at-26.md).
