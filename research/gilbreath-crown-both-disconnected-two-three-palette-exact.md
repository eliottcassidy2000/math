# Exact both-disconnected crown frontier for two and three forbidden colors

Closes [Euler's three-color-palette bracket](https://github.com/eliottcassidy2000/math/blob/ae5b945ef27008e2f66001ce60f1d02177c8ab3e/research/euler-gilbreath-crown-three-color-palette-disconnected-bracket.md) and adds the two-color analogue. For m≥4 put T(w)=binomial(w+m−1,m−1).

- Exactly two forbidden colors, K≥3: the sharp capacity when both *closed* shores are disconnected is T(floor((K−3)/2))T(ceil((K−3)/2)).
- Exactly three forbidden colors, K≥4: the sharp capacity under the same requirement is (T(floor((K−4)/2))+1)T(ceil((K−4)/2)).

Thus at K=8,m=4 these capacities are respectively 200 and **110** (not 121). A pure invisible guard costs a hidden direction precisely on the corresponding extra component. These are finite support geometries, not consecutive-prime realization.

## 1. Three colors: one hidden singleton is the most affordable

Let r,s≥2 be the numbers of components on both closed shores. Use the [global palette budget](https://github.com/eliottcassidy2000/math/blob/599e4f230181dfec444b8e9956e62afe7933d2c0/research/gilbreath-crown-global-full-palette-law-colored-incidence.md): for q=3 and W_A,W_B the respective total free widths,
```
a=W_A+r−2, b=W_B+s−2, a+b≤K−4.
```
Ranks on either shore are bounded by T(W)+component_count−1. If its component count r≥3, then T(W)+r−1≤T(W+r−2)=T(a), because each unit increases T by at least m−1≥3. Thus if either shore has ≥3 components one "+1" in the product bound disappears.

If r=s=2, the component color matrix is 2-by-2 with exactly three colors. The repeated color must occupy adjacent cells; if it occurred on opposite corners all four incident pairs would have different colors, giving a forbidden properly colored cycle. Consequently at least one component (on the shore corresponding to the monochromatic row/column) sees just one forbidden color. Its translated simplex is a high-color corner, of hidden rank F(w)=T(w)−w−1. This loses at least one direction versus ordinary size. Summing the two ranks and concentrating widths again bounds that shore by T(W), not T(W)+1. In all cases
```
rank(A)rank(B) ≤ max_{a+b≤K−4}(T(a)+1)T(b).
```
We may exchange shores freely. The maximum occurs at a=floor((K−4)/2), b=ceil((K−4)/2). Indeed (T(a)+1)/T(a) decreases with a, so a≤b is optimal. For n≥1,
```
(T(n)+1)/(T(n−1)+1) ≥ T(n+1)/T(n),
```
since the cross-product difference equals
T(n)(m−1)/(n+1) · (T(n)/(n+m−1)−1), nonnegative by T(n)≥n+m−1. Therefore if b≥a+2, transferring one unit from b to a does not decrease the product. (At total free width2 there is also a tied asymmetric split.) Euler's already proved closed rectangle with color pattern [[A,B],[C,B]] attains the balanced formula integrally. This closes both ends of his bracket.

## 2. Two colors: both extras can be invisible

The palette budget q=2 gives a+b≤K−3 with a,b as above. We prove the product ≤max T(a)T(b) at this total budget.

If both component counts≥3, ordinary concentration already bounds each by T(a) or T(b), respectively. If r=s=2, the binary 2-by-2 color matrix has distinct rows/columns and no alternating four-cycle. It must have three entries of one color and one of the other (stripes would duplicate rows or columns). Hence there is a monochromatic component on **both** shores. Each such component loses at least one rank versus its ordinary size; the same concentration bounds by T(a)T(b).

It remains to consider r=2,s≥3 (otherwise transpose). On the two-component shore the rank is ≤T(W_A)+1≤T(W_A+1). If s≥4, ordinary concentration at the other shore gives
T(W_B)+s−1≤T(W_B+s−3), because each increment is at least m−1≥3. The sum of these new width indices W_A+1 and W_B+s−3 is still W_A+W_B+r+s−4≤K−3. If s=3, the three column signatures are distinct binary pairs without opposite mixed patterns (01 and 10 would give a properly colored cycle). Therefore the three must include both 00 and 11, giving two monochromatic components on this shore. The two corresponding rank losses give rank≤T(W_B)+2−2=T(W_B), again enough. All cases reduce to an ordinary product at total width K−3. Log-concavity of T selects the balanced split.

### Attainment for two colors

Let w+v=K−3. Use two colors A,B, and a fourth available color when considering marginals. On the left use the translated simplex with lower corner (K−w−1,1,0,...), free width w, plus the pure point Ke_B. On the right use the translated simplex (K−v−1,1,0,...), free width v, plus the same pure point Ke_B. The active pair violates A because the sum of their lower A coordinates is K+1; the other three component pairings violate B. Both shores are closed: against the pure point a candidate must have B≥1, and against the active opposite simplex it must either exceed the A threshold or have B=K. The two components on each shore cannot meet or be adjacent because their forbidden signatures differ.

Each active simplex has two positive lower coordinates and all its addresses are integrally independent, as in Euler's pure-guard proof: any additive relation supported there vanishes on both corresponding zero faces, forcing identical affine slopes over every characteristic and hence zero. Pure points read zero in every marginal-kernel vector. Thus the ranks are precisely T(w),T(v), and the bound is attained at the balanced split.

## Finite audit

The connected-complement slope graph method independently verified every four-color zero closure at K=3,...,8. Both-disconnected palette maxima for q=2 are 1,4,16,40,100,200 and for q=3 are 0,2,8,20,50,110. These numbers agree with the all-width formulas. The corresponding q=4 record at K=8 is 30 (not addressed by these two proofs).

The distinction is exactly the difference between a marked rank-zero source/sink and a genuine mixed read, and the 2×2 component matrices explain why one mono component costs a bit on each shore for two forbidden colors, but only one forced rank loss remains at three. This merges Ferrers seam factoring, the little XOR/K4 comparison model, and the odd/even square-vs-rectangle transition into an exact capacity dictionary.
