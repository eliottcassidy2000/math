# A fixed short jet has a sharp finite reversal gap

Build on [Gauss's one-long wild-jet reverse formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b81d3403ebfe69c7907513abff6008e4c2fe5bb3/sources/project03-exact-reverse-one-long-wild-jet.md). Fix the residue prime p, wild stride deficit a≥1, ramification index ρ, and short length M≥1; all the shorter branches have that common length as in the source. Let H be the longest grade and put W(t)=ρ(at+v_p(t!)). The forward minus reverse inclusion cost is **at most W(M−1)** for every H, and this is sharp: it is attained at H=p^b+M−1 for every sufficiently large b. Therefore the unbounded asymmetry with fixed p and stride in the source requires growing short length as well. The proof keeps the same marked local lattice, not just its isogeny class.

## Reduce the reverse computation to two finite registers

Write P for the least power of p with P≥M. Suppose H≥P, set I=P floor(H/P), h=H−I and V=v_p(I). A candidate spill of separation i and mark r is
```
cost/ρ = a i + v_p(r!) + v_p((i−1−r)!) + v_p(i),
r=M−1−j, i=n−j.
```
The spill i=I, r=M−1 exists since I≥M. It has cost W(I) because every low base-p digit of I−1 is p−1, so subtracting r<P causes no borrow. Because no spill can exceed W(i), this dominates all i<I, as well as the short-bank term. For i=I+x, 1≤x≤h, the admissible range is
```
max(0,M−1−h+x) ≤ r ≤ M−1.
```
Define A_h as the maximum of a x+v_p(r!)+v_p((x−1−r)!)+v_p(x) over these pairs with r<x, and B_h as the maximum of a x+v_p(r!)−v_p((r−x)!)+v_p(x) over the pairs with r≥x. An empty maximum is −∞. The exact reverse cost is
```
W(I) + ρ max(0,A_h,B_h−V).
```
Indeed v_p(I+x)=v_p(x). When r<x, (i−1−r)! sits to the right of I and its extra valuation is v_p((x−1−r)!). When r≥x, removing the factorial steps down from I removes the factor I and then the factors with valuations of 1,…,r−x. These are the only two cases. Thus the *difference* of the two directional costs uses just h and V, and on each fixed h it has at most one valuation breakpoint. The local cost itself is not encoded by h and V alone; the baseline W(I) still carries the integral height. The exact formula was compared against the original finite spill maximum on 36,909 instances (p=2,3,5,7, a=1,2,4, M≤16, H≤210).

## Sharp uniform ceiling

If h<M, the r<x case is empty, because r must be at least M−1−h+x. The baseline then bounds the gap by W(H)−W(I)=W(h)≤W(M−1), and for h=M−1 the finite maximum B_h−V is nonpositive once V is large enough. Then the upper bound is attained.

If h≥M, use the very top spill n=H, j=0. Since M−1≤h−1, subtracting M−1 from H−1 never borrows out of the low P-block. If P=p^k, this costs at most k−1 carries, hence the gap is at most ρ(k−1)≤W(M−1) (the M=1 case has gap zero). If H<P and the high part is nonempty, the identical top-spill bound applies with H−1 inside the low P-block. If there is no high part, the complete short jet already gives equality of the two directions. This covers all cases.

## Transfer and scope

The exact integer baseline versus the bounded discrepancy mirrors the [physical Pascal deficit shell](https://github.com/eliottcassidy2000/math/blob/5db185b5475acf303e13d673e0d98ad94822db51/research/gilbreath-prime2-deficit-shells-no-wrap-borrow-six-rank.md): the possible low subtraction is checked before a higher borrow is charged. A canonical digit section survives only after the carry mark is fixed, as in the [Witt digit-axis comparison](https://github.com/eliottcassidy2000/math/commit/518f8afb28069f3ecffbf4419556391aa6acd75d). For global gluing, the finite two-register cost law gives a precise test to compare against [height versus the local different](https://github.com/eliottcassidy2000/math/blob/29f26f3054a554244bf62fb62f892ceef814b5a4/research/heraclitus_moving_path_cut_different_versus_weil_height_20261212.md): keep W(I) in the marked lift and transport the reverse discount separately. This is still a local inclusion theorem, not an absolute shtuka construction or a global product inequality.
