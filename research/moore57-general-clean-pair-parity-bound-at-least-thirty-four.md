# Clean-pair parity removes 33 mixed links in the balanced Moore chart

**Conditional result:** every marking by balanced halves of the rooted leaves in a degree-57 Moore graph has at least **34** mixed matchings. With no clean branch, [the stronger bound is 35](https://github.com/eliottcassidy2000/math/blob/bf248a5ddc07e057307e45f54a40d0fceacb4072/research/moore57-balanced-halves-no-clean-branch-at-least-35.md). This is not a resolution of existence.

We generalize the [41-clean parity veto](https://github.com/eliottcassidy2000/abstract-structures/blob/8059e72c914b35a89cc996ed364487c309019eca/abstract-concepts/moore57-balanced-halves-32-seam-clean-compression-veto.md): there is no need to know the defect graph or first find a special four-valent star.

## Every pair is uniformly separated from saturation

Use c clean branches (branches touching no mixed link), t=57−c affected branches, and the leaf operator B on the separately centered branch spaces. It satisfies B²+B=56I. For any two distinct affected branches k,l, each of the c routes through clean branches carries its balanced sign line to the other line with sign ±1. The sum of these c signs has magnitude at most 56−c, since all 56 route correlations sum to zero and the remaining ones have magnitude at most one.

Suppose c≥28 and equality holds. Orient the endpoint words s_k,s_l so all remaining routes (including the direct route) carry positive sign; equality forces them to carry the actual word by the unit-vector equality case. Put w=(s_k,−s_l) on the two affected branches and zero elsewhere. The vector z=(B+I)w vanishes on the affected branches, by sign preservation of the direct route and all two-step routes with affected middle. On the clean branches it is zero or ±2 times their sign word. Exactly 28 clean-route signs must be negative: their sum is −(56−c), so their count is (c+56−c)/2. Consequently the clean compression kills z/2 (because Bz=56w), and z/2 reduces mod 2 to a binary word of weight 28. The clean compression reduces to J+I. For even c its kernel is zero, and for odd c its nonzero kernel word has weight c, which is odd. Both contradict weight 28. The parity of the sign sum is c, so its improved absolute bound is 54−c. For c<28 the trivial bound c is already no worse.

## Sharpened star-degree count

Let M=min(c,54−c). If a star has d mixed neighbors, its projected equation through every clean branch gives a nonzero dependence of the d clean sign columns. To see this, apply the adjoint of the projected equation to one vector detecting any nonzero incoming leakage block. The Gram matrix of these columns has c on its diagonal and all off-diagonal entries of magnitude at most M. At the largest absolute coefficient of a nonzero kernel vector it follows that c≤(d−1)M. Here t≥9 already follows from the ordinary star bound, so M>0.

If there are at most 33 mixed links, combine the improved degree bound d≥1+ceil(c/M) with [the handshake constraint 9t≤8E](moore57-clean-anchor-forbids-isolated-defect-cycles.md). These leave just t=21 or 22. Both have minimum degree three. Since 4t>66, a cubic star must occur, but [a cubic star cannot coexist with more than 28 clean branches](moore57-thirty-mixed-links-cannot-have-clean-branch.md#cubic-star-cannot-have-more-than-28-clean-branches).

Independent arithmetic replay:

~~~js
const possible=[];
for (let t=9;t<=56;t++) {
 const c=57-t, M=Math.min(c,54-c), d=1+Math.ceil(c/M);
 if (d<=t-1 && Math.max(Math.ceil(t*d/2),Math.ceil(9*t/8))<=33)
   possible.push(t);
}
if (String(possible)!=="21,22") throw Error(possible);
~~~

At 34 the same test, including the cubic exclusion, leaves t=17 (four-regular) and t=30 (degree-two vertices constrained by a small excess). Neither profile is known to occur. The separate [32-link structural census](moore57-balanced-32-link-boundary-two-defect-shapes.md) describes what survives the weaker twin test, not what survives this parity argument.
