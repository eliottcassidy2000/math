# Three arbitrary named packet-mask erasures are correctable, four are not

Conditional on the 90-site Moore-57 equality layout. Use the [two-margin LP](https://github.com/eliottcassidy2000/math/blob/381cdd5113d9e5b2263ea058cc75dfc84a0fdaef/research/moore57-support90-grid-margins-linear-program-unique.md), keep the 180 individual cross degrees, and erase the complete named masks of any three packets, split arbitrarily across signs. The true cross adjacency remains the unique nonnegative solution. Some four erasures defeat this LP even for binary alternatives.

Let one bank have k changed packets including e whose masks were erased. Individual cross degrees guarantee both signs of any change at each changed packet. For each of the k−e un-erased masks at least five actual cross edges decrease, by the five-anchor argument. Hence k−e≤50 by the same-sign edge bound. A bank with an un-erased changed packet needs at least five changed packets across from it.

The number of usable pairs for decreases centered opposite this bank is at most the function U(k,e) in the exact integer replay below. Its four subtractions count mutually disjoint forbidden pairs:
- Common support point: balance 5k incidences among 45 support sites to minimize repeated pairs.
- Adjacent packets within the bank: the marked k−e packets have same-sign degrees at least two, hence at least 2(k−e)−50 internal edges if positive.
- Common zero-packet: the k packets have at least 25k−6e zero-packet neighbors counted with multiplicity, since the unmarked have at least 19 and the marked at least 25. Subtract 955 to lower-bound the number of repeated pairs.
- A common **same-sign changed packet**: the internal edge bound gives internal degree sum at least 4(k−e)−100 when positive. The repeated-pair count is at least that sum minus k.

Each common-neighbor witness lies in a distinct category; girth five prevents all repeated pairs and prevents an adjacent pair from having any common witness. At least 10 pairs are used by each changed packet with its mask still present. Thus two banks (r,e) and (c,f) require 10(c−f)≤U(r,e), 10(r−e)≤U(c,f). The replay exhausts these necessary conditions. If all changed packets on both sides are erased, then e+f≤3 means at least one dimension of the changed rectangle is one, which is impossible because all individual cross degrees are fixed.

```js
const choose2 = k => k*(k-1)/2;
const U = (k,e) => {
  const q = Math.floor(5*k/45), rem = 5*k%45;
  return choose2(k)-45*choose2(q)-rem*q
    -Math.max(0,2*(k-e)-50)-Math.max(0,25*k-6*e-955)
    -Math.max(0,3*k-4*e-100);
};
let survivors=0;
for(let e=0;e<=3;e++)for(let f=0;e+f<=3;f++)
for(let r=Math.max(1,e);r<=50+e;r++)
for(let c=Math.max(1,f);c<=50+f;c++){
  if(r===e && c===f) continue;
  if((r>e&&c<5)||(c>f&&r<5)) continue;
  if(10*(c-f)<=U(r,e) && 10*(r-e)<=U(c,f)) survivors++;
}
if(survivors!==0) throw Error(survivors);
```

For sharpness, cross degree is at most nine, since a packet has 30−5a grid neighbors and cross degree a+3. Fix any cross edge uv. At most 2·9² cross edges touch N(u) on the opposite bank or N(v) on its own. There are at least 270 cross edges, so another edge u'v' avoids these neighborhoods. The induced bipartite square has diagonal edges only. Flip its two diagonals after erasing the four masks at u,v,u',v': degrees and every surviving mask stay fixed. The alternative is a valid binary LP solution, not a second Moore completion.

The same-sign two-step pair exclusion adapts [Hardy's hidden-trade refinement](https://github.com/eliottcassidy2000/math/blob/8523bdbf97f1bd6517e1c60c36e009e4d196213c/research/moore57-support90-cross-packet-hidden-trade-44.md); the zero-packet bound is inherited from the two-margin LP. Three unrelated archive pulls: [Lovelace containment windows](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-phase-quotient/window-pairs-versus-capacity-one-matching.md), [paired orbits in integer splitting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-phase-quotient/weighted-pair-orbit-integer-split.md), and [ordered seam localization](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-pooled-boundaries-and-weighted-cycle-localization.md) motivate, respectively, a capacity-one witness, separate cut prices, and retaining the per-packet degree at an erased read.

## If the pooled grid read is also available: nine on each side

This is a distinct input model. As [the one-shore result](https://github.com/eliottcassidy2000/math/blob/7923db5424b832e0ef4f8fbb82daed7de76d0379/research/moore57-named-cross-packet-margins-nine-erased-packets.md) notes, any nine incidence columns are independent: a nonzero dependence has both signs, and a five-set on either side meets any one block of the other side in at most one point, requiring at least five on each side. If the pooled read K=N+XN−^T is separately supplied (it is determined by the bare grid edges), then reconstruct each erased margin *independently*, even with erasures on both shores. Subtract the known terms in K=N+(XN−^T) and solve against the erased columns of N+. The transposed equation gives the erased rows on the other shore. Then run the full decoder. Thus nine plus nine complete mask erasures are correctable with that additional read. This lower bound does not claim sharpness in the pooled-input model. The four-erasure counterexample above changes K.
